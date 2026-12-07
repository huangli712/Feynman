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

    /// The frequency spacing `pi / (nfft hstep)`, twice that for the
    /// photoemission intensity, whose samples are a step apart.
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

/// The windowed, padded Wigner transform of a two-time component on
/// the relative times `tau_s = 2 s hstep`, `s = 0..=window`, about the
/// average step `t_avg` (`docs/theory/spectrum.md`, sections 1-2): the
/// one-sided Hann window with the half weight at `tau = 0`, padded to
/// the even length `nfft >= 2 (window + 1)`, transformed by `fft` in the
/// backward direction (the exponent `e^{+ i omega tau}`). `read(t, t')`
/// returns the stored block of the component at the two arguments (row
/// major, `d x d`); the result is one `d x d` matrix per frequency, in
/// the ascending order of `frequencies`. The spectral function applies
/// its anti-Hermitian projection to the result for the retarded
/// component; the phonon spectrum takes the transform as it is, and the
/// lesser component enters through the two-sided [`wigner_two_sided`].
pub fn wigner<'a>(
    d: usize,
    read: impl Fn(i64, i64) -> &'a [Complex],
    t_avg: i64,
    window: usize,
    nfft: usize,
    hstep: f64,
) -> Vec<DenseMat> {
    assert!(window >= 1, "wigner: the window is at least one step");
    assert!(
        nfft >= 2 * (window + 1) && nfft.is_multiple_of(2),
        "wigner: an even nfft >= 2 (window + 1), got {nfft}"
    );
    // the weights of the relative times: the half weight at the zero
    let weights: Vec<f64> = (0..=window)
        .map(|s| {
            let w = 0.5 * (1.0 + (PI * s as f64 / window as f64).cos());
            hstep * if s == 0 { 1.0 } else { 2.0 * w }
        })
        .collect();
    padded_transform(d, nfft, hstep, |a, b, x| {
        for s in 0..=window {
            x[s] = read(t_avg + s as i64, t_avg - s as i64)[a * d + b].scale(weights[s]);
        }
    })
}

/// The two-sided windowed, padded Wigner transform of a two-time
/// component about the average step `t_avg`
/// (`docs/acceptance/v2-contracts.md`, section 5.1): the samples
/// `element (t_avg + s, t_avg - s, a, b)` for `s = -window..=window` on
/// the relative times `tau_s = 2 s hstep`, weighted by the Hann window
/// `2 hstep w_|s|` with the full weight `2 hstep` at `tau = 0` (the
/// one-sided weights of [`wigner`] would halve the diagonal element),
/// padded and ordered as by [`wigner`]. The lesser component is read
/// through the library accessor, which reconstructs the stored triangle;
/// with the backward exponent a free pole appears at its energy in both
/// components, and in equilibrium `G~^< = 2 pi i f A`.
pub fn wigner_two_sided(
    d: usize,
    element: impl Fn(i64, i64, usize, usize) -> Complex,
    t_avg: i64,
    window: usize,
    nfft: usize,
    hstep: f64,
) -> Vec<DenseMat> {
    assert!(
        window >= 1,
        "wigner_two_sided: the window is at least one step"
    );
    assert!(
        nfft >= 2 * (window + 1) && nfft.is_multiple_of(2),
        "wigner_two_sided: an even nfft >= 2 (window + 1), got {nfft}"
    );
    // the weights of the relative times: the full weight at the zero
    let weights: Vec<f64> = (0..=window)
        .map(|s| {
            let w = 0.5 * (1.0 + (PI * s as f64 / window as f64).cos());
            hstep * if s == 0 { 2.0 } else { 2.0 * w }
        })
        .collect();
    padded_transform(d, nfft, hstep, |a, b, x| {
        for s in -(window as i64)..=window as i64 {
            // the negative relative indices wrap to the end of the array
            let index = if s < 0 { nfft as i64 + s } else { s };
            let sample = element(t_avg + s, t_avg - s, a, b);
            x[index as usize] = sample.scale(weights[s.unsigned_abs() as usize]);
        }
    })
}

/// The photoemission intensity of a `1 x 1` block about the probe step
/// `t` (`tr_pes.txt`, W2 of the v3 plan): the probe-weighted correlation
/// function of the lesser component,
///
/// ```text
/// I (omega) = [ int dt1 int dt2 w (t1 - t) w (t2 - t) e^{i omega (t1 - t2)} ( - i G^< (t1, t2) ) ] / ( 2 pi int w (s)^2 ds ),
/// ```
///
/// with the Hann probe envelope `w (s) = ( 1 + cos (pi s / S hstep) ) / 2`
/// on `abs (s) <= S hstep` and the window `S`. The two arguments are
/// integrated independently: the samples are the correlation function on
/// every step, `tau_j = j hstep` with `j = - 2 S ..= 2 S`, `t1 = t + a`,
/// `t2 = t + b`, `a - b = j`, and `int w^2 ds` is the trapezoidal sum
/// `hstep sum_a w_a^2`. The sequence is padded to the even length
/// `nfft >= 4 S + 2` and transformed by the kernel of [`wigner`] with the
/// spacing `hstep`: the frequency axis is `2 pi k / (nfft hstep)`, the
/// Nyquist frequency `pi / hstep`. `element (t1, t2)` returns the lesser
/// element at the two arguments in either order (the library accessor).
/// The correlation function is Hermitian in `tau`, so its transform is
/// real to rounding. The integral of `I` over the frequency is the
/// probe-weighted mean of `- i G^< (t', t')` on the window, the
/// occupation of the block in the stationary case; for a free pole
/// `I = f K (omega - xi) / ( 2 pi )` with the window kernel
/// `K = abs ( w^ (omega) )^2 / int w^2 ds`, which integrates to `2 pi`.
pub fn pes_spectrum(
    element: impl Fn(i64, i64) -> Complex,
    t: i64,
    window: usize,
    nfft: usize,
    hstep: f64,
) -> Spectrum {
    assert!(window >= 1, "pes_spectrum: the window is at least one step");
    assert!(
        nfft >= 4 * window + 2 && nfft.is_multiple_of(2),
        "pes_spectrum: an even nfft >= 4 window + 2, got {nfft}"
    );
    // the probe envelope w_|a| on the steps a = -window..=window, and
    // the trapezoidal sum of its square
    let probe: Vec<f64> = (0..=window)
        .map(|a| 0.5 * (1.0 + (PI * a as f64 / window as f64).cos()))
        .collect();
    let norm = hstep * (probe[0] * probe[0] + 2.0 * probe[1..].iter().map(|w| w * w).sum::<f64>());
    let scale = hstep * hstep / (2.0 * PI * norm);
    let minus_i = Complex::new(0.0, -1.0);
    let a = padded_transform(1, nfft, hstep / 2.0, |_, _, x| {
        for a in -(window as i64)..=window as i64 {
            for b in -(window as i64)..=window as i64 {
                let weight = probe[a.unsigned_abs() as usize] * probe[b.unsigned_abs() as usize];
                if weight == 0.0 {
                    continue;
                }
                let value = minus_i * element(t + a, t + b);
                let j = a - b;
                let index = if j < 0 { nfft as i64 + j } else { j };
                x[index as usize] += value.scale(scale * weight);
            }
        }
    });
    Spectrum {
        t_avg: t,
        omega: frequencies(nfft, hstep / 2.0),
        domega: 2.0 * PI / (nfft as f64 * hstep),
        a,
    }
}

/// The backward `fft` of the padded relative-time samples of every
/// element `(a, b)` of a `d x d` block, one matrix per frequency in the
/// ascending order of `frequencies`: `fill (a, b, x)` receives the zeroed
/// array of the `nfft` samples and stores the weighted samples of the
/// element, the relative index `s` (`tau_s = 2 s hstep`) at `s` and a
/// negative one at `nfft + s` (the exponent is periodic in the index).
fn padded_transform(
    d: usize,
    nfft: usize,
    hstep: f64,
    mut fill: impl FnMut(usize, usize, &mut [Complex]),
) -> Vec<DenseMat> {
    let half = nfft as i64 / 2;
    // the frequency of the index `k` of the transform: `k - nfft` for the
    // negative frequencies
    let omega_of = |k: usize| {
        let k = k as i64;
        PI * if k <= half { k } else { k - nfft as i64 } as f64 / (nfft as f64 * hstep)
    };
    // the transformed function, `gt[k][(a, b)]`
    let mut gt = vec![vec![Complex::ZERO; d * d]; nfft];
    let mut x = vec![Complex::ZERO; nfft];
    for a in 0..d {
        for b in 0..d {
            x.iter_mut().for_each(|z| *z = Complex::ZERO);
            fill(a, b, &mut x);
            for (value, slot) in fft(&x, FftDirection::Backward).into_iter().zip(&mut gt) {
                slot[a * d + b] = value;
            }
        }
    }
    // the indices of the transform in the order of the frequencies
    let mut order: Vec<usize> = (0..nfft).collect();
    order.sort_by(|&p, &q| omega_of(p).total_cmp(&omega_of(q)));
    order
        .iter()
        .map(|&k| {
            let mut mat = DenseMat::zeros(d);
            for a in 0..d {
                for b in 0..d {
                    mat.set(a, b, gt[k][a * d + b]);
                }
            }
            mat
        })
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
    let transformed = wigner(
        d,
        |t, m| g.ret.block(g.ret.idx(t, m)),
        t_avg,
        window,
        nfft,
        hstep,
    );
    let scale = 1.0 / (2.0 * PI);
    Spectrum {
        t_avg,
        // the frequencies in the order of the transform, ascending
        omega: frequencies(nfft, hstep),
        domega: PI / (nfft as f64 * hstep),
        a: transformed
            .iter()
            .map(|gt| {
                let mut mat = DenseMat::zeros(d);
                for a in 0..d {
                    for b in 0..d {
                        // i (G~_ab - G~_ba^*) / (2 pi), a real number on
                        // the diagonal
                        let p = gt.get(a, b);
                        let q = gt.get(b, a);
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

    use kadanoffbaym::equilibrium::from_ham;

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

    /// A Green's function of the free level `eps` at `mu`, in
    /// equilibrium at `beta` on the grid of the step `H`: the closed form
    /// of the library, the lesser component included.
    fn free_level(nt: i64, eps: f64, mu: f64, beta: f64) -> ContourGreen {
        let contour = Contour::new(nt, 128, 1, 1, nt as f64 * H, beta);
        let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        let h = DenseMat::from_rows(&[vec![Complex::new(eps, 0.0)]]);
        from_ham(&mut g, mu, &h, beta, H);
        g
    }

    /// Case U4: the two-sided transform of the lesser component of a free
    /// level of the occupation `n`: its window sum is twice the real part
    /// of the retarded one, so `Im G~^< = 2 pi n A` at every frequency and
    /// the real part vanishes (the one-sided weights would halve it).
    #[test]
    fn u4_two_sided_lesser_of_a_free_level() {
        let (nt, t_avg, window, nfft) = (100i64, 50i64, 40usize, 256usize);
        let (eps, mu, beta) = (0.7, 0.2, 5.0);
        let g = free_level(nt, eps, mu, beta);
        let n = 1.0 / (1.0 + (beta * (eps - mu)).exp());
        let s = spectral_function(&g, t_avg, window, nfft, H);
        let less = wigner_two_sided(
            1,
            |t, m, a, b| g.get_less(t, m, a, b),
            t_avg,
            window,
            nfft,
            H,
        );
        assert_eq!(less.len(), nfft);
        let mut worst = 0.0f64;
        for (mat, a) in less.iter().zip(&s.a) {
            let z = mat.get(0, 0);
            worst = worst
                .max((z.im - 2.0 * PI * n * a.get(0, 0).re).abs())
                .max(z.re.abs());
        }
        eprintln!("U4: |Im G~^< - 2 pi n A| and |Re G~^<|, worst over the grid: {worst:.3e}");
        assert!(worst <= 1e-9, "{worst:.3e}");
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

    /// The photoemission intensity of a free level
    /// `G^< (t1, t2) = i f e^{ - i xi (t1 - t2) }`: `I (omega) = f K (omega - xi)`
    /// with the discrete window kernel
    /// `K = h^2 abs ( sum_a w_a e^{i omega a h} )^2 / ( 2 pi N_w )`, built
    /// here by its definition, centered at the pole (not at the zero
    /// frequency: the correlation function is complex); the frequency
    /// axis is the one of the step, `2 pi k / (nfft h)`, up to the
    /// Nyquist frequency `pi / h`, and the integral over the full grid is
    /// `f`, the occupation of the level.
    #[test]
    fn u5_photoemission_intensity_of_a_free_level() {
        let (window, nfft) = (12usize, 128usize);
        let (f, xi) = (0.7, 0.433);
        let element = |t1: i64, t2: i64| {
            let theta = -xi * (t1 - t2) as f64 * H;
            Complex::new(-f * theta.sin(), f * theta.cos())
        };
        let s = pes_spectrum(element, 50, window, nfft, H);
        assert_eq!(s.omega.len(), nfft);
        assert!((s.domega - 2.0 * PI / (nfft as f64 * H)).abs() < 1e-12);
        assert!((s.omega[nfft - 1] - PI / H).abs() < 1e-9);
        let probe: Vec<f64> = (0..=window)
            .map(|a| 0.5 * (1.0 + (PI * a as f64 / window as f64).cos()))
            .collect();
        let norm = probe[0] * probe[0] + 2.0 * probe[1..].iter().map(|w| w * w).sum::<f64>();
        let mut worst = 0.0f64;
        for (p, &omega) in s.omega.iter().enumerate() {
            let mut fourier = Complex::ZERO;
            for a in -(window as i64)..=window as i64 {
                let theta = (omega - xi) * a as f64 * H;
                fourier +=
                    Complex::new(theta.cos(), theta.sin()).scale(probe[a.unsigned_abs() as usize]);
            }
            let kernel = H * fourier.abs_sqr() / (2.0 * PI * norm);
            worst = worst.max((s.a[p].get(0, 0).re - f * kernel).abs());
        }
        let integral = s.moment(0, 0, -1.0);
        eprintln!("U5: |I - f K / 2 pi| {worst:.3e}, the integral {integral:.15} against f {f}");
        assert!(worst <= 1e-14, "{worst:.3e}");
        assert!((integral - f).abs() <= 1e-12);
    }

    /// The correlation function sampled on every step needs the longer
    /// padding, `nfft >= 4 window + 2`.
    #[test]
    #[should_panic(expected = "pes_spectrum: an even nfft >= 4 window + 2, got 48")]
    fn u6_photoemission_needs_the_longer_padding() {
        let _ = pes_spectrum(|_, _| Complex::ZERO, 50, 12, 48, H);
    }
}
