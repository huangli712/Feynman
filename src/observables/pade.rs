//
// Project : QuYuan (曲院)
// File    : src/observables/pade.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the Pade continuation of the Matsubara Green's function
//

//! The equilibrium spectral function of the Matsubara component (V6d of
//! the v4 plan): the corrected Fourier transform
//! `kadanoffbaym::fourier::matsubara_ft` of `G^M (tau)` gives `G (z_m)`
//! at `z_m = i omega_m` on the lowest Matsubara frequencies, the
//! continued fraction of Vidberg and Serene (J. Low Temp. Phys. 55, 577
//! (1984)) carries them to the rest of the upper half plane, and
//! `A (omega) = - Im G (omega + i eta) / pi` is the retarded spectral
//! function broadened by `eta`.
//!
//! The transform of the grid is accurate to about `1e-8` relative on
//! the lowest frequencies of a grid of `ntau = 128`; its error grows
//! with the frequency index and shrinks by sixteen per doubling of
//! `ntau`. The fraction takes the lowest [`N_PADE`] frequencies and
//! stops at the length from which its values stop changing
//! ([`CONVERGED`]). A finite sum of levels (an atom, the bands of a
//! finite lattice at Hartree-Fock) is such a fraction and is reproduced
//! to the rounding. A continuum needs values far more accurate than the
//! transform of the grid gives: the values of its fraction drift with
//! the length, and the spectrum is at best qualitative (the unit test
//! `a_small_continuum_is_not_resolved` measures it).

use std::f64::consts::PI;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::types::{MatComp, Sign};

use kadanoffbaym::fourier::{matsubara_dft, matsubara_ft};

/// The most frequencies the fraction may take: the lowest ones, where
/// the transform of the grid is accurate.
const N_PADE: usize = 64;

/// The relative difference of two lengths below which the fraction is
/// complete.
const CONVERGED: f64 = 1e-9;

/// The continued fraction of the coefficients `a` through the points
/// `z`, at `x`: `a[0] + (x - z[0]) / (a[1] + (x - z[1]) / (.. /
/// a[n - 1]))` with `n = a.len()` coefficients.
fn evaluate(a: &[Complex], z: &[Complex], x: Complex) -> Complex {
    let n = a.len();
    let mut r = a[n - 1];
    for j in (1..n - 1).rev() {
        r = a[j] + (x - z[j]) / r;
    }
    a[0] + (x - z[0]) / r
}

/// The coefficients of the continued fraction of Vidberg and Serene
/// through the values `g[m] = G (z[m])`, all the `n` levels: the first
/// `r` of them are the fraction through the values `0 .. r`.
fn levels_of(z: &[Complex], g: &[Complex]) -> Vec<Complex> {
    assert!(
        z.len() >= 3 && z.len() == g.len(),
        "pade: at least three frequencies"
    );
    let n = z.len();
    // level `r`: work[i] = g_i^(r), the values after the levels below
    let mut work: Vec<Complex> = g.to_vec();
    let mut a: Vec<Complex> = Vec::with_capacity(n);
    a.push(work[0]);
    for r in 1..n {
        for i in r..n {
            work[i] = (z[i] - z[r - 1]) / (work[i] - a[r - 1]);
        }
        a.push(work[r]);
    }
    a
}

/// The values of the fraction of the first `r` coefficients at the
/// points `x`.
fn values_of(a: &[Complex], r: usize, z: &[Complex], x: &[Complex]) -> Vec<Complex> {
    x.iter().map(|xx| evaluate(&a[..r], z, *xx)).collect()
}

/// The largest difference of two sets of values, relative to the largest
/// value.
fn difference(current: &[Complex], previous: &[Complex]) -> f64 {
    let scale = current.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
    current
        .iter()
        .zip(previous)
        .map(|(c, p)| (*c - *p).abs())
        .fold(0.0f64, f64::max)
        / scale.max(f64::MIN_POSITIVE)
}

/// The values at `x` of the continued fraction through the values
/// `g[m] = G (z[m])` and the length of its fraction: the fraction grows
/// by one level at a time until its values at `x` change by less than
/// [`CONVERGED`] (the length below is complete), up to every level.
fn continued(z: &[Complex], g: &[Complex], x: &[Complex]) -> (Vec<Complex>, usize) {
    let a = levels_of(z, g);
    let mut previous = values_of(&a, 2, z, x);
    for r in 3..=a.len() {
        let current = values_of(&a, r, z, x);
        if difference(&current, &previous) <= CONVERGED {
            return (previous, r - 1);
        }
        previous = current;
    }
    (previous, a.len())
}

/// The boundary correction of the transform: cubic, linear or none, the
/// best the grid allows.
fn correction_order(ntau: usize) -> i64 {
    if ntau > 6 {
        3
    } else if ntau > 2 {
        1
    } else {
        0
    }
}

/// `z_m = i omega_m` and `G (z_m)`, the lowest positive frequencies of
/// the transform of the fermionic Matsubara component `g`, one entry
/// per frequency and per element of the blocks.
fn transformed(g: &MatComp, beta: f64) -> (Vec<Complex>, Vec<Vec<Complex>>) {
    let n = g.ntau.min(N_PADE);
    let order = correction_order(g.ntau);
    let dft = matsubara_dft(g, Sign::Fermi);
    let (mut z, mut values) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for m in 0..n as i64 {
        z.push(Complex::new(0.0, PI * (2 * m + 1) as f64 / beta));
        values.push(matsubara_ft(m, g, &dft, Sign::Fermi, beta, order));
    }
    (z, values)
}

/// The diagonal spectral functions `A_aa (omega) = - Im G^R_aa (omega)
/// / pi` of the fermionic Matsubara component `g` at the inverse
/// temperature `beta`, on the frequencies `omega` and broadened by
/// `eta`: one `d x d` block per frequency whose element `(a, a)` is
/// `A_aa` (the other elements vanish).
pub fn pade_diagonal(g: &MatComp, beta: f64, omega: &[f64], eta: f64) -> Vec<DenseMat> {
    assert!(beta > 0.0, "pade: beta is positive");
    assert!(eta > 0.0, "pade: eta is positive");
    assert!(g.size1 == g.size2, "pade: a square block");
    let d = g.size1;
    let (z, values) = transformed(g, beta);
    let x: Vec<Complex> = omega.iter().map(|&w| Complex::new(w, eta)).collect();
    let mut out = vec![DenseMat::zeros(d); omega.len()];
    for a in 0..d {
        let data: Vec<Complex> = values.iter().map(|v| v[a * d + a]).collect();
        // the length of the fraction is that of the values of `a` alone
        let (fraction, _) = continued(&z, &data, &x);
        for (block, value) in out.iter_mut().zip(&fraction) {
            block.set(a, a, Complex::new(-value.im / PI, 0.0));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Matsubara function of the levels `eps` of the weights `w` on
    /// the grid of `ntau` intervals, `- sum_k w_k exp(- eps_k tau) /
    /// (1 + exp(- beta eps_k))`, whose transform is `G (i omega) =
    /// sum_k w_k / (i omega - eps_k)`.
    fn levels(eps: &[f64], w: &[f64], ntau: usize, beta: f64) -> MatComp {
        let mut g = MatComp::new(ntau, 1, 1, Complex::ZERO);
        for r in 0..=ntau {
            let tau = r as f64 * beta / ntau as f64;
            let value: f64 = eps
                .iter()
                .zip(w)
                .map(|(&e, &weight)| -weight * (-e * tau).exp() / (1.0 + (-beta * e).exp()))
                .sum();
            g.block_mut(r)[0] = Complex::new(value, 0.0);
        }
        g
    }

    /// The spectrum of a `1 x 1` Matsubara component on the grid of the
    /// spacing `step` that covers `- cutoff ..= cutoff`, broadened by
    /// `eta`: the output of the continuation.
    fn spectrum_of(g: &MatComp, beta: f64, cutoff: f64, step: f64, eta: f64) -> Vec<f64> {
        let omega = grid_omega(cutoff, step, (2.0 * cutoff / step) as usize + 1);
        pade_diagonal(g, beta, &omega, eta)
            .iter()
            .map(|b| b.get(0, 0).re)
            .collect()
    }

    /// A grid of `n` points of the spacing `step` from `- cutoff` on.
    fn grid_omega(cutoff: f64, step: f64, n: usize) -> Vec<f64> {
        (0..n).map(|j| -cutoff + j as f64 * step).collect()
    }

    /// The weight of the spectrum on the grid (the trapezoid) and the
    /// analytic tails of the Lorentzians of the levels beyond `+ / -
    /// cutoff`.
    fn weight(a: &[f64], step: f64, eps: &[f64], w: &[f64], cutoff: f64, eta: f64) -> f64 {
        let n = a.len();
        let trapezoid = step * (a.iter().sum::<f64>() - 0.5 * (a[0] + a[n - 1]));
        let tails: f64 = eps
            .iter()
            .zip(w)
            .map(|(&e, &weight)| {
                weight * (1.0 - ((cutoff - e) / eta).atan() / PI - ((cutoff + e) / eta).atan() / PI)
            })
            .sum();
        trapezoid + tails
    }

    /// The points of the length selection of `continued` for the `1 x 1`
    /// component `g`: `- 8 ..= 8` in steps of `0.1`, `0.4` above the
    /// real axis.
    fn length_of(g: &MatComp, beta: f64) -> usize {
        let (z, values) = transformed(g, beta);
        let data: Vec<Complex> = values.iter().map(|v| v[0]).collect();
        let x: Vec<Complex> = (0..161)
            .map(|j| Complex::new(-8.0 + 0.1 * j as f64, 0.4))
            .collect();
        continued(&z, &data, &x).1
    }

    /// The relative error of the transform of a free level on every
    /// frequency the continuation takes.
    fn transform_error(eps: f64, ntau: usize, beta: f64) -> Vec<f64> {
        let (z, values) = transformed(&levels(&[eps], &[1.0], ntau, beta), beta);
        z.iter()
            .zip(&values)
            .map(|(zz, value)| {
                let exact = Complex::ONE / (*zz - Complex::new(eps, 0.0));
                (value[0] - exact).abs() / exact.abs()
            })
            .collect()
    }

    /// The transform of a free level is the closed form on the
    /// frequencies the continuation takes: the error grows with the
    /// frequency index and shrinks by about sixteen per doubling of
    /// `ntau`. The fraction of the values stops at the length of the
    /// level itself (a fraction of two), and so does the fraction of
    /// the exact values.
    #[test]
    fn free_level_is_reproduced_by_a_short_fraction() {
        let (beta, eps) = (5.0f64, 0.7f64);
        for (ntau, bound) in [(64usize, 1e-5f64), (128, 1e-7), (256, 1e-8)] {
            let error = transform_error(eps, ntau, beta);
            eprintln!(
                "free level, ntau {ntau}: transform error {:.3e} .. {:.3e}",
                error[0],
                error[error.len() - 1]
            );
            let worst = error.iter().copied().fold(0.0f64, |x, y| x.max(y));
            assert!(worst <= bound, "ntau {ntau}: {worst:.3e}");
        }
        let g = levels(&[eps], &[1.0], 128, beta);
        assert_eq!(length_of(&g, beta), 3);
        let (z, _) = transformed(&g, beta);
        let exact: Vec<Complex> = z
            .iter()
            .map(|zz| Complex::ONE / (*zz - Complex::new(eps, 0.0)))
            .collect();
        let x: Vec<Complex> = (0..161)
            .map(|j| Complex::new(-8.0 + 0.1 * j as f64, 0.4))
            .collect();
        assert_eq!(continued(&z, &exact, &x).1, 3);
    }

    /// The spectrum of a free level is a Lorentzian: its peak sits on
    /// the level within the grid spacing, it carries the unit weight
    /// (the trapezoid of the grid and the analytic tails; `4 step` of
    /// broadening resolves the peak for the quadrature) and its line
    /// shape away from the peak is the Lorentzian.
    #[test]
    fn free_level_peaks_at_the_level_and_weighs_one() {
        let (beta, eps, cutoff, step, eta) = (5.0f64, 0.7f64, 8.0f64, 0.01f64, 0.04f64);
        let a = spectrum_of(&levels(&[eps], &[1.0], 128, beta), beta, cutoff, step, eta);
        let n = a.len();
        assert_eq!(n, 1601);
        let peak = a
            .iter()
            .enumerate()
            .max_by(|x, y| x.1.total_cmp(y.1))
            .unwrap();
        assert!((-cutoff + peak.0 as f64 * step - eps).abs() <= step);
        let total = weight(&a, step, &[eps], &[1.0], cutoff, eta);
        eprintln!("free level: weight - 1 {:.3e}", total - 1.0);
        assert!((total - 1.0).abs() <= 1e-6, "{total:.12}");
        // the line shape away from the peak
        let (j, x) = (1500usize, -cutoff + 1500.0 * step);
        let lorentzian = eta / (PI * ((x - eps).powi(2) + eta * eta));
        assert!(
            (a[j] - lorentzian).abs() <= 1e-6 * lorentzian,
            "{} vs {lorentzian}",
            a[j]
        );
    }

    /// The spectrum of two levels of the weights `1 - n` and `n` (the
    /// Hubbard atom) peaks at both, carries the unit weight and gives
    /// each level its own weight.
    #[test]
    fn two_levels_peak_at_both_and_weigh_one() {
        let (beta, cutoff, step, eta, ntau) = (5.0f64, 8.0f64, 0.01f64, 0.04f64, 128usize);
        let (eps, w) = ([0.8f64, -1.3f64], [0.7f64, 0.3f64]);
        let g = levels(&eps, &w, ntau, beta);
        assert!(length_of(&g, beta) <= 6, "length {}", length_of(&g, beta));
        let a = spectrum_of(&g, beta, cutoff, step, eta);
        for &e in &eps {
            let j = ((e + cutoff) / step).round() as usize;
            let peak = (j - 3..=j + 3)
                .map(|i| (i, a[i]))
                .max_by(|x, y| x.1.total_cmp(&y.1))
                .unwrap();
            assert!((-cutoff + peak.0 as f64 * step - e).abs() <= step);
            // the height: the Lorentzian of the weight `w_k` and the tail
            // of the other level at the peak
            let x = -cutoff + peak.0 as f64 * step;
            let height: f64 = eps
                .iter()
                .zip(w)
                .map(|(&other, weight)| weight * eta / (PI * ((x - other).powi(2) + eta * eta)))
                .sum();
            assert!(
                (peak.1 / height - 1.0).abs() <= 1e-6,
                "{} vs {height}",
                peak.1
            );
        }
        let total = weight(&a, step, &eps, &w, cutoff, eta);
        eprintln!("two levels: weight - 1 {:.3e}", total - 1.0);
        assert!((total - 1.0).abs() <= 1e-6, "{total:.12}");
    }

    /// Simpson's rule of `f` on `0 ..= beta` with `n` intervals.
    fn simpson(beta: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
        let h = beta / n as f64;
        (0..=n)
            .map(|i| {
                let scale = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                scale * f(i as f64 * h)
            })
            .sum::<f64>()
            * h
            / 3.0
    }

    /// The limitation of the continuation: two levels and a small
    /// Gaussian bump `c tau (beta - tau) exp(- sigma^2 tau^2)` (a small
    /// continuum) are not resolved. The direct Fourier integral
    /// `- 1 / pi int e^{- eta tau} sin (omega tau) G (tau) dtau` is the
    /// reference; the error of the continued spectrum on the grid of
    /// `ntau = 128` exceeds the height of the peaks: the error of the
    /// transform of the grid, amplified by the fraction. The bounds pin
    /// the finding: the error is visible and finite.
    #[test]
    fn a_small_continuum_is_not_resolved() {
        let (beta, ntau) = (5.0f64, 128usize);
        let (eps, w, c, sigma) = ([0.5f64, -0.5f64], [0.6f64, 0.4f64], 0.05f64, 1.0f64);
        let function = |tau: f64| -> f64 {
            let poles: f64 = eps
                .iter()
                .zip(w)
                .map(|(&e, weight)| -weight * (-e * tau).exp() / (1.0 + (-beta * e).exp()))
                .sum();
            poles + c * tau * (beta - tau) * (-sigma * sigma * tau * tau).exp()
        };
        let mut g = MatComp::new(ntau, 1, 1, Complex::ZERO);
        for r in 0..=ntau {
            g.block_mut(r)[0] = Complex::new(function(r as f64 * beta / ntau as f64), 0.0);
        }
        let (cutoff, step, eta) = (8.0f64, 0.02f64, 0.08f64);
        let a = spectrum_of(&g, beta, cutoff, step, eta);
        let mut worst = 0.0f64;
        for (j, &omega) in grid_omega(cutoff, step, a.len()).iter().enumerate() {
            let direct = -simpson(beta, 20000, |tau| {
                (-eta * tau).exp() * (omega * tau).sin() * function(tau)
            }) / PI;
            worst = worst.max((a[j] - direct).abs());
        }
        eprintln!("small continuum: |A - A_direct| {worst:.3e}");
        assert!((1e-3..=10.0).contains(&worst), "{worst:.3e}");
    }
}
