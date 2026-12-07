//
// Project : QuYuan (曲院)
// File    : src/observables/diagnostics.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the run-time diagnostics: the FDT temperature and the continuity residual
//

//! The run-time diagnostics of `[observables]`
//! (`docs/acceptance/v2-contracts.md`, section 5): the effective
//! temperature of the fluctuation-dissipation theorem at a probe step
//! and the continuity residual of a cluster. Neither changes the physics
//! of a run: both are post-processing of the solved `G`.
//!
//! *Remarks* : *FDT*
//!
//! In equilibrium `G^< = 2 pi i f A`. Out of equilibrium one Fermi
//! function is fitted over the resolvable peaks of the spectra of all
//! the diagonal elements, where the occupation is an independent sample.
//!
//! *Remarks* : *Continuity*
//!
//! The integrated continuity equation of a physical site,
//! `n_i (t) - n_i (0) + int_0^t J_i dt = 0`, is evaluated with the
//! start-up rule of `model::gregory_integral` as implemented.

use std::f64::consts::PI;
use std::fmt::{Display, Formatter, Result as FmtResult};

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::TimeFunction;

use kadanoffbaym::observables::density_matrix;

use crate::greens::{GreenSet, KPointIdx};
use crate::observables::Spectrum;

use crate::greens::{SPIN, cluster_index};
use crate::model::gregory_integral;
use crate::observables::within;

/// One resolvable peak of the spectra of a probe step: a local maximum
/// of a diagonal element of the spectral function, with the occupation
/// read from the lesser component at the maximum.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    /// The energy of the maximum.
    pub eps: f64,

    /// The spectral function at the maximum.
    pub height: f64,

    /// `Im G~^<_aa (eps) / ( 2 pi A_aa (eps) )`.
    pub occupation: f64,
}

/// The resolvable peaks of the spectra `a` of the blocks of a probe step
/// with their lesser transforms `less` (one matrix per frequency of the
/// spectrum, the order of `a`): for every diagonal element of every
/// block, each maximum of `A_aa` above the half of the largest maximum of
/// the element counts once, separated from the other maxima of the
/// element by at least one point below that half, at the energy of the
/// maximum and with the occupation of the lesser component there;
/// `|eps| <= omega_max` (the full grid when absent).
pub fn fdt_peaks(a: &[Spectrum], less: &[Vec<DenseMat>], omega_max: Option<f64>) -> Vec<Peak> {
    let mut peaks = Vec::new();
    for (s, l) in a.iter().zip(less) {
        for e in 0..s.a[0].nrows() {
            let value: Vec<f64> = s.a.iter().map(|mat| mat.get(e, e).re).collect();
            let inside: Vec<bool> = s
                .omega
                .iter()
                .map(|&omega| within(omega, omega_max))
                .collect();
            let largest = value
                .iter()
                .zip(&inside)
                .filter(|(_, i)| **i)
                .map(|(v, _)| *v)
                .fold(f64::NEG_INFINITY, f64::max);
            // each segment above the half of the largest maximum carries
            // one peak at its own maximum
            let mut best: Option<usize> = None;
            for (k, (v, i)) in value.iter().zip(&inside).enumerate() {
                if *i && *v > 0.5 * largest {
                    if best.is_none_or(|b| *v > value[b]) {
                        best = Some(k);
                    }
                } else if let Some(k) = best.take() {
                    peaks.push(peak_at(s, l, e, k));
                }
            }
            if let Some(k) = best.take() {
                peaks.push(peak_at(s, l, e, k));
            }
        }
    }
    peaks
}

/// The peak of the diagonal element `e` at the frequency index `k`.
fn peak_at(s: &Spectrum, less: &[DenseMat], e: usize, k: usize) -> Peak {
    let height = s.a[k].get(e, e).re;
    Peak {
        eps: s.omega[k],
        height,
        occupation: less[k].get(e, e).im / (2.0 * PI * height),
    }
}

/// Why the effective temperature of a probe step is not determined.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FdtError {
    /// Fewer than two peaks at distinct energies: the probe step is not
    /// identifiable.
    NotIdentifiable,

    /// Fewer than two peaks at distinct energies whose occupation is
    /// resolved from 0 and 1 at the accuracy of the run.
    Unresolved,

    /// The scaled Jacobian of the peaks has a rank below two at the
    /// starting point (too few unsaturated peaks).
    RankDeficient,

    /// The least-squares iteration did not converge in 200 iterations.
    NoConvergence,

    /// The fitted slope vanishes: `|b| < 1e-12`.
    Degenerate,
}

impl Display for FdtError {
    /// The message of the diagnostic.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            FdtError::NotIdentifiable => {
                write!(
                    f,
                    "fewer than two peaks at distinct energies: not identifiable"
                )
            }
            FdtError::Unresolved => write!(
                f,
                "fewer than two peaks at distinct energies with an occupation resolved at the accuracy of the run"
            ),
            FdtError::RankDeficient => {
                write!(f, "the scaled Jacobian of the peaks has a rank below two")
            }
            FdtError::NoConvergence => {
                write!(
                    f,
                    "the least-squares fit did not converge in 200 iterations"
                )
            }
            FdtError::Degenerate => write!(f, "the fitted slope vanishes: |b| < 1e-12"),
        }
    }
}

/// The Fermi function in the scaled parameterization,
/// `1 / ( 1 + exp( a + b eps ) )`.
fn fermi(eps: f64, a: f64, b: f64) -> f64 {
    let x = a + b * eps;
    if x >= 700.0 {
        0.0
    } else if x <= -700.0 {
        1.0
    } else {
        1.0 / (1.0 + x.exp())
    }
}

/// The cost `sum_n r_n^2` of the peaks at the parameters `(a, b)`.
fn cost(peaks: &[Peak], a: f64, b: f64) -> f64 {
    peaks
        .iter()
        .map(|p| (fermi(p.eps, a, b) - p.occupation).powi(2))
        .sum()
}

/// The residual `r_n = f_F (eps_n) - n_n` and the scaled Jacobian
/// `J_n = - f_n ( 1 - f_n ) [ 1, eps_n ]` at the parameters `(a, b)`.
fn system(peaks: &[Peak], a: f64, b: f64) -> (Vec<f64>, Vec<[f64; 2]>) {
    let residual: Vec<f64> = peaks
        .iter()
        .map(|p| fermi(p.eps, a, b) - p.occupation)
        .collect();
    let jacobian = peaks
        .iter()
        .map(|p| {
            let f = fermi(p.eps, a, b);
            [-f * (1.0 - f), -f * (1.0 - f) * p.eps]
        })
        .collect();
    (residual, jacobian)
}

/// Whether two items `i < j` of `n` satisfy `pair (i, j)`.
fn some_pair(n: usize, pair: impl Fn(usize, usize) -> bool) -> bool {
    (0..n).any(|i| (i + 1..n).any(|j| pair(i, j)))
}

/// The effective temperature of the peaks (section 5.1 of the contract):
/// the least-squares fit of one Fermi function,
/// `f_F (eps; mu, s) = 1 / ( 1 + exp( s ( eps - mu ) ) )`, over the peaks
/// of all the diagonal elements at the probe step, solved in the scaled
/// parameterization `(a, b) = ( - s mu, s )` by a Levenberg-Marquardt
/// iteration with the step norm bounded by `1`, from `b = 1 / beta` and
/// `a = - b eps_max` (`eps_max` the energy of the largest maximum of the
/// spectral function), stopped when the relative decrease of the cost or
/// the step norm is below `1e-14` and at most after 200 iterations.
/// Returns `( T_eff, mu, n )` with `T_eff = 1 / b` and `n` the number of
/// peaks of the fit; a negative `b` (population inversion) is a negative
/// `T_eff`.
///
/// A peak enters the fit only when its occupation is resolved from 0 and
/// 1 at the accuracy of the run, `accuracy` the particle-number drift of
/// the run: `min (n_n, 1 - n_n)` above `10 accuracy` (at least
/// `1e-12`). Fewer than two resolved peaks at distinct energies is
/// [`FdtError::Unresolved`]. The rank of the scaled Jacobian of the
/// resolved peaks is checked at the starting point: at least two peaks
/// at distinct energies with the weight `f ( 1 - f )` above `1e-12`.
pub fn effective_temperature(
    peaks: &[Peak],
    beta: f64,
    accuracy: f64,
) -> Result<(f64, f64, usize), FdtError> {
    let distinct = |p: &[Peak], i: usize, j: usize| p[i].eps != p[j].eps;
    if !some_pair(peaks.len(), |i, j| distinct(peaks, i, j)) {
        return Err(FdtError::NotIdentifiable);
    }
    // the peaks whose occupation is resolved from 0 and 1 at the accuracy of the run
    let threshold = (10.0 * accuracy).max(1e-12);
    let resolved: Vec<Peak> = peaks
        .iter()
        .copied()
        .filter(|q| q.occupation.min(1.0 - q.occupation) > threshold)
        .collect();
    let peaks: &[Peak] = &resolved;
    if !some_pair(peaks.len(), |i, j| distinct(peaks, i, j)) {
        return Err(FdtError::Unresolved);
    }
    let b = 1.0 / beta;
    let eps_max = peaks
        .iter()
        .max_by(|p, q| p.height.total_cmp(&q.height))
        .map_or(0.0, |p| p.eps);
    let mut p = [-b * eps_max, b];
    // the rank of the scaled Jacobian at the starting point
    let unsaturated: Vec<bool> = peaks
        .iter()
        .map(|q| {
            let f = fermi(q.eps, p[0], p[1]);
            f * (1.0 - f) > 1e-12
        })
        .collect();
    if !some_pair(peaks.len(), |i, j| {
        distinct(peaks, i, j) && unsaturated[i] && unsaturated[j]
    }) {
        return Err(FdtError::RankDeficient);
    }
    let (mut current, mut lambda) = (cost(peaks, p[0], p[1]), 1e-3);
    let mut converged = false;
    for _ in 0..200 {
        let (residual, jacobian) = system(peaks, p[0], p[1]);
        // the normal matrix and the gradient of the half cost
        let (mut normal, mut gradient) = ([[0.0; 2]; 2], [0.0; 2]);
        for (rn, jn) in residual.iter().zip(&jacobian) {
            for (c, jc) in jn.iter().enumerate() {
                for (d, jd) in jn.iter().enumerate() {
                    normal[c][d] += jc * jd;
                }
                gradient[c] += jc * rn;
            }
        }
        // the Levenberg-Marquardt step: (J^T J + lambda diag) delta = - J^T r
        let damped = [
            [normal[0][0] * (1.0 + lambda), normal[0][1]],
            [normal[1][0], normal[1][1] * (1.0 + lambda)],
        ];
        let det = damped[0][0] * damped[1][1] - damped[0][1] * damped[1][0];
        if !det.is_finite() || det == 0.0 {
            return Err(FdtError::NoConvergence);
        }
        let step = [
            (-gradient[0] * damped[1][1] + gradient[1] * damped[0][1]) / det,
            (-gradient[1] * damped[0][0] + gradient[0] * damped[1][0]) / det,
        ];
        // the norm of the step is bounded by 1
        let norm = (step[0] * step[0] + step[1] * step[1]).sqrt();
        let scale = if norm > 1.0 { 1.0 / norm } else { 1.0 };
        let step = [step[0] * scale, step[1] * scale];
        let step_norm = norm * scale;
        if !step_norm.is_finite() || step_norm < 1e-14 {
            converged = step_norm.is_finite();
            break;
        }
        let trial = [p[0] + step[0], p[1] + step[1]];
        let next = cost(peaks, trial[0], trial[1]);
        if next < current {
            let decrease = (current - next) / current.max(1e-300);
            p = trial;
            current = next;
            lambda = (lambda / 10.0).max(1e-15);
            if decrease < 1e-14 || step_norm < 1e-14 {
                converged = true;
                break;
            }
        } else {
            lambda *= 10.0;
        }
    }
    if !converged {
        return Err(FdtError::NoConvergence);
    }
    let (a, b) = (p[0], p[1]);
    if b.abs() < 1e-12 {
        return Err(FdtError::Degenerate);
    }
    Ok((1.0 / b, -a / b, peaks.len()))
}

/// The continuity residual of one physical site on the library steps
/// `0..=nt` from its density series `n` and its outgoing current series
/// `j` (the current that leaves the site, summed over the bonds to the
/// other sites), both on the KB steps (`nt + 2` entries, the Matsubara
/// slot unused): `r (t) = n (t) - n (0) + int_0^t j dt`, the integral by
/// the Gregory weights of the order `order` with the start-up rule of
/// [`gregory_integral`] as implemented.
pub fn continuity_residual(n: &[f64], j: &[f64], h: f64, nt: i64, order: i64) -> Vec<f64> {
    let integrated = gregory_integral(j, h, nt, order);
    (0..=nt)
        .map(|tstp| {
            let k = tstp as usize + 1;
            n[k] - n[1] + integrated[k]
        })
        .collect()
}

/// The density of the physical site `i`: the sum of the diagonal elements
/// of its orbitals over the orbitals and the spins.
fn site_density(rho: &DenseMat, i: usize, n_orb: usize) -> f64 {
    (0..n_orb)
        .flat_map(|a| (0..SPIN).map(move |s| cluster_index(i, a, n_orb, s)))
        .map(|p| rho.get(p, p).re)
        .sum()
}

/// The current that leaves the physical site `i` at one step, summed over
/// its orbitals, the spins and the orbitals of the other sites `j != i`
/// (the bonds between distinct sites, so that a pair hopping inside one
/// site cancels): `J_i = - 2 Im sum_{a, b, sigma} h_(i a sigma)(j b sigma)
/// rho_(j b sigma)(i a sigma)` with the density matrix of the library
/// (`rho_ab = < c^dag_b c_a >`).
fn site_current(rho: &DenseMat, h: &DenseMat, i: usize, n_sites: usize, n_orb: usize) -> f64 {
    let mut out = 0.0;
    for j in 0..n_sites {
        if j == i {
            continue;
        }
        for a in 0..n_orb {
            for b in 0..n_orb {
                for s in 0..SPIN {
                    let (p, q) = (cluster_index(i, a, n_orb, s), cluster_index(j, b, n_orb, s));
                    out -= 2.0 * (h.get(p, q) * rho.get(q, p)).im;
                }
            }
        }
    }
    out
}

/// The continuity residuals of a cluster on the library steps `0..=nt`:
/// one row `[ t, site, residual ]` per step and physical site. `g` is the
/// Green's function of the cluster (one dense block), `h` its physical
/// one-particle Hamiltonian, `n_sites` the sites, `n_orb` the orbitals
/// per site and `order` the order of the Gregory weights.
pub fn continuity_series(
    g: &GreenSet,
    h: &TimeFunction,
    n_sites: usize,
    n_orb: usize,
    nt: i64,
    dt: f64,
    order: i64,
) -> Vec<Vec<f64>> {
    let gb = g.get(KPointIdx(0), 0);
    let d = SPIN * n_sites * n_orb;
    let steps = nt as usize + 2;
    let mut density = vec![vec![0.0; steps]; n_sites];
    let mut current = vec![vec![0.0; steps]; n_sites];
    for tstp in 0..=nt {
        let rho = density_matrix(gb, tstp);
        let hb = DenseMat::from_slice(d, d, h.block(tstp));
        for i in 0..n_sites {
            let k = tstp as usize + 1;
            density[i][k] = site_density(&rho, i, n_orb);
            current[i][k] = site_current(&rho, &hb, i, n_sites, n_orb);
        }
    }
    let residuals: Vec<Vec<f64>> = (0..n_sites)
        .map(|i| continuity_residual(&density[i], &current[i], dt, nt, order))
        .collect();
    let mut rows = Vec::new();
    for tstp in 0..=nt {
        for (i, r) in residuals.iter().enumerate() {
            rows.push(vec![tstp as f64 * dt, i as f64, r[tstp as usize]]);
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::complex::Complex;

    use crate::observables::bond_current_site;

    /// Synthetic one-element spectra on the frequencies `omega` with the
    /// spectral heights `heights` and the constant occupations
    /// `occupations` (the lesser transform is `2 pi i A n`).
    fn synthetic(
        omega: &[f64],
        heights: &[&[f64]],
        occupations: &[f64],
    ) -> (Vec<Spectrum>, Vec<Vec<DenseMat>>) {
        let mut spectra = Vec::new();
        let mut less = Vec::new();
        for (height, occupation) in heights.iter().zip(occupations) {
            let (mut s, mut l) = (Vec::new(), Vec::new());
            for &a in height.iter() {
                let mut mat = DenseMat::zeros(1);
                mat.set(0, 0, Complex::new(a, 0.0));
                s.push(mat);
                let mut lesser = DenseMat::zeros(1);
                lesser.set(0, 0, Complex::new(0.0, 2.0 * PI * a * occupation));
                l.push(lesser);
            }
            spectra.push(Spectrum {
                t_avg: 0,
                omega: omega.to_vec(),
                domega: 1.0,
                a: s,
            });
            less.push(l);
        }
        (spectra, less)
    }

    /// The peaks are the maxima of the segments above the half of the
    /// largest maximum of the element, one per segment, at their energies
    /// and with the occupations of the lesser component; a maximum at the
    /// half itself does not count, and the cutoff keeps the energies
    /// inside it.
    #[test]
    fn peaks_are_the_segments_above_the_half_maximum() {
        let omega = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0];
        let first = [0.1, 2.0, 0.1, 0.05, 3.0, 0.2, 0.1, 0.3];
        let second = [4.0, 0.1, 0.1, 0.1, 0.1, 0.1, 2.0, 2.1];
        let (a, less) = synthetic(&omega, &[&first, &second], &[0.3, 0.8]);
        let peaks = fdt_peaks(&a, &less, None);
        let found: Vec<(f64, f64)> = peaks.iter().map(|p| (p.eps, p.height)).collect();
        assert_eq!(found, [(-2.0, 2.0), (1.0, 3.0), (-3.0, 4.0), (4.0, 2.1)]);
        for (p, n) in peaks.iter().zip([0.3, 0.3, 0.8, 0.8]) {
            assert!((p.occupation - n).abs() <= 1e-15, "{p:?}");
        }
        // the cutoff 2.5: the second block keeps a small maximum of its
        // own above the half of its largest maximum inside the cutoff
        let peaks = fdt_peaks(&a, &less, Some(2.5));
        let found: Vec<(f64, f64)> = peaks.iter().map(|p| (p.eps, p.height)).collect();
        assert_eq!(found, [(-2.0, 2.0), (1.0, 3.0), (-2.0, 0.1)]);
    }

    /// The peaks of one block per energy of the Fermi function at the
    /// temperature `t` and the chemical potential `mu`.
    fn fermi_peaks(omega: &[f64], mu: f64, t: f64) -> Vec<Peak> {
        let occupation: Vec<f64> = omega
            .iter()
            .map(|&eps| 1.0 / (1.0 + ((eps - mu) / t).exp()))
            .collect();
        let heights: Vec<Vec<f64>> = (0..omega.len())
            .map(|k| {
                (0..omega.len())
                    .map(|m| if m == k { 1.0 + k as f64 } else { 0.01 })
                    .collect()
            })
            .collect();
        let refs: Vec<&[f64]> = heights.iter().map(Vec::as_slice).collect();
        let (a, less) = synthetic(omega, &refs, &occupation);
        fdt_peaks(&a, &less, None)
    }

    /// The fit recovers the temperature and the chemical potential of the
    /// Fermi function that generated the peaks, from the equilibrium start
    /// and from a start far away (the step is bounded by one).
    #[test]
    fn fit_recovers_the_temperature_and_the_chemical_potential() {
        let (mu, t) = (0.2, 0.3);
        let peaks = fermi_peaks(&[-2.0, -0.5, 0.7, 1.9], mu, t);
        assert_eq!(peaks.len(), 4);
        for beta in [5.0, 50.0] {
            let (t_eff, mu_fit, _) = effective_temperature(&peaks, beta, 0.0).unwrap();
            eprintln!("fit from beta {beta}: T_eff {t_eff:.12}, mu {mu_fit:.12}");
            assert!(
                (t_eff - t).abs() <= 1e-9 && (mu_fit - mu).abs() <= 1e-9,
                "{t_eff:.3e} {mu_fit:.3e}"
            );
        }
    }

    /// A population inversion is a Fermi function of a negative
    /// temperature: the fit reports the negative `T_eff`.
    #[test]
    fn population_inversion_is_a_negative_temperature() {
        let (mu, t) = (0.1, -0.4);
        let peaks = fermi_peaks(&[-1.0, 0.0, 1.0, 2.0], mu, t);
        let (t_eff, mu_fit, _) = effective_temperature(&peaks, 5.0, 0.0).unwrap();
        eprintln!("inversion: T_eff {t_eff:.12}, mu {mu_fit:.12}");
        assert!(t_eff < 0.0 && (t_eff - t).abs() <= 1e-7, "{t_eff:.3e}");
        assert!((mu_fit - mu).abs() <= 1e-7, "{mu_fit:.3e}");
    }

    /// One peak, two peaks at the same energy, a saturated second peak and
    /// a fit without a slope are reported.
    #[test]
    fn errors_are_reported() {
        let fit = |omega: &[f64], heights: &[&[f64]], occupations: &[f64]| {
            let (a, less) = synthetic(omega, heights, occupations);
            effective_temperature(&fdt_peaks(&a, &less, None), 5.0, 0.0)
        };
        assert_eq!(
            fit(&[0.0, 1.0], &[&[3.0, 0.1]], &[0.5]),
            Err(FdtError::NotIdentifiable)
        );
        assert_eq!(
            fit(&[0.0, 1.0], &[&[3.0, 0.1], &[2.0, 0.1]], &[0.5, 0.2]),
            Err(FdtError::NotIdentifiable)
        );
        // the second peak is resolved but lies far above the largest
        // maximum and is saturated at the starting point
        assert_eq!(
            fit(&[40.0, 900.0], &[&[3.0, 0.1], &[0.1, 3.0]], &[0.5, 0.3]),
            Err(FdtError::RankDeficient)
        );
        assert_eq!(
            fit(&[0.0, 1.0], &[&[1.0, 3.0], &[3.0, 1.0]], &[0.5, 0.5]),
            Err(FdtError::Degenerate)
        );
        assert_eq!(
            FdtError::NotIdentifiable.to_string(),
            "fewer than two peaks at distinct energies: not identifiable"
        );
    }

    /// A peak whose occupation is not resolved from 0 and 1 at the
    /// accuracy of the run is left out of the fit (revision of
    /// 2026-12-04): with the saturated pole `- 2.5` (`1 - n = e^{- 12.5}`)
    /// added to the Fermi peaks of `mu = 0`, `t = 0.2` and the accuracy
    /// `1e-5`, the fit equals the one of the resolved peaks alone and
    /// counts them; with the accuracy of a stationary run the pole enters
    /// the fit again; with one resolved peak alone the step is unresolved.
    #[test]
    fn saturated_peaks_are_left_out() {
        let (mu, t) = (0.0, 0.2);
        let resolved = fermi_peaks(&[-0.5, 0.5], mu, t);
        let deep = Peak {
            eps: -2.5,
            height: 4.0,
            occupation: 1.0 - (-12.5f64).exp(),
        };
        let mut peaks = resolved.clone();
        peaks.push(deep);
        let (t_eff, mu_fit, n) = effective_temperature(&peaks, 5.0, 1e-5).unwrap();
        let (t_ref, mu_ref, m) = effective_temperature(&resolved, 5.0, 1e-5).unwrap();
        assert_eq!((n, m), (2, 2));
        assert!((t_eff - t_ref).abs() <= 1e-12 && (mu_fit - mu_ref).abs() <= 1e-12);
        assert_eq!(effective_temperature(&peaks, 5.0, 0.0).unwrap().2, 3);
        // one resolved peak alone (the upper pole at the accuracy 1e-5)
        let ring = [
            deep,
            Peak {
                eps: 1.5,
                height: 1.0,
                occupation: (-7.5f64).exp(),
            },
        ];
        assert_eq!(
            effective_temperature(&ring, 5.0, 1e-5),
            Err(FdtError::Unresolved)
        );
        assert_eq!(
            FdtError::Unresolved.to_string(),
            "fewer than two peaks at distinct energies with an occupation resolved at the accuracy of the run"
        );
    }

    /// The density matrix per spin of the free dimer with the hopping
    /// `tau` at `mu` and `beta` after the quench of the on-site energy of
    /// the site `0` from `0` to `delta` at `t = 0` (row major):
    /// `rho (t) = U rho_0 U^dag` with the thermal state
    /// `rho_0 = f (h_0 - mu)` of `h_0 = [[0, tau], [tau, 0]]` and
    /// `U = exp (- i h_1 t)`, `h_1 = [[delta, tau], [tau, 0]]`.
    fn dimer_rho(t: f64, tau: f64, delta: f64, mu: f64, beta: f64) -> [Complex; 4] {
        // the eigenmodes of h_0 are (1, +-1) / sqrt 2 with the energies +- tau
        let f = |eps: f64| 1.0 / (1.0 + (beta * (eps - mu)).exp());
        let (fp, fm) = (f(tau), f(-tau));
        let real = |x: f64| Complex::new(x, 0.0);
        let rho0 = [
            real(0.5 * (fp + fm)),
            real(0.5 * (fp - fm)),
            real(0.5 * (fp - fm)),
            real(0.5 * (fp + fm)),
        ];
        // h_1 = delta / 2 + d . sigma with d = (tau, 0, delta / 2)
        let r = (tau * tau + 0.25 * delta * delta).sqrt();
        let (c, k) = ((r * t).cos(), (r * t).sin() / r);
        let phase = Complex::new(0.0, -0.5 * delta * t).exp();
        // U = phase [ c I - i k (d . sigma) ]
        let u = [
            phase * Complex::new(c, -k * 0.5 * delta),
            phase * Complex::new(0.0, -k * tau),
            phase * Complex::new(0.0, -k * tau),
            phase * Complex::new(c, k * 0.5 * delta),
        ];
        let mul = |x: &[Complex; 4], y: &[Complex; 4]| {
            let e = |a: usize, b: usize| x[2 * a] * y[b] + x[2 * a + 1] * y[2 + b];
            [e(0, 0), e(0, 1), e(1, 0), e(1, 1)]
        };
        let cj = |z: Complex| Complex::new(z.re, -z.im);
        let udag = [cj(u[0]), cj(u[2]), cj(u[1]), cj(u[3])];
        mul(&mul(&u, &rho0), &udag)
    }

    /// The density of the site `0` and the current `J_{0 -> 1}` of the
    /// dimer on the KB steps of a grid of `nt` steps `h` (the Matsubara
    /// slot zero): `n_0 = 2 Re rho_00` and `J_{0 -> 1} = - 4 Im [ tau rho_10 ]`.
    fn dimer_series(
        nt: i64,
        h: f64,
        tau: f64,
        delta: f64,
        mu: f64,
        beta: f64,
    ) -> (Vec<f64>, Vec<f64>) {
        let mut n = vec![0.0; nt as usize + 2];
        let mut j = vec![0.0; nt as usize + 2];
        for tstp in 0..=nt {
            let rho = dimer_rho(tstp as f64 * h, tau, delta, mu, beta);
            n[tstp as usize + 1] = 2.0 * rho[0].re;
            j[tstp as usize + 1] = -4.0 * rho[2].scale(tau).im;
        }
        (n, j)
    }

    /// The largest absolute residual of the series.
    fn worst(n: &[f64], j: &[f64], h: f64, nt: i64) -> f64 {
        continuity_residual(n, j, h, nt, 4)
            .into_iter()
            .fold(0.0f64, |m, x| m.max(x.abs()))
    }

    /// The residual of the analytic dimer with a current decreases under
    /// the refinement of the time step (the Gregory quadrature carries a
    /// truncation error in the step), and without the quench the current
    /// vanishes and the residual stays at rounding.
    #[test]
    fn analytic_dimer_residual_decreases_with_the_step() {
        let (tau, mu, beta) = (1.0, 0.2, 5.0);
        let mut residuals = Vec::new();
        for n in [40i64, 80, 160] {
            let h = 2.0 / n as f64;
            let (density, current) = dimer_series(n, h, tau, 0.5, mu, beta);
            residuals.push(worst(&density, &current, h, n));
        }
        eprintln!(
            "analytic dimer, residual at h, h/2, h/4: {:.3e} / {:.3e} / {:.3e}",
            residuals[0], residuals[1], residuals[2]
        );
        assert!(
            residuals[1] < residuals[0] && residuals[2] < residuals[1],
            "{residuals:?}"
        );
        let (density, current) = dimer_series(40, 0.05, tau, 0.0, mu, beta);
        let still = worst(&density, &current, 0.05, 40);
        eprintln!("analytic dimer without the quench, residual: {still:.3e}");
        assert!(still <= 1e-13, "{still:.3e}");
    }

    /// For a real Hamiltonian the current of the contract equals the bond
    /// current of `bond.rs`, and the currents of the two sites of a dimer
    /// are opposite; the density of a site sums its orbitals and spins.
    #[test]
    fn site_current_equals_the_bond_current_for_a_real_hamiltonian() {
        // two sites of one orbital, two spins: a real symmetric hopping
        // and a Hermitian density matrix with complex off-diagonal elements
        let mut h = DenseMat::zeros(4);
        let mut rho = DenseMat::zeros(4);
        for s in 0..SPIN {
            let (p, q) = (cluster_index(0, 0, 1, s), cluster_index(1, 0, 1, s));
            h.set(p, q, Complex::new(0.7, 0.0));
            h.set(q, p, Complex::new(0.7, 0.0));
            let z = Complex::new(0.1 * (s as f64 + 1.0), 0.05 * (s as f64 + 2.0));
            rho.set(p, q, z);
            rho.set(q, p, Complex::new(z.re, -z.im));
            rho.set(p, p, Complex::new(0.3 + 0.1 * s as f64, 0.0));
            rho.set(q, q, Complex::new(0.4 + 0.1 * s as f64, 0.0));
        }
        let out = site_current(&rho, &h, 0, 2, 1);
        let bond = bond_current_site(&rho, &h, 0, 1, 1);
        assert!((out - bond).abs() <= 1e-15, "{out:.3e} vs {bond:.3e}");
        assert!(out.abs() > 1e-3);
        assert!((out + site_current(&rho, &h, 1, 2, 1)).abs() <= 1e-15);
        assert!((site_density(&rho, 0, 1) - 0.7).abs() <= 1e-15);
        assert!((site_density(&rho, 1, 1) - 0.9).abs() <= 1e-15);
    }
}
