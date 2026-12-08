//
// Project : QuYuan (曲院)
// File    : src/observables/optical.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the RPA optical response of a lattice
//

//!
//! The optical response of a solved lattice at the RPA level, without
//! vertex correction (`docs/acceptance/v2-contracts.md`, section 9): the
//! diamagnetic term, the Kubo bubble of the paramagnetic current, the
//! two-time response to a pulse of the electric field and its windowed
//! Wigner transform, the optical conductivity.
//!
//! *Remarks* : *Conventions*
//!
//! Units `e = hbar = 1` and the electron charge `-1`; the axis is the
//! first Cartesian one and the Peierls phase is `k - A(t)`
//! (`docs/theory/lattice.md`, section 2). `a_field` is the vector
//! potential on the KB steps (the Matsubara slot first, zero there) and
//! `h` the real-time step; the steps of the kernel are library steps.
//! The current operator is the velocity block of `Lattice::velocity`,
//! the one of the current observable, and the diamagnetic term carries
//! the curvature block of `Lattice::curvature`.
//!
//! *Remarks* : *Response*
//!
//! The response of the current to a delta pulse of the field at `s` is
//! the two-time kernel
//!
//! ```math
//! sigma (t, s) = K (t) + int_s^t chi^R (t, u) du,  t >= s,
//! ```
//!
//! the diamagnetic contact term plus the integral of the Kubo bubble
//! along the segment. The integral takes the row `n = (t - s) / h` of
//! the Gregory weights of the solver order by the distance from the end
//! of the segment, as the retarded convolution of the library does: the
//! rows `n >= k + 1` weigh the points of the segment, the start-up rows
//! `n <= k` the `k + 1` points ending at `t`, so a probe step must be
//! at least the solver order. The kernel is evaluated on demand; no
//! two-time kernel is stored.
//!
//! *Remarks* : *Drude weight*
//!
//! The windowed transform of a constant is the window kernel, not a
//! delta function: a finite window cannot carry the Drude weight. For
//! the stationary free reference the Kubo bubble vanishes and the Drude
//! weight is the diamagnetic term, `D = K`; it is written into the zero
//! frequency row and the transform is applied to `sigma - D`. In any
//! other case the rows are those of the windowed kernel itself and no
//! Drude weight is asserted (section 9.4).
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use crate::greens::{GreenSet, KPointIdx};
use crate::model::{Coupling, Lattice};

use crate::greens::SPIN;

use crate::observables::WindowShape;

use crate::observables::{frequencies, kinetic_energy, wigner_shaped};

/// The diamagnetic term of the optical response at the step `tstp`,
/// `K = sum_{k sigma} w_k Re Tr[ rho_{k sigma} eps'' (k - A) ]`: the
/// curvature block of [`Lattice::curvature`] with the density matrix of
/// the step, the contact term of the shift `k -> k - A`.
pub fn diamagnetic(tstp: i64, lattice: &Lattice, g: &GreenSet, a_field: &[f64], h: f64) -> f64 {
    (0..lattice.nk())
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| {
            let c = curvature(lattice, k, tstp, a_field, h);
            let rho = density_matrix(g.get(KPointIdx(k), spin), tstp);
            kinetic_energy(c.raw(), &rho)
        })
        .sum::<f64>()
        * lattice.weight()
}

/// The Kubo bubble of the paramagnetic current for `t > m`, along the
/// first Cartesian axis,
/// `chi^R_jj (t, m) = -i sum_{k sigma} w_k Tr[ v_k (t) G^R (t, m) v_k (m) G^< (m, t) + v_k (t) G^< (t, m) v_k (m) G^A (m, t) ]`
/// with the spin blocks `G_{k sigma}` of `g`, the velocity blocks of
/// [`Lattice::velocity`] at `k - A` and `G^A (m, t) = [ G^R (t, m) ]^dag`.
/// For a single band the trace is the product
/// `v (t) v (m) [ G^R G^< + G^< G^A ]` of the contract (section 9.2),
/// and the bubble of a free band vanishes.
pub fn bubble(t: i64, m: i64, lattice: &Lattice, g: &GreenSet, a_field: &[f64], h: f64) -> Complex {
    let mut chi = Complex::ZERO;
    for k in 0..lattice.nk() {
        let vt = velocity(lattice, k, t, a_field, h);
        let vm = velocity(lattice, k, m, a_field, h);
        for spin in 0..SPIN {
            let gb = g.get(KPointIdx(k), spin);
            let gr = gb.ret_block(t, m);
            chi += vt
                .mat_mul(&gr)
                .mat_mul(&vm)
                .mat_mul(&gb.less_block(m, t))
                .trace();
            chi += vt
                .mat_mul(&gb.less_block(t, m))
                .mat_mul(&vm)
                .mat_mul(&gb.adv_block(m, t))
                .trace();
        }
    }
    Complex::new(0.0, -1.0) * chi.scale(lattice.weight())
}

/// The two-time response to a delta pulse of the electric field at the
/// step `s`, `sigma (t, s) = K (t) + int_s^t chi^R (t, u) du` for
/// `t >= s`: [`diamagnetic`] plus the segment integral of [`bubble`] by
/// the Gregory weights of the order of `integ` (the module remarks); the
/// step `t` must be at least that order.
pub fn response(
    t: i64,
    s: i64,
    lattice: &Lattice,
    g: &GreenSet,
    a_field: &[f64],
    h: f64,
    integ: &Integrator,
) -> Complex {
    assert!(t >= s, "response: t >= s, got {t} and {s}");
    let k = integ.k as usize;
    assert!(
        t as usize >= k,
        "response: the step {t} must be at least the solver order {k}"
    );
    let n = (t - s) as usize;
    let mut acc = Complex::ZERO;
    for d in 0..=n.max(k) {
        acc += bubble(t, t - d as i64, lattice, g, a_field, h).scale(integ.giw.at(n, d));
    }
    Complex::new(
        diamagnetic(t, lattice, g, a_field, h) + h * acc.re,
        h * acc.im,
    )
}

/// The windowed optical conductivity of a probe step at the RPA level
/// (`docs/acceptance/v2-contracts.md`, sections 9.3-9.4).
#[derive(Clone, Debug)]
pub struct Conductivity {
    /// The probe step `T`.
    pub t_avg: i64,

    /// The frequencies of the rows in ascending order: `omega > 0`, and
    /// the zero frequency first when the Drude weight is known.
    pub omega: Vec<f64>,

    /// `Re sigma` per frequency of `omega`.
    pub re: Vec<f64>,

    /// `Im sigma` per frequency of `omega`; the Drude weight in the
    /// zero-frequency row.
    pub im: Vec<f64>,

    /// The spectral weight of the regular part on the full grid,
    /// `(2 / pi) int_{0+}^inf Re sigma_reg d omega` with the half weights
    /// of the zero frequency and of the Nyquist frequency: the discrete
    /// integral picks the zero-delay sample, so it is `K - D` up to
    /// rounding (section 9.5); it does not validate the Drude weight.
    pub weight: f64,
}

impl Conductivity {
    /// The table rows `(T hstep, omega, Re sigma, Im sigma)`.
    pub fn rows(&self, hstep: f64) -> Vec<Vec<f64>> {
        let t = self.t_avg as f64 * hstep;
        self.omega
            .iter()
            .zip(&self.re)
            .zip(&self.im)
            .map(|((omega, re), im)| vec![t, *omega, *re, *im])
            .collect()
    }
}

/// The windowed Wigner transform of the two-time response about the
/// probe step `t_avg`: the samples `sigma (t_avg + s, t_avg - s)` on the
/// relative times `tau_s = 2 s hstep`, `s = 0..=window`, with the one-sided
/// Hann window, the half weight at `tau = 0`, the padding and the
/// frequency order of [`wigner_shaped`]; `response (t, s)` returns the kernel
/// for `t >= s`. With a known Drude weight (`drude = Some (D)`, the
/// stationary free reference) the weight is written into the
/// zero-frequency row, `Re sigma = 0` and `Im sigma = D`, and the
/// transform is applied to `sigma - D`; without it the rows are those of
/// the kernel itself. Only the positive frequencies are kept.
pub fn conductivity(
    t_avg: i64,
    window: usize,
    nfft: usize,
    hstep: f64,
    drude: Option<f64>,
    response: impl Fn(i64, i64) -> Complex,
) -> Conductivity {
    conductivity_shaped(
        WindowShape::Hann,
        t_avg,
        window,
        nfft,
        hstep,
        drude,
        response,
    )
}

/// [`conductivity`] with the window `shape`.
pub fn conductivity_shaped(
    shape: WindowShape,
    t_avg: i64,
    window: usize,
    nfft: usize,
    hstep: f64,
    drude: Option<f64>,
    response: impl Fn(i64, i64) -> Complex,
) -> Conductivity {
    assert!(window >= 1, "conductivity: the window is at least one step");
    assert!(
        nfft >= 2 * (window + 1) && nfft.is_multiple_of(2),
        "conductivity: an even nfft >= 2 (window + 1), got {nfft}"
    );
    // the response minus the Drude weight when it is known (section 9.4)
    let samples: Vec<Complex> = (0..=window as i64)
        .map(|s| response(t_avg + s, t_avg - s) - Complex::new(drude.unwrap_or(0.0), 0.0))
        .collect();
    let read = |t: i64, m: i64| &samples[((t - m) / 2) as usize..];
    let transformed = wigner_shaped(shape, 1, read, t_avg, window, nfft, hstep);
    let values: Vec<Complex> = transformed.iter().map(|mat| mat.get(0, 0)).collect();
    let mut omega = Vec::new();
    let mut re = Vec::new();
    let mut im = Vec::new();
    if let Some(d) = drude {
        omega.push(0.0);
        re.push(0.0);
        im.push(d);
    }
    for (w, z) in frequencies(nfft, hstep).into_iter().zip(&values) {
        if w > 0.0 {
            omega.push(w);
            re.push(z.re);
            im.push(z.im);
        }
    }
    Conductivity {
        t_avg,
        omega,
        re,
        im,
        // the full grid: the one-sided integral of the even real part
        // with the half weights equals the full sum, `d omega / pi = 1 / (nfft hstep)`
        weight: values.iter().map(|z| z.re).sum::<f64>() / (nfft as f64 * hstep),
    }
}

/// The velocity block `v_k` of the k point at the step `tstp`: the band
/// velocity at `k - A` with the couplings of the step; the initial
/// values and `A = 0` in the Matsubara slot.
fn velocity(lattice: &Lattice, k: usize, tstp: i64, a_field: &[f64], h: f64) -> DenseMat {
    let kv = lattice.k_point(KPointIdx(k));
    if tstp == MATSUBARA {
        lattice.velocity(&kv, 0.0, Coupling::initial)
    } else {
        lattice.velocity(&kv, a_field[tstp as usize + 1], |c| {
            c.value(tstp as f64 * h)
        })
    }
}

/// The curvature block `eps''_k` of the k point at the step `tstp`,
/// the band curvature at `k - A`; the rule of [`velocity`].
fn curvature(lattice: &Lattice, k: usize, tstp: i64, a_field: &[f64], h: f64) -> DenseMat {
    let kv = lattice.k_point(KPointIdx(k));
    if tstp == MATSUBARA {
        lattice.curvature(&kv, 0.0, Coupling::initial)
    } else {
        lattice.curvature(&kv, a_field[tstp as usize + 1], |c| {
            c.value(tstp as f64 * h)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::f64::consts::PI;

    use kadanoffbaym::types::Contour;

    use kadanoffbaym::equilibrium::from_ham;

    use crate::greens::SpinLayout;
    use crate::model::Term;

    use crate::observables::{current, one_particle_block};

    /// The real-time step and the probe step of the tests.
    const H: f64 = 0.05;

    const T0: i64 = 30;

    /// The Fermi function at the inverse temperature `5` of the tests.
    fn fermi(x: f64) -> f64 {
        1.0 / (1.0 + (5.0 * x).exp())
    }

    /// The free ring of `n` sites with the hopping `2 t cos k`.
    fn ring(n: usize, t: f64) -> Lattice {
        Lattice::new(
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
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// The free equilibrium Green's functions of the lattice on a
    /// contour of `nt` steps at the inverse temperature `5`, by
    /// `from_ham` per k point and spin; `mu` is the chemical potential.
    fn free(lattice: &Lattice, mu: f64, nt: i64) -> GreenSet {
        let contour = Contour::new(nt, 128, 4, 4, nt as f64 * H, 5.0);
        let mut g = GreenSet::zeros(
            &contour,
            SpinLayout::Diagonal {
                n_orb: lattice.n_site_orbitals(),
            },
            lattice.nk(),
        );
        for k in 0..lattice.nk() {
            let hb = one_particle_block(lattice, k, 0, MATSUBARA, H, 0.0);
            for spin in 0..SPIN {
                from_ham(g.get_mut(KPointIdx(k), spin), mu, &hb, 5.0, H);
            }
        }
        g
    }

    /// The stationary free reference: the Kubo bubble vanishes, the
    /// response is the diamagnetic term for every delay, the Drude
    /// weight is `D = K` and the regular part carries no weight (the
    /// f-sum of section 9.5 at the rounding level).
    #[test]
    fn free_ring_drude_weight() {
        let (n, hop) = (8, -0.5);
        let lattice = ring(n, hop);
        let g = free(&lattice, 0.0, 60);
        let a_field = vec![0.0; 62];
        let integ = Integrator::new(4);
        let (window, nfft) = (20_usize, 128);
        let w = window as i64;
        // the bubble on the Wigner grid and along the segments
        let mut worst = 0.0_f64;
        for x in T0 - w..=T0 + w {
            for m in T0 - w..x {
                worst = worst.max(bubble(x, m, &lattice, &g, &a_field, H).abs());
            }
        }
        assert!(worst < 1e-12, "{worst:.3e}");
        // K = sum_k w_k 2 f (2 t cos k) (- 2 t cos k)
        let mut want = 0.0;
        for k in 0..n {
            let eps = 2.0 * hop * (2.0 * PI * k as f64 / n as f64).cos();
            want += 2.0 * fermi(eps) * (-eps);
        }
        want /= n as f64;
        let d = diamagnetic(T0, &lattice, &g, &a_field, H);
        assert!((d - want).abs() < 1e-12, "{:.3e}", (d - want).abs());
        // the response: K for every delay of the window
        let mut worst = 0.0_f64;
        for s in T0 - w..=T0 {
            let sigma = response(T0, s, &lattice, &g, &a_field, H, &integ);
            worst = worst.max((sigma - Complex::new(want, 0.0)).abs());
        }
        assert!(worst < 1e-12, "{worst:.3e}");
        // the conductivity: the zero-frequency row carries D = K, the
        // regular part vanishes and its weight is K - D = 0
        let c = conductivity(T0, window, nfft, H, Some(d), |x, s| {
            response(x, s, &lattice, &g, &a_field, H, &integ)
        });
        assert_eq!(c.omega[0], 0.0);
        assert_eq!(c.re[0], 0.0);
        assert!((c.im[0] - d).abs() < 1e-14);
        let most = c.re[1..]
            .iter()
            .chain(&c.im[1..])
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        assert!(most < 1e-12, "{most:.3e}");
        assert!(c.weight.abs() < 1e-12, "{:.3e}", c.weight);
        // the positive frequencies once, ascending; `t = T h`
        assert_eq!(c.omega.len(), nfft / 2 + 1);
        assert!(c.omega.windows(2).all(|w| w[0] < w[1]));
        assert_eq!(c.rows(H)[0][0], T0 as f64 * H);
    }

    /// The reverse test of the plan: without the diamagnetic term the
    /// free response misses `K` and the regular part carries `- K`
    /// instead of `K - D = 0`.
    #[test]
    fn without_the_diamagnetic_term_the_free_case_fails() {
        let lattice = ring(8, -0.5);
        let g = free(&lattice, 0.0, 60);
        let a_field = vec![0.0; 62];
        let integ = Integrator::new(4);
        let d = diamagnetic(T0, &lattice, &g, &a_field, H);
        let bare = |x: i64, s: i64| {
            response(x, s, &lattice, &g, &a_field, H, &integ)
                - Complex::new(diamagnetic(x, &lattice, &g, &a_field, H), 0.0)
        };
        let miss = (bare(T0, T0 - 10) - Complex::new(d, 0.0)).abs();
        assert!(miss > 0.5 * d.abs(), "{miss:.3e}");
        let c = conductivity(T0, 20, 128, H, Some(d), bare);
        assert!((c.weight + d).abs() < 1e-12, "{:.3e}", c.weight + d);
    }

    /// The current operator of the bubble is the one of `current`: at a
    /// fixed density matrix a static shift `k -> k - A` tilts the
    /// current by `d j / dA = - K`.
    #[test]
    fn current_operator_agrees_with_the_current_observable() {
        let lattice = ring(8, -0.5);
        let g = free(&lattice, 0.0, 60);
        let a_field = vec![0.0; 62];
        let k_term = diamagnetic(T0, &lattice, &g, &a_field, H);
        let da = 1e-5;
        let slope =
            (current(T0, &lattice, &g, da, H) - current(T0, &lattice, &g, -da, H)) / (2.0 * da);
        assert!(
            (slope + k_term).abs() < 1e-9 * k_term.abs(),
            "{slope:.6e} {k_term:.6e}"
        );
    }

    /// The two-band lattice of one k point, a dimer cell with the
    /// displacement `1 / 2` between its sites, the site energies
    /// `( - 0.4, 0.3 )` and the hopping `- 0.6`.
    fn dimer() -> Lattice {
        Lattice::new(
            vec![1],
            vec![vec![1.0]],
            vec![vec![0.0], vec![0.5]],
            1,
            vec![Coupling::constant(-0.4), Coupling::constant(0.3)],
            vec![Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: Coupling::constant(-0.6),
            }],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// The closed form of the free dimer.
    struct DimerForm {
        /// The diamagnetic term `K`.
        k_term: f64,

        /// The amplitude of the interband bubble.
        amp: f64,

        /// The transition frequency `Delta = xi_0 - xi_1`.
        delta: f64,
    }

    /// The closed form of the free dimer in its band basis: the bubble
    /// is the interband transition `amp sin (Delta tau)` with
    /// `amp = -4 |v~_01|^2 (n_1 - n_0)`.
    fn dimer_form(lattice: &Lattice) -> DimerForm {
        let hb = one_particle_block(lattice, 0, 0, MATSUBARA, H, 0.0);
        let v = lattice.velocity(&[0.0], 0.0, Coupling::initial);
        let c = lattice.curvature(&[0.0], 0.0, Coupling::initial);
        let (e0, e1, t01) = (hb.get(0, 0).re, hb.get(1, 1).re, hb.get(0, 1).re);
        let mid = 0.5 * (e0 + e1);
        let r = (0.25 * (e0 - e1).powi(2) + t01 * t01).sqrt();
        let (xi0, xi1) = (mid - r, mid + r);
        let real = |x: f64| Complex::new(x, 0.0);
        let zero = Complex::ZERO;
        // the columns are the band eigenvectors, `(cos phi, sin phi)` of `xi_0`
        let phi = ((xi0 - e0) / t01).atan();
        let rot = DenseMat::from_rows(&[
            vec![real(phi.cos()), real(-phi.sin())],
            vec![real(phi.sin()), real(phi.cos())],
        ]);
        let diag = DenseMat::from_rows(&[vec![real(xi0), zero], vec![zero, real(xi1)]]);
        let back = rot.mat_mul(&diag).mat_mul(&rot.adjoint());
        for a in 0..2 {
            for b in 0..2 {
                assert!((back.get(a, b) - hb.get(a, b)).abs() < 1e-14);
            }
        }
        // the velocity in the band basis, `R^dag v R`
        let vb = rot.adjoint().mat_mul(&v).mat_mul(&rot);
        let (n0, n1) = (fermi(xi0), fermi(xi1));
        let occ = DenseMat::from_rows(&[vec![real(n0), zero], vec![zero, real(n1)]]);
        // K = 2 Re Tr[ R n R^dag c ], the spin sum
        let rho = rot.mat_mul(&occ).mat_mul(&rot.adjoint());
        DimerForm {
            k_term: 2.0 * rho.mat_mul(&c).trace().re,
            amp: -4.0 * vb.get(0, 1).abs().powi(2) * (n1 - n0),
            delta: xi0 - xi1,
        }
    }

    /// The bubble of the two-band dimer is the interband transition and
    /// the response follows the closed form; with the Drude weight of
    /// the Abel limit the regular part carries `K - D` and peaks at the
    /// transition frequency. The Drude weight of the free dimer vanishes
    /// exactly, `K = - amp / Delta`.
    #[test]
    fn two_band_dimer_against_the_closed_form() {
        let lattice = dimer();
        let g = free(&lattice, 0.0, 60);
        let a_field = vec![0.0; 62];
        let integ = Integrator::new(4);
        let (window, nfft) = (26_usize, 128);
        let w = window as i64;
        let form = dimer_form(&lattice);
        let d = form.k_term + form.amp / form.delta;
        assert!(d.abs() < 1e-14, "{d:.3e}");
        let mut worst = 0.0_f64;
        for x in T0 - w..=T0 + w {
            for m in T0 - w..x {
                let tau = (x - m) as f64 * H;
                let got = bubble(x, m, &lattice, &g, &a_field, H)
                    - Complex::new(form.amp * (form.delta * tau).sin(), 0.0);
                worst = worst.max(got.abs());
            }
        }
        assert!(worst < 1e-12, "{worst:.3e}");
        let k_term = diamagnetic(T0, &lattice, &g, &a_field, H);
        assert!((k_term - form.k_term).abs() < 1e-12);
        // the response D - (amp / Delta) cos (Delta tau): the accuracy
        // of the Gregory segment integral
        let mut worst = 0.0_f64;
        for s in T0 - w..=T0 {
            let tau = (T0 - s) as f64 * H;
            let want = d - (form.amp / form.delta) * (form.delta * tau).cos();
            let got = response(T0, s, &lattice, &g, &a_field, H, &integ);
            worst = worst.max((got - Complex::new(want, 0.0)).abs());
        }
        assert!(worst < 1e-8, "{worst:.3e}");
        // the regular part carries K - D at the rounding level and
        // peaks at the transition frequency
        let c = conductivity(T0, window, nfft, H, Some(d), |x, s| {
            response(x, s, &lattice, &g, &a_field, H, &integ)
        });
        let miss = c.weight - (form.k_term - d);
        assert!(miss.abs() < 1e-12, "{:.3e}", miss);
        assert_eq!(c.re[0], 0.0);
        assert!((c.im[0] - d).abs() < 1e-14);
        let (peak, height) = c.omega[1..]
            .iter()
            .zip(&c.re[1..])
            .max_by(|p, q| p.1.total_cmp(q.1))
            .unwrap();
        assert!(*height > 0.0);
        assert!(
            (peak - form.delta.abs()).abs() <= PI / (nfft as f64 * H),
            "{peak}"
        );
    }

    /// The Abel limit of section 9.4 for the single mode of the dimer:
    /// `Re int_0^H e^{- eta tau} chi (tau) d tau` misses `amp / Delta`
    /// by at most the tail bound `| amp | e^{- eta H} / eta` plus the
    /// bias bound `| amp / Delta | eta^2 / (eta^2 + Delta^2)`; here
    /// `H = 3`, `eta = 1` and the Gregory weights of the full row.
    #[test]
    fn abel_limit_stays_within_the_bounds() {
        let lattice = dimer();
        let (nt, eta) = (60, 1.0);
        let g = free(&lattice, 0.0, nt);
        let a_field = vec![0.0; nt as usize + 2];
        let integ = Integrator::new(4);
        let form = dimer_form(&lattice);
        let mut acc = 0.0;
        for n in 0..=nt {
            let w = integ.giw.at(nt as usize, n as usize);
            let tau = n as f64 * H;
            acc += w * (-eta * tau).exp() * bubble(nt, nt - n, &lattice, &g, &a_field, H).re;
        }
        let tail = form.amp.abs() * (-eta * nt as f64 * H).exp() / eta;
        let bias =
            (form.amp / form.delta).abs() * eta * eta / (eta * eta + form.delta * form.delta);
        assert!((H * acc - form.amp / form.delta).abs() <= tail + bias);
    }
}
