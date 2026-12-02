//
// Project : QuYuan (曲院)
// File    : tests/util/input.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the common input of the acceptance case tables
//

//! The common input of the acceptance case tables of PLAN.md section 6.1
//! and the two test profiles, selected by `FEYNMAN_TEST_PROFILE`.

use std::env;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign, TimeFunction};

use kadanoffbaym::equilibrium::from_ham;

/// Chemical potential `mu` of the common input.
pub const MU: f64 = 0.1;

/// Real time step `h` of the common input.
pub const HSTEP: f64 = 0.05;

/// Numerical parameters of a test profile; `tmax = nt * HSTEP`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TestGrid {
    /// Number of real-time steps.
    pub nt: i64,

    /// Number of Matsubara intervals.
    pub ntau: i64,

    /// Inverse temperature.
    pub beta: f64,
}

/// `true` under `FEYNMAN_TEST_PROFILE=release`, `false` for the quick
/// profile (the default).
pub fn is_release() -> bool {
    env::var("FEYNMAN_TEST_PROFILE").is_ok_and(|v| v == "release")
}

/// The grid of the active test profile.
pub fn test_grid() -> TestGrid {
    if is_release() {
        TestGrid {
            nt: 40,
            ntau: 64,
            beta: 4.0,
        }
    } else {
        TestGrid {
            nt: 20,
            ntau: 24,
            beta: 2.0,
        }
    }
}

/// The constant part `Ha` of the time-dependent Hamiltonian.
pub fn ham_a() -> DenseMat {
    DenseMat::from_rows(&[
        vec![Complex::new(-0.4, 0.0), Complex::new(0.0, 0.1)],
        vec![Complex::new(0.0, -0.1), Complex::new(0.6, 0.0)],
    ])
}

/// The driven part `Hb` of the time-dependent Hamiltonian.
pub fn ham_b() -> DenseMat {
    DenseMat::from_rows(&[
        vec![Complex::new(0.3, 0.0), Complex::new(0.2, 0.0)],
        vec![Complex::new(0.2, 0.0), Complex::new(-0.2, 0.0)],
    ])
}

/// The common input `H(t) = Ha + a(t) Hb`, `a(t) = 0.3 cos(1.7 t)`, on
/// the steps `-1..=nt` (`-1` is the Matsubara slot, where `t = 0`).
pub fn time_dependent_hamiltonian(nt: i64, hstep: f64) -> TimeFunction {
    let (ha, hb) = (ham_a(), ham_b());
    let mut ham = TimeFunction::new(nt as usize, 2, 2, Complex::ZERO);
    for t in -1..=nt {
        let a = 0.3 * (1.7 * t.max(0) as f64 * hstep).cos();
        for i in 0..2 {
            for j in 0..2 {
                ham.set(t, i, j, ha.get(i, j) + hb.get(i, j).scale(a));
            }
        }
    }
    ham
}

/// The given self-energy `0.3 G0[Hb]` of the common input, with
/// `mu_s = 0.1`; a `2 x 2` function on the contour `c`.
pub fn test_sigma(c: &Contour) -> ContourGreen {
    let mut sigma = ContourGreen::new(c, Sign::Fermi, Complex::ZERO);
    from_ham(&mut sigma, MU, &ham_b(), c.beta, c.dt());
    sigma.smul(Complex::new(0.3, 0.0));
    sigma
}

/// Largest absolute element difference of all four components.
pub fn max_abs_difference(a: &ContourGreen, b: &ContourGreen) -> f64 {
    let of = |x: &[Complex], y: &[Complex]| {
        x.iter()
            .zip(y)
            .map(|(p, q)| (*p - *q).abs())
            .fold(0.0, f64::max)
    };
    of(a.mat.raw(), b.mat.raw())
        .max(of(a.ret.raw(), b.ret.raw()))
        .max(of(a.lmix.raw(), b.lmix.raw()))
        .max(of(a.less.raw(), b.less.raw()))
}
