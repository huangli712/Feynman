//
// Project : QuYuan (曲院)
// File    : src/observables/phonon.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the phonon observables of the Holstein model
//

//!
//! The phonon observables of the lattice Holstein model
//! (`docs/theory/migdal.md`, section 5): the momentum fluctuation of a
//! phonon mode from the mixed derivative of the lesser component of its
//! propagator on the diagonal, the phonon number per cell from the second
//! moments of `X` and `P`, the phonon energy per cell and the
//! electron-phonon interaction energy per cell; the number of a single
//! mode and the decomposition of the number of the cell.
//!
//! *Remarks* : *Mixed Derivative*
//!
//! `P_q = X'_q / Omega_q`, so `< P_q P_{-q} >` is the derivative of
//! `< X_q X_{-q} >` with respect to both time arguments on the diagonal.
//! The imaginary part of `D^< (t, t')` is even under the swap of `t` and
//! `t'` (its real part is odd), so the derivative is the mixed difference
//! of the imaginary part alone and the stencil reads stored elements only.
//! The Matsubara slot uses `- D^M'' (0) / Omega^2`.
//!

use kadanoffbaym::types::ContourGreen;
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::math::deriv1_matsubara;

/// The scratch of the derivatives: two contour functions of the grid and
/// the block shape of the propagator.
pub type Scratch = [ContourGreen; 2];

/// The momentum fluctuation `i [d_1 d_2 D^<] (t, t)` of a phonon mode at
/// the library step `tstp` (`< P P > / N` once divided by `Omega^2`): the
/// mixed difference of the imaginary part of `D^<` on the one-sided
/// stencil of the highest order that fits the grid, taken on its side
/// with more steps; `h` is the time step.
///
/// Two one-sided derivatives in a row (the right derivative along the
/// column, then the left one along the row) amplify the irregularities of
/// a propagated propagator by `(sum |w| / h)^2` and lose the fluctuation
/// of a solved phonon; the single mixed difference of four points
/// amplifies them by `36 / h^2` only.
pub fn momentum_fluctuation(tstp: i64, d: &ContourGreen, h: f64) -> f64 {
    let nt = d.nt as i64;

    // the side with more steps (the past one on a tie) and its room
    let past = tstp >= nt - tstp;
    let room = if past { tstp } else { nt - tstp };
    let weights: &[f64] = match room {
        3.. => &[11.0 / 6.0, -3.0, 1.5, -1.0 / 3.0],
        2 => &[0.5, -2.0, 1.5],
        1 => &[1.0, -1.0],
        _ => panic!("momentum_fluctuation: step {tstp} of {nt} has no neighbour"),
    };

    // the backward weights serve both sides: the sign of the forward ones
    // cancels in the double product
    let sign = if past { -1 } else { 1 };
    let mut acc = 0.0;
    for (i, bi) in weights.iter().enumerate() {
        for (j, bj) in weights.iter().enumerate() {
            let (t1, t2) = (tstp + sign * i as i64, tstp + sign * j as i64);
            acc += bi * bj * d.get_less(t1.min(t2), t1.max(t2), 0, 0).im;
        }
    }
    -acc / (h * h)
}

/// The momentum fluctuation of the Matsubara slot, `- D^M'' (0) /
/// Omega^2`.
pub fn momentum_fluctuation_matsubara(
    d: &ContourGreen,
    omega: f64,
    integ: &Integrator,
    beta: f64,
    scratch: &mut Scratch,
) -> f64 {
    let [first, second] = scratch;
    deriv1_matsubara(first, d, integ, beta);
    deriv1_matsubara(second, first, integ, beta);
    -second.get_mat(0, 0, 0).re / (omega * omega)
}

/// The phonon number per cell from the second moments `< X_R^2 >` and
/// `< P_R^2 >`: `(< X_R^2 > + < P_R^2 > - 2) / 4`, `n_B` for a free mode.
pub fn phonon_number(x2: f64, p2: f64) -> f64 {
    (x2 + p2 - 2.0) / 4.0
}

/// The phonon energy of a mode of the initial frequency `omega0` whose
/// frequency is driven (`docs/theory/migdal.md`, section 3):
/// `[d1 d2 D^< + Omega (t)^2 x2] / (4 Omega_0)` from the fluctuation `x2
/// = i D^< (t, t)` and the momentum fluctuation `d1 d2 D^< (t, t)`
/// (`momentum_fluctuation`), in the normalization `X = b + b^dag` of the
/// initial frequency; at a constant frequency `Omega (t) = Omega_0` it is
/// the term `Omega_q ( x2_q + p2_q ) / 4` of `phonon_energy`.
pub fn mode_energy_driven(x2: f64, momentum2: f64, omega0: f64, omega: f64) -> f64 {
    (momentum2 + omega * omega * x2) / (4.0 * omega0)
}

/// The phonon number of a driven mode at the real-time step `tstp`:
/// `n + 1 / 2 = E / Omega (t)`, the energy of `mode_energy_driven` over
/// the frequency `omega` of the step, from the fluctuation `- D^< (t, t)`
/// and `momentum_fluctuation`; at a constant frequency it is
/// `mode_occupation`.
pub fn mode_occupation_driven(tstp: i64, d: &ContourGreen, omega0: f64, omega: f64, h: f64) -> f64 {
    let x2 = -d.get_less(tstp, tstp, 0, 0).im;
    mode_energy_driven(x2, momentum_fluctuation(tstp, d, h), omega0, omega) / omega - 0.5
}

/// The phonon number of the mode of the frequency `omega` at the
/// real-time step `tstp`: `phonon_number` of the fluctuation
/// `x2 = i D^< (t, t)` and of the momentum fluctuation
/// `p2 = < P P > / Omega^2`, the contributions of the mode to `< X_R^2 >`
/// and `< P_R^2 >`; the weight `w_q` of the mode is not applied.
pub fn mode_occupation(tstp: i64, d: &ContourGreen, omega: f64, h: f64) -> f64 {
    let x2 = -d.get_less(tstp, tstp, 0, 0).im;
    phonon_number(x2, momentum_fluctuation(tstp, d, h) / (omega * omega))
}

/// The phonon number of the mode of the frequency `omega` in the
/// Matsubara slot: the fluctuation `- D^M (0)` and
/// `momentum_fluctuation_matsubara`, already divided by `Omega^2`.
pub fn mode_occupation_matsubara(
    d: &ContourGreen,
    omega: f64,
    integ: &Integrator,
    beta: f64,
    scratch: &mut Scratch,
) -> f64 {
    let x2 = -d.get_mat(0, 0, 0).re;
    phonon_number(
        x2,
        momentum_fluctuation_matsubara(d, omega, integ, beta, scratch),
    )
}

/// The phonon number per cell from the coherent part `( x^2 + p^2 ) / 4`
/// and the modes `sum_q w_q n_ph (q)`: the decomposition of the number of
/// the cell into the coherent amplitude and the fluctuating modes (the
/// weights of the modes sum to one).
pub fn cell_occupation(x: f64, p: f64, weight: f64, modes: &[f64]) -> f64 {
    (x * x + p * p) / 4.0 + weight * modes.iter().sum::<f64>()
}

/// The phonon energy per cell: the coherent part `Omega_0 (x^2 + p^2) / 4`
/// of the `q = 0` mode and `1 / 4 sum_q w_q Omega_q ( x2_q + p2_q )`, the
/// fluctuations `x2_q = i D_q^< (t, t)` and `p2_q = < P_q P_{-q} > / N` of
/// every mode.
pub fn phonon_energy(
    omega0: f64,
    x: f64,
    p: f64,
    omega: &[f64],
    weight: f64,
    x2: &[f64],
    p2: &[f64],
) -> f64 {
    assert_eq!(
        omega.len(),
        x2.len(),
        "phonon_energy: one fluctuation per mode"
    );
    assert_eq!(
        omega.len(),
        p2.len(),
        "phonon_energy: one fluctuation per mode"
    );
    omega0 * (x * x + p * p) / 4.0
        + omega
            .iter()
            .zip(x2.iter().zip(p2.iter()))
            .map(|(&w, (&a, &b))| w * (a + b))
            .sum::<f64>()
            * weight
            / 4.0
}

/// The electron-phonon interaction energy per cell: the coherent term
/// `g_0 x n` and the Migdal correlation term.
pub fn interaction_energy(g0: f64, x: f64, n: f64, correlation: f64) -> f64 {
    g0 * x * n + correlation
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::types::{Contour, Sign};

    use kadanoffbaym::types::MATSUBARA;

    use kadanoffbaym::equilibrium::green_single_pole;

    /// The free phonon `X = b + b^dag` of the frequency `w` on the grid
    /// `(nt, ntau)`, scaled by two.
    fn free_phonon(w: f64, beta: f64, h: f64, nt: i64, ntau: i64) -> ContourGreen {
        let contour = Contour::new(nt, ntau, 1, 1, nt as f64 * h, beta);
        let mut d0 = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        green_single_pole(&mut d0, w, beta, h);
        for tstp in MATSUBARA..=nt {
            d0.smul_at(tstp, Complex::new(2.0, 0.0));
        }
        d0
    }

    /// Case U7: the free phonon: the fluctuations `i D0^< (t, t)` and
    /// `i [d_1 d_2 D0^<] (t, t) / Omega^2` are `2 n_B + 1`, the phonon
    /// number `n_B` and the energy `Omega (n_B + 1 / 2)`, on the real
    /// time steps and in the Matsubara slot.
    #[test]
    fn free_phonon_has_the_bose_occupation() {
        let (w, beta, h) = (1.3f64, 5.0, 0.05);
        let nb = 1.0 / ((beta * w).exp() - 1.0);
        let (nt, ntau) = (12i64, 32i64);
        let d0 = free_phonon(w, beta, h, nt, ntau);
        let integ = Integrator::new(4);
        let mut scratch = [d0.clone(), d0.clone()];
        let mut worst = 0.0f64;
        for tstp in 0..=nt {
            let x2 = -d0.get_less(tstp, tstp, 0, 0).im;
            let p2 = momentum_fluctuation(tstp, &d0, h) / (w * w);
            worst = worst
                .max((x2 - (2.0 * nb + 1.0)).abs())
                .max((p2 - (2.0 * nb + 1.0)).abs());
            let n = phonon_number(x2, p2);
            let e = phonon_energy(w, 0.0, 0.0, &[w], 1.0, &[x2], &[p2]);
            worst = worst.max((n - nb).abs()).max((e - w * (nb + 0.5)).abs());
        }
        let x2 = -d0.get_mat(0, 0, 0).re;
        let p2 = momentum_fluctuation_matsubara(&d0, w, &integ, beta, &mut scratch);
        let worst_m = (x2 - (2.0 * nb + 1.0))
            .abs()
            .max((p2 - (2.0 * nb + 1.0)).abs());
        eprintln!("real time {worst:.3e}, Matsubara {worst_m:.3e}");
        assert!(worst < 1e-3, "real time: {worst}");
        assert!(worst_m < 1e-3, "Matsubara: {worst_m}");
    }

    /// Case U10: a non-stationary fluctuation: the free phonon plus the
    /// separable term `- i c f(t) f(t')` with `f (t) = cos (w' t)` in the
    /// lesser component has `< P P > / Omega^2 = (2 n_B + 1) + c w'^2 /
    /// Omega^2 sin^2 (w' t)` and `< X^2 > = (2 n_B + 1) + c cos^2 (w' t)`
    /// on every step.
    #[test]
    fn nonstationary_fluctuation_has_the_closed_form() {
        let (w, w2, beta, h, c) = (1.3f64, 0.8, 5.0, 0.05, 0.3);
        let nb = 1.0 / ((beta * w).exp() - 1.0);
        let (nt, ntau) = (20i64, 32i64);
        let mut d = free_phonon(w, beta, h, nt, ntau);
        let f = |t: i64| (w2 * t as f64 * h).cos();
        for i in 0..=nt {
            for j in i..=nt {
                let v = d.get_less(i, j, 0, 0);
                d.set_less(i, j, 0, 0, v - Complex::new(0.0, c * f(i) * f(j)));
            }
        }
        let mut worst = 0.0f64;
        for tstp in 0..=nt {
            let x2 = -d.get_less(tstp, tstp, 0, 0).im;
            let p2 = momentum_fluctuation(tstp, &d, h) / (w * w);
            let phi = w2 * tstp as f64 * h;
            worst = worst
                .max((x2 - (2.0 * nb + 1.0) - c * phi.cos().powi(2)).abs())
                .max((p2 - (2.0 * nb + 1.0) - c * w2 * w2 / (w * w) * phi.sin().powi(2)).abs());
        }
        eprintln!("non-stationary: {worst:.3e}");
        assert!(worst < 1e-3, "{worst}");
    }

    /// Case U11 (S11): the free phonon: the number of the mode is `n_B`
    /// on every step and in the Matsubara slot.
    #[test]
    fn free_mode_has_the_bose_occupation() {
        let (w, beta, h) = (1.3f64, 5.0, 0.05);
        let nb = 1.0 / ((beta * w).exp() - 1.0);
        let (nt, ntau) = (12i64, 32i64);
        let d0 = free_phonon(w, beta, h, nt, ntau);
        let steps = (0..=nt)
            .map(|tstp| (mode_occupation(tstp, &d0, w, h) - nb).abs())
            .fold(0.0, f64::max);
        let integ = Integrator::new(4);
        let mut scratch = [d0.clone(), d0.clone()];
        let matsubara = (mode_occupation_matsubara(&d0, w, &integ, beta, &mut scratch) - nb).abs();
        eprintln!("free mode: steps {steps:.3e}, Matsubara {matsubara:.3e}");
        assert!(steps < 1e-3, "steps: {steps:.3e}");
        assert!(matsubara < 1e-3, "Matsubara: {matsubara:.3e}");
    }

    /// Case U12 (S11): the number of the cell is the coherent part plus
    /// the weight times the numbers of the modes.
    #[test]
    fn cell_number_is_the_coherent_part_plus_the_modes() {
        let (x, p, weight) = (0.3, -0.2, 0.25);
        let x2 = [0.8, 1.1, 1.3, 0.9];
        let p2 = [1.2, 0.7, 1.0, 1.4];
        let modes: Vec<f64> = x2
            .iter()
            .zip(&p2)
            .map(|(a, b)| phonon_number(*a, *b))
            .collect();
        let cell = phonon_number(
            x * x + weight * x2.iter().sum::<f64>(),
            p * p + weight * p2.iter().sum::<f64>(),
        );
        let found = cell_occupation(x, p, weight, &modes);
        eprintln!("cell number: {cell:.15} against {found:.15}");
        assert!((found - cell).abs() < 1e-15, "{} {cell}", found);
    }
}
