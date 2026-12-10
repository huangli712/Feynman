//
// Project : QuYuan (曲院)
// File    : tests/properties.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the property tests of the correlated equilibrium state
//

//! The property tests of priority 2 (V16 and the self-energy FDT of
//! V17 of the v5 plan; `docs/theory/spectrum.md`, section 6;
//! `docs/acceptance/v5-index.md`, sections 2 and 3): an undriven self-consistent
//! equilibrium state on a fixed grid (the Matsubara solution propagated in
//! time: `nt = 60`, `ntau = 64`, `hstep = 0.05`) under the cluster second
//! Born, GW, the two ladders, FLEX and TOA on the Hubbard dimer and under
//! the second Born of the Kanamori vertex on the two-orbital atom.
//!
//! *Remarks* : *The properties*
//!
//! - P16-1, the fluctuation-dissipation theorem at `beta = 1` (the probe
//!   step 30, the window 10): the pointwise residual of the lesser
//!   component against the reference built from the theorem and the
//!   retarded history of the same solution, together with the convergence
//!   of the reference (its change on halving the history at most a fifth
//!   of the threshold).
//! - P17-1, the fluctuation-dissipation theorem of the two-time
//!   self-energy at `beta = 1`: the construction of P16-1 on the
//!   self-energy of the same solution (its retarded history and its
//!   lesser component), asserted in the cases of P16-1. The free systems
//!   have no two-time self-energy.
//! - P16-2, the time-translation invariance at `beta = 5`: the spectral
//!   functions at the probe steps 20 and 40 agree element by element.
//! - P16-3, the sum rule at `beta = 5`: the moment of a diagonal element
//!   equals one on the full grid and within the cutoff 8.
//!
//! Each property is asserted on the free systems too, with the analytic
//! poles as the reference of P16-1. The thresholds are measured and frozen
//! (`docs/acceptance/v5-index.md`, section 2); the grid does not depend on
//! the test profile.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use kadanoffbaym::complex::Complex;

use feynman::ed::eigh_symmetric;

use feynman::greens::GreenSet;

use feynman::model::{Cluster, Coupling};

use feynman::observables::{
    WindowShape, fdt_lesser, fdt_reader, fdt_residual, history_spectrum, spectral_diagonal_shaped,
};

use feynman::sigma::{Flex, GW, KanamoriSecondBorn, SecondBorn, TMatrixPH, TMatrixPP, Toa};

use util::{HSTEP, K, Run, hubbard_dimer, kanamori_atom};

/// The real-time steps of the fixed grid (`tmax = 3`).
const NT: i64 = 60;

/// The Matsubara intervals of the fixed grid.
const NTAU: i64 = 64;

/// The half-length of the output window, in steps.
const WINDOW: usize = 10;

/// The probe step of the FDT.
const T_FDT: i64 = 30;

/// The two probe steps of the invariance.
const T_ONE: i64 = 20;

/// The second probe step of the invariance.
const T_TWO: i64 = 40;

/// The padded length of the output transforms.
const NFFT: usize = 256;

/// The padded length of the history spectrum.
const NFFT_HISTORY: usize = 1024;

/// The cutoff of the sum rule, in units of the frequency.
const CUTOFF: f64 = 8.0;

/// The on-site `U` of the correlated dimer (`mu = U / 2`).
const U: f64 = 2.0;

/// The `U` of the Kanamori atom.
const KANAMORI_U: f64 = 2.0;

/// The `U'` of the Kanamori atom.
const KANAMORI_UP: f64 = 1.2;

/// The `J` of the Kanamori atom.
const KANAMORI_J: f64 = 0.5;

/// The chemical potential of the Kanamori atom.
const KANAMORI_MU: f64 = 1.5;

/// The frozen threshold of the FDT residual (P16-1), in the units of
/// `f A`: at least five times the change of the reference on halving the
/// history in every case (the largest change is `3.1e-4`, on the atom).
const FDT_TOLERANCE: f64 = 2.0e-3;

/// The frozen threshold of the FDT residual of the self-energy (P17-1),
/// in the units of `f A`: at least five times the change of the
/// reference on halving the history in every case (the largest change
/// is `3.5e-5`, FLEX; the largest residual `2.7e-6`, the particle-hole
/// ladder).
const SIGMA_FDT_TOLERANCE: f64 = 2.0e-4;

/// The frozen threshold of the FDT residual of the free systems, against
/// the analytic poles: the accuracy of the propagation of the free
/// solution (measured `7.4e-9` on the dimer and `1.4e-7` on the atom at
/// `beta = 1`).
const FDT_FREE_TOLERANCE: f64 = 1.0e-6;

/// The frozen threshold of the time-translation invariance (P16-2; the
/// largest measured value is `5.0e-7`, FLEX).
const INVARIANT_TOLERANCE: f64 = 1.0e-5;

/// The frozen threshold of the sum rule within the cutoff (P16-3): the
/// weight of the window beyond the cutoff, `3.2e-3` at most (the free
/// dimer).
const SUM_TOLERANCE: f64 = 1.0e-2;

/// The frozen threshold of the invariance of the free systems.
const FREE_TOLERANCE: f64 = 1.0e-8;

/// The frozen threshold of the sum rule within the cutoff of the free
/// systems (measured `3.2e-3` on the dimer: the weight of the Hann window
/// beyond the cutoff).
const FREE_SUM_TOLERANCE: f64 = 5.0e-3;

/// The approximations of the cases.
#[derive(Clone, Copy)]
enum Approx {
    /// The second Born approximation.
    Born,

    /// GW.
    Gw,

    /// The particle-particle ladder.
    Tpp,

    /// The particle-hole ladder.
    Tph,

    /// FLEX.
    Flex,

    /// The third-order approximation.
    Toa,

    /// The second Born approximation of the Kanamori vertex.
    KanamoriBorn,
}

impl Approx {
    /// The name in the tables.
    fn name(self) -> &'static str {
        match self {
            Approx::Born => "2b",
            Approx::Gw => "gw",
            Approx::Tpp => "tpp",
            Approx::Tph => "tph",
            Approx::Flex => "flex",
            Approx::Toa => "toa",
            Approx::KanamoriBorn => "kanamori-2b",
        }
    }

    /// Solves `cluster` on `run`: `G` and the two-time self-energy of
    /// the last evaluation.
    fn solve(self, run: &Run, cluster: &Cluster) -> (GreenSet, GreenSet) {
        let nt = run.contour.nt;
        match self {
            Approx::Born => run.solve(&mut SecondBorn::new(cluster, nt, HSTEP)),
            Approx::Gw => run.solve(&mut GW::new(cluster, nt, HSTEP)),
            Approx::Tpp => run.solve(&mut TMatrixPP::new(cluster, nt, HSTEP)),
            Approx::Tph => run.solve(&mut TMatrixPH::new(cluster, nt, HSTEP)),
            Approx::Flex => run.solve(&mut Flex::new(cluster, nt, HSTEP)),
            Approx::Toa => run.solve(&mut Toa::new(cluster, nt, HSTEP)),
            Approx::KanamoriBorn => run.solve(&mut KanamoriSecondBorn::new(cluster, nt, HSTEP)),
        }
    }
}

/// The Hubbard dimer with the on-site `u` at `mu = u / 2` (free at
/// `u = 0`).
fn dimer(u: f64) -> Cluster {
    hubbard_dimer(Coupling::constant(u), Coupling::constant(u / 2.0))
}

/// The Kanamori atom with the couplings of the cases, free when `free`.
fn atom(free: bool) -> Cluster {
    let c = |x| Coupling::constant(if free { 0.0 } else { x });
    kanamori_atom(c(KANAMORI_U), c(KANAMORI_UP), c(KANAMORI_J), KANAMORI_MU)
}

/// Solves `cluster` with `approx` on the fixed grid at `beta`: the run,
/// `G` and the two-time self-energy of the last evaluation.
fn solved(cluster: &Cluster, approx: Approx, beta: f64) -> (Run, GreenSet, GreenSet) {
    let run = Run::with_block(cluster, 4, 0.5, NT, NTAU, beta, HSTEP);
    let (g, sigma) = approx.solve(&run, cluster);
    (run, g, sigma)
}

/// The spectral scale of the FDT at the probe step: the largest
/// `| Im G~^< | / (2 pi)` over the frequencies and the diagonal elements
/// of the lesser component of `g`.
fn scale(g: &GreenSet) -> f64 {
    let gb = g.get(K, 0);
    fdt_residual(
        gb.size1,
        |x, y, a, b| gb.get_less(x, y, a, b),
        |_, _, _, _| Complex::ZERO,
        T_FDT,
        WINDOW,
        NFFT,
        HSTEP,
    )
    .max
}

/// The FDT of a solved run at `beta` (`docs/theory/spectrum.md`, section
/// 6): the residual of the lesser component against the reference built
/// from the theorem and the retarded history `G^R (t, 0)` of the same
/// solution up to `t_max`, the change of the reference on halving the
/// history, and the spectral scale.
fn fdt(g: &GreenSet, beta: f64) -> (f64, f64, f64) {
    let gb = g.get(K, 0);
    let d = gb.size1;
    let history = |t: i64, a: usize, b: usize| gb.ret.block(gb.ret.idx(t, 0))[a * d + b];
    let full = history_spectrum(d, history, NT as usize, NFFT_HISTORY, HSTEP);
    let half = history_spectrum(d, history, NT as usize / 2, NFFT_HISTORY, HSTEP);
    let reference = fdt_lesser(&full, beta, WINDOW, HSTEP);
    let shorter = fdt_lesser(&half, beta, WINDOW, HSTEP);
    let change = fdt_residual(
        d,
        fdt_reader(&reference, WINDOW),
        fdt_reader(&shorter, WINDOW),
        T_FDT,
        WINDOW,
        NFFT,
        HSTEP,
    )
    .max;
    let residual = fdt_residual(
        d,
        |x, y, a, b| gb.get_less(x, y, a, b),
        fdt_reader(&reference, WINDOW),
        T_FDT,
        WINDOW,
        NFFT,
        HSTEP,
    )
    .max;
    (residual, change, scale(g))
}

/// The reference samples of a free cluster at `beta`: the poles of its
/// one-particle Hamiltonian `h_phys (0)` (a real symmetric matrix), the
/// eigenvalues measured from the chemical potential, on the samples of
/// the window.
fn pole_reference(run: &Run, d: usize, beta: f64) -> Vec<Vec<Complex>> {
    let h = run.h_phys.block(0);
    let mut flat = vec![0.0; d * d];
    for a in 0..d {
        for b in 0..d {
            assert!(
                h[a * d + b].im.abs() <= 1e-14,
                "a real one-particle Hamiltonian"
            );
            flat[a * d + b] = h[a * d + b].re;
        }
    }
    let (eps, vectors) = eigh_symmetric(&flat, d);
    (0..=2 * WINDOW)
        .map(|k| {
            let tau = 2.0 * (k as i64 - WINDOW as i64) as f64 * HSTEP;
            (0..d)
                .map(|a| {
                    // i sum_m | U_am |^2 f (xi_m) e^{ - i xi_m tau }
                    let (mut cos, mut sin) = (0.0f64, 0.0f64);
                    for m in 0..d {
                        let xi = eps[m] - run.mu;
                        let weight = vectors[a * d + m] * vectors[a * d + m];
                        let f = 1.0 / (1.0 + (beta * xi).exp());
                        cos += weight * f * (xi * tau).cos();
                        sin += weight * f * (xi * tau).sin();
                    }
                    Complex::new(sin, cos)
                })
                .collect()
        })
        .collect()
}

/// The FDT of a solved free run at `beta` against the analytic poles: the
/// residual and the spectral scale.
fn fdt_free(run: &Run, g: &GreenSet, beta: f64) -> (f64, f64) {
    let gb = g.get(K, 0);
    let d = gb.size1;
    let poles = pole_reference(run, d, beta);
    let residual = fdt_residual(
        d,
        |x, y, a, b| gb.get_less(x, y, a, b),
        fdt_reader(&poles, WINDOW),
        T_FDT,
        WINDOW,
        NFFT,
        HSTEP,
    )
    .max;
    (residual, scale(g))
}

/// The time-translation invariance and the sum rule of a solved run: the
/// largest elementwise difference of the spectral functions at the probe
/// steps `T_ONE` and `T_TWO`, and the largest deviation of the moments of
/// the diagonal elements from one, on the full grid and within the cutoff.
fn stationary(g: &GreenSet) -> (f64, f64, f64) {
    let gb = g.get(K, 0);
    let one = spectral_diagonal_shaped(WindowShape::Hann, gb, T_ONE, WINDOW, NFFT, HSTEP);
    let two = spectral_diagonal_shaped(WindowShape::Hann, gb, T_TWO, WINDOW, NFFT, HSTEP);
    let d = one.a[0].nrows();
    let difference = one
        .a
        .iter()
        .zip(&two.a)
        .flat_map(|(x, y)| (0..d).map(move |a| (x.get(a, a).re - y.get(a, a).re).abs()))
        .fold(0.0f64, f64::max);
    let (mut full, mut cut) = (0.0f64, 0.0f64);
    for a in 0..d {
        full = full.max((one.moment(a, a, -1.0) - 1.0).abs());
        cut = cut.max((one.moment(a, a, CUTOFF) - 1.0).abs());
    }
    (difference, full, cut)
}

/// P16-1 of one approximation on `cluster` at `beta`: the FDT residual
/// and the convergence of the reference.
fn fdt_case(approx: Approx, cluster: &Cluster, beta: f64) {
    let (_, g, sigma) = solved(cluster, approx, beta);
    let (residual, change, scale) = fdt(&g, beta);
    eprintln!(
        "P16-1: {} at beta {beta}: residual {residual:.6e}, change on halving the history {change:.6e}, scale {scale:.6e}",
        approx.name()
    );
    assert!(
        change <= FDT_TOLERANCE / 5.0,
        "{}: the reference changes by {change:.3e} on halving the history",
        approx.name()
    );
    assert!(
        residual <= FDT_TOLERANCE,
        "{}: FDT residual {residual:.3e}",
        approx.name()
    );
    // P17-1: the construction of P16-1 on the two-time self-energy
    let (residual, change, scale) = fdt(&sigma, beta);
    eprintln!(
        "P17-1: {} at beta {beta}: residual {residual:.6e}, change on halving the history {change:.6e}, scale {scale:.6e}",
        approx.name()
    );
    assert!(
        change <= SIGMA_FDT_TOLERANCE / 5.0,
        "{}: the reference of the self-energy changes by {change:.3e} on halving the history",
        approx.name()
    );
    assert!(
        residual <= SIGMA_FDT_TOLERANCE,
        "{}: FDT residual of the self-energy {residual:.3e}",
        approx.name()
    );
}

/// P16-2 and P16-3 of one approximation on `cluster` at `beta`.
fn stationary_case(approx: Approx, cluster: &Cluster, beta: f64) {
    let (_, g, _) = solved(cluster, approx, beta);
    let (difference, full, cut) = stationary(&g);
    eprintln!(
        "P16-2, P16-3: {} at beta {beta}: invariance {difference:.6e}, sum rule {full:.3e}, within the cutoff {CUTOFF} {cut:.6e}",
        approx.name()
    );
    assert!(
        difference <= INVARIANT_TOLERANCE,
        "{}: the spectra differ by {difference:.3e}",
        approx.name()
    );
    assert!(full <= 1e-12, "{}: sum rule {full:.3e}", approx.name());
    assert!(
        cut <= SUM_TOLERANCE,
        "{}: sum rule within the cutoff {cut:.3e}",
        approx.name()
    );
}

/// The free dimer at `beta`: the three properties against the analytic
/// poles.
fn free_dimer(beta: f64) {
    let cluster = dimer(0.0);
    let (run, g, _) = solved(&cluster, Approx::Born, beta);
    let (residual, scale) = fdt_free(&run, &g, beta);
    let (difference, full, cut) = stationary(&g);
    eprintln!(
        "free dimer at beta {beta}: FDT residual {residual:.6e} (scale {scale:.6e}), invariance {difference:.6e}, sum rule {full:.3e}, within the cutoff {cut:.6e}"
    );
    assert!(residual <= FDT_FREE_TOLERANCE, "{residual:.3e}");
    assert!(difference <= FREE_TOLERANCE, "{difference:.3e}");
    assert!(full <= 1e-12, "{full:.3e}");
    assert!(cut <= FREE_SUM_TOLERANCE, "{cut:.3e}");
}

/// The free Kanamori atom at `beta`: the three properties against the
/// analytic poles.
fn free_atom(beta: f64) {
    let cluster = atom(true);
    let (run, g, _) = solved(&cluster, Approx::KanamoriBorn, beta);
    let (residual, scale) = fdt_free(&run, &g, beta);
    let (difference, full, cut) = stationary(&g);
    eprintln!(
        "free atom at beta {beta}: FDT residual {residual:.6e} (scale {scale:.6e}), invariance {difference:.6e}, sum rule {full:.3e}, within the cutoff {cut:.6e}"
    );
    assert!(residual <= FDT_FREE_TOLERANCE, "{residual:.3e}");
    assert!(difference <= FREE_TOLERANCE, "{difference:.3e}");
    assert!(full <= 1e-12, "{full:.3e}");
    assert!(cut <= FREE_SUM_TOLERANCE, "{cut:.3e}");
}

/// P16-0: the free dimer and the free Kanamori atom pass the three
/// properties at `beta = 1` (P16-1) and `beta = 5` (P16-2, P16-3): the
/// baselines.
#[test]
fn p16_0_free_systems() {
    free_dimer(1.0);
    free_atom(1.0);
    free_dimer(5.0);
    free_atom(5.0);
}

/// P16-1 and P17-1: the FDT of the second Born on the dimer, and of its
/// two-time self-energy.
#[test]
fn p16_1_fdt_second_born() {
    fdt_case(Approx::Born, &dimer(U), 1.0);
}

/// P16-1 and P17-1: the FDT of GW on the dimer, and of its
/// two-time self-energy.
#[test]
fn p16_1_fdt_gw() {
    fdt_case(Approx::Gw, &dimer(U), 1.0);
}

/// P16-1 and P17-1: the FDT of the particle-particle ladder on the dimer, and of its
/// two-time self-energy.
#[test]
fn p16_1_fdt_tpp() {
    fdt_case(Approx::Tpp, &dimer(U), 1.0);
}

/// P16-1 and P17-1: the FDT of the particle-hole ladder on the dimer, and of its
/// two-time self-energy.
#[test]
fn p16_1_fdt_tph() {
    fdt_case(Approx::Tph, &dimer(U), 1.0);
}

/// P16-1 and P17-1: the FDT of FLEX on the dimer, and of its
/// two-time self-energy.
#[test]
fn p16_1_fdt_flex() {
    fdt_case(Approx::Flex, &dimer(U), 1.0);
}

/// P16-1 and P17-1: the FDT of TOA on the dimer, and of its
/// two-time self-energy.
#[test]
fn p16_1_fdt_toa() {
    fdt_case(Approx::Toa, &dimer(U), 1.0);
}

/// P16-1 and P17-1: the FDT of the second Born of the Kanamori vertex on the atom, and of its
/// two-time self-energy.
#[test]
fn p16_1_fdt_kanamori_second_born() {
    fdt_case(Approx::KanamoriBorn, &atom(false), 1.0);
}

/// P16-2 and P16-3: the second Born on the dimer.
#[test]
fn p16_2_3_second_born() {
    stationary_case(Approx::Born, &dimer(U), 5.0);
}

/// P16-2 and P16-3: GW on the dimer.
#[test]
fn p16_2_3_gw() {
    stationary_case(Approx::Gw, &dimer(U), 5.0);
}

/// P16-2 and P16-3: the particle-particle ladder on the dimer.
#[test]
fn p16_2_3_tpp() {
    stationary_case(Approx::Tpp, &dimer(U), 5.0);
}

/// P16-2 and P16-3: the particle-hole ladder on the dimer.
#[test]
fn p16_2_3_tph() {
    stationary_case(Approx::Tph, &dimer(U), 5.0);
}

/// P16-2 and P16-3: FLEX on the dimer.
#[test]
fn p16_2_3_flex() {
    stationary_case(Approx::Flex, &dimer(U), 5.0);
}

/// P16-2 and P16-3: TOA on the dimer.
#[test]
fn p16_2_3_toa() {
    stationary_case(Approx::Toa, &dimer(U), 5.0);
}

/// P16-2 and P16-3: the second Born of the Kanamori vertex on the atom.
#[test]
fn p16_2_3_kanamori_second_born() {
    stationary_case(Approx::KanamoriBorn, &atom(false), 5.0);
}
