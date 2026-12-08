//
// Project : QuYuan (曲院)
// File    : tests/toa.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the third-order approximation
//

//! The acceptance cases of the third-order approximation (TOA; the theory
//! is `docs/theory/toa.md`, the contract `docs/acceptance/v2-contracts.md`,
//! section 11.2, the acceptance `docs/acceptance/v2-toa.md`). S16, the
//! lattice (L): the k-space TOA against the real-space cluster TOA after
//! the Fourier transform, on the rings and on a lattice with a two-site
//! basis (the cell of two site-orbitals that tells the swapped orbital
//! indices of the reversed lines from the elementwise ones), and the third
//! order at a fixed input against the momentum-space ladders. N4, the
//! lattice again (L4, L5): the conservation after a quench and the golden
//! standard of the active test profile,
//! `tests/golden/v3-lattice-toa-ring-quench.txt` (and `-release.txt`),
//! written by `write_golden_toa_ring_quench` (ignored). S17, the
//! cluster through the public API (Z, E, F, C, G): the free solution at
//! `U = 0`, the third order against the exact diagonalization, the errors
//! of the one-body observables in the weak-coupling range, the difference
//! from FLEX, the conservation after a quench and the golden standard of
//! the active test profile.
//!
//! *Remarks* : *Reports*
//!
//! The approximation-error tables are written to
//! `docs/acceptance/approximation-error/v2/toa/` by
//! `approximation_error_tables` and `weak_coupling_errors_against_ed`; the
//! golden standards of the two test profiles are
//! `tests/golden/v2-toa-dimer-quench.txt` (and `-release.txt`), written by
//! `write_golden_toa_dimer_quench` (ignored).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::io::fmt_g17;
use kadanoffbaym::observables::density_matrix;

use feynman::ed::{HubbardModel, RealTimeEvolution, ThermalState};
use feynman::greens::{GreenSet, HamiltonianSet, KPointIdx, SPIN};
use feynman::model::{Cluster, Coupling, Drive, Lattice, Term};
use feynman::sigma::{
    Flex, GW, KPointHartreeFock, KPointSecondBorn, KPointTPH, KPointTPP, KPointToa, SecondBorn,
    SelfEnergy, TMatrixPH, TMatrixPP, Toa,
};

use feynman::observables::{drift, energy};
use feynman::output::write_table;

use util::{EnergySeries, LatticeRun, Run, Solve, Solved, ZeroSelfEnergy};

use util::{
    HSTEP, K, asymmetric_density_error, asymmetric_dimer, cluster_run, dense_difference,
    dimer_double_occupancy_error, dimer_equilibrium_kinetic_error, ed_models, energy_series,
    error_rows, fourier_to_cluster, fourier_to_cluster_general, golden_path, grid, hubbard_atom,
    hubbard_dimer, is_release, max_abs_difference, quench_atom, quench_dimer, ring, ring_cluster,
    site_density, total_double_occupancy,
};

/// The dense block of a cluster run.
fn single(g: &GreenSet) -> &ContourGreen {
    g.get(K, 0)
}

/// The quench `U: 0 -> 2` at `t = 0`.
fn quench_u() -> Coupling {
    Coupling::driven(0.0, 2.0, Drive::step(0.0))
}

/// Every entry of `approx` on the fixed input `g` of the run: the
/// two-time self-energy it writes.
fn fixed(run: &LatticeRun, approx: &mut impl SelfEnergy, g: &GreenSet) -> GreenSet {
    let mut sigma = run.greens();
    let mut h_eff = HamiltonianSet::new(
        &run.contour,
        sigma.layout(),
        sigma.n_points(),
        Complex::ZERO,
    );
    let ctx = run.ctx();
    approx.matsubara(&ctx, g, &mut sigma, &mut h_eff).unwrap();
    approx.start(&ctx, g, &mut sigma, &mut h_eff).unwrap();
    for tstp in ctx.order() + 1..=run.contour.nt {
        approx.step(&ctx, tstp, g, &mut sigma, &mut h_eff).unwrap();
    }
    sigma
}

/// The largest distance of every stored element of the blocks `(k, spin)`
/// of two k-space functions.
fn distance(a: &GreenSet, b: &GreenSet) -> f64 {
    let mut worst = 0.0f64;
    for k in 0..a.n_points() {
        for spin in 0..SPIN {
            worst = worst.max(max_abs_difference(
                a.get(KPointIdx(k), spin),
                b.get(KPointIdx(k), spin),
            ));
        }
    }
    worst
}

/// The linear combination of the stored elements of the dense terms.
fn block_linear(terms: &[(&ContourGreen, f64)]) -> ContourGreen {
    let parts: Vec<Vec<Complex>> = terms
        .iter()
        .map(|(g, _)| {
            g.mat
                .raw()
                .iter()
                .chain(g.ret.raw())
                .chain(g.lmix.raw())
                .chain(g.less.raw())
                .copied()
                .collect()
        })
        .collect();
    let mut out = terms[0].0.clone();
    let raw = out
        .mat
        .raw_mut()
        .iter_mut()
        .chain(out.ret.raw_mut())
        .chain(out.lmix.raw_mut())
        .chain(out.less.raw_mut());
    for (i, z) in raw.enumerate() {
        *z = terms
            .iter()
            .zip(&parts)
            .map(|((_, w), p)| *w * p[i])
            .fold(Complex::ZERO, |acc, x| acc + x);
    }
    out
}

/// The linear combination of the k-space functions, block by block.
fn linear(terms: &[(&GreenSet, f64)]) -> GreenSet {
    let mut out = terms[0].0.clone();
    for k in 0..out.n_points() {
        for spin in 0..SPIN {
            let blocks: Vec<(&ContourGreen, f64)> = terms
                .iter()
                .map(|(g, w)| (g.get(KPointIdx(k), spin), *w))
                .collect();
            let combined = block_linear(&blocks);
            out.get_mut(KPointIdx(k), spin).memcpy_from(&combined);
        }
    }
    out
}

/// Case L1: the rings `N = 2, 3, 4`, the quench `U: 0 -> 2` at `mu = 1`,
/// order 2, a short grid: `G` and `Sigma` of the k-space TOA against the
/// real-space cluster TOA, component by component after the Fourier
/// transform (`docs/theory/toa.md`, section 7).
#[test]
fn l1_rings_match_the_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    for n in [2, 3, 4] {
        let lattice = ring(n, -1.0, quench_u(), 1.0);
        let cluster = ring_cluster(n, -1.0, quench_u(), 1.0);
        let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, &cluster, 0.5);
        let (gk, sk) = run.solve(&mut KPointToa::new(&lattice, nt, hstep));
        let (gc, sc) = crun.solve(&mut Toa::new(&cluster, nt, hstep));
        let dg = dense_difference(&fourier_to_cluster(&run, &gk), single(&gc));
        let ds = dense_difference(&fourier_to_cluster(&run, &sk), single(&sc));
        eprintln!("L1: N = {n}: G {dg:.3e}, Sigma {ds:.3e}");
        assert!(
            dg <= 1e-10 && ds <= 1e-10,
            "N = {n}: G {dg:.3e}, Sigma {ds:.3e}"
        );
    }
}

/// Case L2: two cells of the two-site basis `(0, 1/2)`, the dimerized
/// four-site ring, on the quench `U: 0 -> 2`: `G` and `Sigma` of the
/// k-space TOA against the four-site cluster TOA after the Fourier
/// transform with the basis positions in the phases. The cell of two
/// site-orbitals is the case that tells the swapped orbital indices of
/// the reversed lines from the elementwise ones.
#[test]
fn l2_two_site_basis_matches_the_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let c = Coupling::constant;
    // the site (cell, alpha) is cell * 2 + alpha: the intra-cell bond
    // and the inter-cell bond
    let lattice = Lattice::new(
        vec![2],
        vec![vec![1.0]],
        vec![vec![0.0], vec![0.5]],
        1,
        vec![c(0.0); 2],
        vec![
            Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: c(-1.0),
            },
            Term {
                a: 1,
                b: 0,
                r: vec![1],
                c: c(-0.6),
            },
        ],
        vec![quench_u(); 2],
        vec![],
        c(1.0),
    )
    .unwrap();
    let cluster = Cluster::new(
        4,
        1,
        vec![c(0.0); 4],
        vec![
            (0, 1, c(-1.0)),
            (2, 3, c(-1.0)),
            (1, 2, c(-0.6)),
            (0, 3, c(-0.6)),
        ],
        vec![quench_u(); 4],
        vec![],
        c(1.0),
    )
    .unwrap();
    let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
    let crun = cluster_run(&run, &cluster, 0.5);
    let (gk, sk) = run.solve(&mut KPointToa::new(&lattice, nt, hstep));
    let (gc, sc) = crun.solve(&mut Toa::new(&cluster, nt, hstep));
    let dg = dense_difference(&fourier_to_cluster_general(&run, &gk), single(&gc));
    let ds = dense_difference(&fourier_to_cluster_general(&run, &sk), single(&sc));
    eprintln!("L2: the two-site basis: G {dg:.3e}, Sigma {ds:.3e}");
    assert!(dg <= 1e-10 && ds <= 1e-10, "G {dg:.3e}, Sigma {ds:.3e}");
}

/// Case L3: the third order of the k-space TOA at a fixed input: on the
/// ring of `N = 4` at `mu = 0.7` (the solver order 2, four steps), with
/// the free Green's function as the input, `Sigma^TOA - Sigma^2B` is
/// homogeneous of degree three in the couplings (the same `U^3`
/// coefficient at every coupling) and is the third order of the
/// momentum-space ladders: `Sigma^TOA - Sigma^TPP - Sigma^TPH +
/// Sigma^2B` is of the fourth order.
#[test]
fn l3_fixed_input_third_order() {
    let (nt, ntau, hstep) = (4, 32, 0.05);
    let free = ring(4, -1.0, Coupling::constant(0.0), 0.7);
    let run0 = LatticeRun::with_grid(&free, 2, 0.5, nt, ntau, 5.0, hstep);
    let (g0, _) = run0.solve(&mut KPointHartreeFock::new(&free, nt));
    let zero = run0.greens();
    let all = |u: f64| {
        let lattice = ring(4, -1.0, Coupling::constant(u), 0.7);
        let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, 5.0, hstep);
        (
            fixed(&run, &mut KPointToa::new(&lattice, nt, hstep), &g0),
            fixed(&run, &mut KPointTPP::new(&lattice, nt, hstep), &g0),
            fixed(&run, &mut KPointTPH::new(&lattice, nt, hstep), &g0),
            fixed(&run, &mut KPointSecondBorn::new(&lattice, nt, hstep), &g0),
        )
    };
    let [a1, a2, a4] = [all(0.2), all(0.1), all(0.05)];
    // the third order: |TOA - 2B| / U^3 is a constant
    let ratio = [
        distance(&a1.0, &a1.3) / 0.2f64.powi(3),
        distance(&a2.0, &a2.3) / 0.1f64.powi(3),
        distance(&a4.0, &a4.3) / 0.05f64.powi(3),
    ];
    eprintln!("L3: |TOA - 2B| / U^3 at 0.2, 0.1, 0.05: {ratio:.6?}");
    assert!(
        (ratio[0] - ratio[2]).abs() <= 1e-9 * ratio[2]
            && (ratio[1] - ratio[2]).abs() <= 1e-9 * ratio[2],
        "{ratio:?}"
    );
    // the remainder of the two ladders is of the fourth order
    let norm = |g: &GreenSet| distance(g, &zero);
    let remainder = |a: &(GreenSet, GreenSet, GreenSet, GreenSet)| {
        norm(&linear(&[
            (&a.0, 1.0),
            (&a.1, -1.0),
            (&a.2, -1.0),
            (&a.3, 1.0),
        ]))
    };
    let size = [remainder(&a1), remainder(&a2), remainder(&a4)];
    let exponent = [(size[0] / size[1]).log2(), (size[1] / size[2]).log2()];
    eprintln!(
        "L3: |TOA - TPP - TPH + B| {:.6e}, {:.6e}, {:.6e}; the exponents {:.4}, {:.4}",
        size[0], size[1], size[2], exponent[0], exponent[1]
    );
    assert!(
        (3.5..=4.5).contains(&exponent[0]) && (3.5..=4.5).contains(&exponent[1]),
        "{exponent:?}"
    );
}

/// The golden run of the lattice: the ring of `N = 4` on the quench
/// `U: 0 -> 2` at `mu = 1`, the k-space TOA at the solver order 4 on the
/// grid of the active test profile.
fn lattice_golden_run() -> (LatticeRun, GreenSet, EnergySeries) {
    let lattice = ring(4, -1.0, quench_u(), 1.0);
    let run = LatticeRun::new(&lattice, 4, 0.5);
    let mut toa = KPointToa::new(&lattice, run.contour.nt, HSTEP);
    let (g, sigma) = run.solve(&mut toa);
    let ser = energy_series(&run, &g, &sigma, &|t, k, spin| {
        toa.sigma_at(t, k, spin).clone()
    });
    (run, g, ser)
}

/// The golden rows of the ring quench: `t`, `N`, `E_kin`, `E_pot`,
/// `E_tot`, `Re G^R_{k = 0}(t, 0)` and `Im G^<_{k = 0}(t, t)`.
fn lattice_golden_rows(run: &LatticeRun, g: &GreenSet, s: &EnergySeries) -> Vec<Vec<f64>> {
    let gb = g.get(KPointIdx(0), 0);
    (0..=run.contour.nt)
        .map(|tstp| {
            let gret = gb.ret.block(gb.ret.idx(tstp, 0))[0].re;
            let gless = gb.less.block(gb.less.idx(tstp, tstp))[0].im;
            let k = tstp as usize;
            vec![
                tstp as f64 * HSTEP,
                s.n[k],
                s.ekin[k],
                s.epot[k],
                s.etot[k],
                gret,
                gless,
            ]
        })
        .collect()
}

/// Case L4: conservation after the quench of `U: 1 -> 2` on the ring of
/// `N = 4` at `mu = 1`, on a grid of `10` steps (the quick profile order
/// 2, the release profile order 4): the drifts of `N` and of the energy
/// stay within the absolute thresholds of R6 and R11 of `tests/lattice.rs`.
#[test]
fn l4_conservation_after_the_quench() {
    let u = Coupling::driven(1.0, 2.0, Drive::step(0.0));
    let lattice = ring(4, -1.0, u, 1.0);
    let order = if is_release() { 4 } else { 2 };
    let run = LatticeRun::with_grid(&lattice, order, 0.5, 10, 24, 5.0, HSTEP);
    let mut toa = KPointToa::new(&lattice, run.contour.nt, HSTEP);
    let (g, sigma) = run.solve(&mut toa);
    let ser = energy_series(&run, &g, &sigma, &|t, k, spin| {
        toa.sigma_at(t, k, spin).clone()
    });
    let norm = ser.n[0];
    let (dn, de) = (drift(&ser.n, 0, norm), drift(&ser.etot, 0, norm));
    eprintln!("L4: TOA |dN|/N {dn:.3e} |dE|/N {de:.3e}");
    let (tol_n, tol_e) = if is_release() {
        (1e-4, 3e-4)
    } else {
        (2e-3, 3e-3)
    };
    assert!(dn <= tol_n, "TOA: |dN|/N {dn:.3e}");
    assert!(de <= tol_e, "TOA: |dE|/N {de:.3e}");
}

/// Case L5: the golden standard of the active test profile, the four-site
/// ring quench with the k-space TOA, is reproduced.
#[test]
fn l5_golden_toa_ring_quench() {
    let (run, g, ser) = lattice_golden_run();
    let rows = lattice_golden_rows(&run, &g, &ser);
    let text = fs::read_to_string(golden_path("v3-lattice-toa-ring-quench"))
        .expect("the golden standard is missing: run write_golden_toa_ring_quench");
    let expected: Vec<Vec<f64>> = text
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), expected.len());
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!("L5: golden standard reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the active test profile for the lattice
/// (ignored; the file is updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_toa_ring_quench() {
    let (run, g, ser) = lattice_golden_run();
    let path = golden_path("v3-lattice-toa-ring-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_k0", "gless_k0"],
        &lattice_golden_rows(&run, &g, &ser),
    )
    .unwrap();
}

/// The directory of the approximation-error tables.
const ERROR_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/v2/toa"
);

/// The Matsubara intervals of the fixed grid of the third-order case of
/// the atom; the inverse temperature is that of the profile.
const NTAU: i64 = 48;

/// The weights of the four-point formula for the third-order coefficient
/// of a function of `U` tabulated at `u0, u0 / 2, u0 / 4, u0 / 8`: they
/// remove the first, second and fourth orders and keep the constant term.
const WEIGHTS: [f64; 4] = [-8.0 / 3.0, 176.0 / 3.0, -832.0 / 3.0, 1024.0 / 3.0];

/// An approximation of the tables.
#[derive(Clone, Copy)]
enum Approx {
    /// The second Born approximation.
    Born,

    /// GW.
    Gw,

    /// The T-matrix of the particle-particle channel.
    Tpp,

    /// The T-matrix of the particle-hole channel.
    Tph,

    /// FLEX.
    Flex,

    /// The third-order approximation.
    Toa,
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
        }
    }
}

/// Solves `cluster` with the approximation that `new` builds on `run`:
/// `G`, the two-time self-energy, the observables and the instantaneous
/// block `hartree` of the approximation.
fn run_with_hartree<A: SelfEnergy + 'static>(
    run: &Run,
    cluster: &Cluster,
    new: impl FnOnce(&Cluster, i64, f64) -> A,
    hartree: fn(&A, i64) -> &DenseMat,
) -> (GreenSet, GreenSet, Solved, Box<dyn Fn(i64) -> DenseMat>) {
    let mut approx = new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut approx);
    let s = Solved::new(run, &g, &sigma, &|tstp| hartree(&approx, tstp).clone());
    (
        g,
        sigma,
        s,
        Box::new(move |tstp| hartree(&approx, tstp).clone()),
    )
}

/// Solves `cluster` with `approx` on `run`: `G`, the two-time self-energy,
/// the observables and the instantaneous block of the approximation.
fn solve_with_hartree(
    run: &Run,
    cluster: &Cluster,
    approx: Approx,
) -> (GreenSet, GreenSet, Solved, Box<dyn Fn(i64) -> DenseMat>) {
    match approx {
        Approx::Born => {
            run_with_hartree(run, cluster, SecondBorn::new, |a, t| a.sigma_hartree_at(t))
        }
        Approx::Gw => run_with_hartree(run, cluster, GW::new, |a, t| a.sigma_hartree_at(t)),
        Approx::Tpp => run_with_hartree(run, cluster, TMatrixPP::new, |a, t| a.sigma_hartree_at(t)),
        Approx::Tph => run_with_hartree(run, cluster, TMatrixPH::new, |a, t| a.sigma_hartree_at(t)),
        Approx::Flex => run_with_hartree(run, cluster, Flex::new, |a, t| a.sigma_hartree_at(t)),
        Approx::Toa => run_with_hartree(run, cluster, Toa::new, |a, t| a.sigma_hartree_at(t)),
    }
}

/// Solves `cluster` with `approx` on `run`: `G`, the two-time self-energy
/// and the observables.
fn solve(run: &Run, cluster: &Cluster, approx: Approx) -> (GreenSet, GreenSet, Solved) {
    let (g, sigma, s, _) = solve_with_hartree(run, cluster, approx);
    (g, sigma, s)
}

/// Case Z: at `U = 0` TOA returns the free solution (exactly) and agrees
/// with the exact diagonalization: the Matsubara component and the density
/// matrix on the Matsubara axis, and the real-time densities equal to the
/// equilibrium ones up to the truncation error of the propagation.
#[test]
fn zero_interaction_returns_the_free_solution() {
    let cluster = hubbard_dimer(Coupling::constant(0.0), Coupling::constant(0.7));
    let (ed, _) = ed_models(&cluster);
    let (mut worst_g, mut worst_rho, mut worst_n) = (0.0f64, 0.0f64, 0.0f64);
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 1.0);
        let (g, _, _) = solve(&run, &cluster, Approx::Toa);
        let g_free = run.solve(&mut ZeroSelfEnergy).0;
        let diff = max_abs_difference(g.get(K, 0), g_free.get(K, 0));
        assert!(
            diff <= 1e-15,
            "order {order}: TOA at U = 0 vs free: {diff:.3e}"
        );
        let state = ThermalState::new(&ed, run.contour.beta);
        let (ntau, beta) = (run.contour.ntau, run.contour.beta);
        let gb = g.get(K, 0);
        for m in 0..=ntau {
            let tau = m as f64 * beta / ntau as f64;
            for a in 0..4usize {
                for b in 0..4usize {
                    let x = gb.mat.block(m as usize)[a * 4 + b].re;
                    worst_g = worst_g.max((x - state.green(&ed, a, b, tau)).abs());
                }
            }
        }
        let rho_ed = state.density_matrix(&ed);
        let rho = density_matrix(gb, MATSUBARA);
        for a in 0..4usize {
            for b in 0..4usize {
                worst_rho = worst_rho.max((rho.get(a, b).re - rho_ed[a * 4 + b]).abs());
            }
        }
        // the static problem: the real-time densities stay at equilibrium
        // up to the truncation error of the propagation
        let mut drift_n = 0.0f64;
        for tstp in 0..=run.contour.nt {
            for i in 0..2 {
                for sigma in 0..2 {
                    let x = site_density(&g, tstp, i, sigma);
                    let y = rho_ed[4 * (2 * i + sigma) + 2 * i + sigma];
                    drift_n = drift_n.max((x - y).abs());
                }
            }
        }
        eprintln!("Z: order {order}, n(t) vs ED {drift_n:.3e}");
        let tol = if order == 2 { 1e-3 } else { 1e-5 };
        assert!(drift_n <= tol, "order {order}: n(t) vs ED {drift_n:.3e}");
        worst_n = worst_n.max(drift_n);
    }
    eprintln!("Z: G^M vs ED {worst_g:.3e}, rho^M vs ED {worst_rho:.3e}, n(t) vs ED {worst_n:.3e}");
    assert!(worst_g <= 1e-9, "G^M vs ED: {worst_g:.3e}");
    assert!(worst_rho <= 1e-9, "rho^M vs ED: {worst_rho:.3e}");
}

/// The Hubbard atom away from half filling: the on-site energy `eps`, the
/// constant coupling `u`, `mu = 0`.
fn shifted_atom(eps: f64, u: f64) -> Cluster {
    Cluster::new(
        1,
        1,
        vec![Coupling::constant(eps)],
        vec![],
        vec![Coupling::constant(u)],
        vec![],
        Coupling::constant(0.0),
    )
    .unwrap()
}

/// `G^M_00 (tau_m)` at every Matsubara point of the exact thermal state
/// of the atom with the on-site energy `eps` at the coupling `u`.
fn exact_matsubara(eps: f64, u: f64) -> Vec<f64> {
    let model = HubbardModel::new(1, vec![eps], vec![], vec![u], 0.0);
    let state = ThermalState::new(&model, 5.0);
    (0..=NTAU)
        .map(|m| state.green(&model, 0, 0, m as f64 * 5.0 / NTAU as f64))
        .collect()
}

/// `G^M_00 (tau_m)` at every Matsubara point of the self-consistent
/// `approx` on the atom with the on-site energy `eps` at the coupling `u`.
fn approx_matsubara(eps: f64, u: f64, approx: Approx) -> Vec<f64> {
    let cluster = shifted_atom(eps, u);
    let run = Run::with_grid(&cluster, 4, 0.5, 4, NTAU, 5.0, HSTEP);
    let g = solve(&run, &cluster, approx).0;
    let gb = g.get(K, 0);
    (0..=NTAU).map(|m| gb.mat.block(m as usize)[0].re).collect()
}

/// The third-order coefficient, at every Matsubara point, of a function
/// of `U` tabulated at `u0, u0 / 2, u0 / 4, u0 / 8`.
fn third_order(values: [Vec<f64>; 4]) -> Vec<f64> {
    let n = values[0].len();
    (0..n)
        .map(|i| {
            values
                .iter()
                .zip(WEIGHTS)
                .map(|(x, w)| w * x[i])
                .sum::<f64>()
        })
        .collect()
}

/// The largest absolute value over the Matsubara points.
fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0.0f64, f64::max)
}

/// Case E1: the third order of TOA is the exact one. On the Hubbard atom
/// away from half filling (`eps = - 0.3` and `+ 0.3`), `G^M` of the exact
/// thermal state and of the self-consistent second Born, FLEX and TOA at
/// `u0`, `u0 / 2`, `u0 / 4` and `u0 / 8` (`u0 = 0.2` and `0.1`) goes
/// through the four-point formula for the third-order coefficient. The
/// formula keeps the constant term, so the coefficient is taken of the
/// differences to the second Born: every approximation is exact through
/// the second order, hence `TOA - 2B` is the two third-order chains and
/// `ED - 2B` the exact pair. The two agree up to the fifth order left by
/// the formula: the residual is a fraction of the pair (below `0.3` at
/// `u0 = 0.2` and `0.15` at `u0 = 0.1`) and shrinks by more than twenty
/// when `u0` is halved, as in `tests/flex_sign.rs`, where the signs of
/// the chains were settled.
#[test]
fn third_order_against_ed() {
    // [eps][u0]
    let mut residual = [[0.0f64; 2]; 2];
    for (e, eps) in [-0.3, 0.3].into_iter().enumerate() {
        for (b, u0) in [0.2, 0.1].into_iter().enumerate() {
            let couplings = [u0, u0 / 2.0, u0 / 4.0, u0 / 8.0];
            let exact = third_order(couplings.map(|u| exact_matsubara(eps, u)));
            let born = third_order(couplings.map(|u| approx_matsubara(eps, u, Approx::Born)));
            let toa = third_order(couplings.map(|u| approx_matsubara(eps, u, Approx::Toa)));
            let flex = third_order(couplings.map(|u| approx_matsubara(eps, u, Approx::Flex)));
            let gap = |a: &[f64], b: &[f64]| {
                a.iter()
                    .zip(b)
                    .map(|(x, y)| (x - y).abs())
                    .fold(0.0, f64::max)
            };
            let difference = |a: &[f64], b: &[f64]| -> Vec<f64> {
                a.iter().zip(b).map(|(x, y)| x - y).collect()
            };
            let pair = difference(&exact, &born);
            let size = norm(&pair);
            let r = gap(&pair, &difference(&toa, &born));
            residual[e][b] = r;
            eprintln!(
                "E1: eps {eps}, u0 {u0}: |ED - 2B| {size:.6e}, |ED - TOA| {r:.6e}, |ED - FLEX| {:.6e}",
                gap(&pair, &difference(&flex, &born))
            );
            let limit = if b == 0 { 0.3 } else { 0.15 };
            assert!(
                r <= limit * size,
                "eps {eps}, u0 {u0}: |ED - TOA| {r:.3e}, the pair {size:.3e}"
            );
        }
        assert!(
            residual[e][1] <= residual[e][0] / 20.0,
            "eps {eps}: the residual does not shrink with the base halved: {}",
            residual[e][1] / residual[e][0]
        );
    }
}

/// The error of an observable at a coupling, for a solver.
type Measure = fn(f64, &Solve) -> f64;

/// Case E2: the errors of the one-body observables against the exact
/// reference in the weak-coupling range, at the couplings `u = 1/2, 1/4,
/// 1/8`, for the second Born, GW, TPP, TPH, FLEX and TOA, with the local
/// exponents `log2 (e (u) / e (u / 2))`: an approximation exact through
/// the third order of the self-energy is exact through `u^4` in a one-body
/// observable.
///
/// *Remarks* : *The observables*
///
/// - The site densities of the asymmetric dimer after the interaction
///   quench (asserted): the error of the second Born, GW, TPP and TPH
///   starts at `u^3`, the one of FLEX and TOA at `u^4`.
/// - The equilibrium kinetic energy of the half-filled dimer (`mu = U / 2`,
///   recorded): under the particle-hole transformation at half filling the
///   third-order term of TOA, of the second Born and of FLEX vanishes and
///   the three errors start at `u^4`; GW, TPP and TPH alone are not
///   covariant and keep their `u^3` error.
///
/// The total double occupancy of the half-filled dimer after the quench, a
/// two-body observable, is recorded for the second Born, FLEX and TOA. The
/// table is written to the report directory.
#[test]
fn weak_coupling_errors_against_ed() {
    fs::create_dir_all(ERROR_DIR).unwrap();
    let couplings = [0.5, 0.25, 0.125];
    let approximations = [
        Approx::Born,
        Approx::Gw,
        Approx::Tpp,
        Approx::Tph,
        Approx::Flex,
        Approx::Toa,
    ];
    let observables: [(&str, Measure); 2] = [
        ("asymmetric-dimer-density", asymmetric_density_error),
        ("dimer-equilibrium-kinetic", dimer_equilibrium_kinetic_error),
    ];
    let mut text = String::from("# case U approximation error\n");
    // [observable][approximation][coupling]
    let mut error = [[[0.0f64; 3]; 6]; 2];
    for (o, (name, measure)) in observables.iter().enumerate() {
        for (a, approx) in approximations.into_iter().enumerate() {
            for (k, u) in couplings.into_iter().enumerate() {
                error[o][a][k] = measure(u, &move |cluster, run| solve(run, cluster, approx));
                text.push_str(&format!(
                    "{name} {} {} {}\n",
                    fmt_g17(u),
                    approx.name(),
                    fmt_g17(error[o][a][k])
                ));
            }
        }
    }
    // [approximation][coupling]: the second Born, FLEX and TOA
    let doubles = [Approx::Born, Approx::Flex, Approx::Toa];
    let mut double = [[0.0f64; 3]; 3];
    for (a, approx) in doubles.into_iter().enumerate() {
        for (k, u) in couplings.into_iter().enumerate() {
            double[a][k] =
                dimer_double_occupancy_error(u, &move |cluster, run| solve(run, cluster, approx));
            text.push_str(&format!(
                "dimer-quench-double {} {} {}\n",
                fmt_g17(u),
                approx.name(),
                fmt_g17(double[a][k])
            ));
        }
    }
    let exponent = |e: [f64; 3], k: usize| (e[k - 1] / e[k]).log2();
    text.push_str("# case U approximation exponent: log2 (error (U) / error (U / 2))\n");
    for (o, (name, _)) in observables.iter().enumerate() {
        for (a, approx) in approximations.into_iter().enumerate() {
            for (k, &u) in couplings.iter().enumerate() {
                eprintln!(
                    "E2: {name}, U = {u}: {} error {:.6e}",
                    approx.name(),
                    error[o][a][k]
                );
            }
            for (k, &u) in couplings.iter().enumerate().skip(1) {
                let x = exponent(error[o][a], k);
                text.push_str(&format!(
                    "{name}-exponent {} {} {}\n",
                    fmt_g17(u),
                    approx.name(),
                    fmt_g17(x)
                ));
                eprintln!("E2: {name}, U = {u}: {} exponent {x:.4}", approx.name());
            }
        }
    }
    for (a, approx) in doubles.into_iter().enumerate() {
        for (k, &u) in couplings.iter().enumerate() {
            eprintln!(
                "E2: dimer-quench-double, U = {u}: {} error {:.6e}",
                approx.name(),
                double[a][k]
            );
        }
        for (k, &u) in couplings.iter().enumerate().skip(1) {
            text.push_str(&format!(
                "dimer-quench-double-exponent {} {} {}\n",
                fmt_g17(u),
                approx.name(),
                fmt_g17(exponent(double[a], k))
            ));
        }
    }
    fs::write(Path::new(ERROR_DIR).join("weak-coupling.txt"), text).unwrap();

    // the asymmetric dimer: TOA and FLEX are exact through U^3 in the
    // self-energy, the others through U^2
    for (a, approx) in approximations.into_iter().enumerate() {
        for (k, &u) in couplings.iter().enumerate().skip(1) {
            let x = exponent(error[0][a], k);
            let limit = if a >= 4 { 3.5..=5.0 } else { 2.7..=3.6 };
            assert!(
                limit.contains(&x),
                "U = {u}, {}: exponent {x:.4}",
                approx.name()
            );
        }
    }
}

/// The largest absolute difference of the site densities of TOA and FLEX
/// over the sites and the steps, on the asymmetric dimer after the
/// interaction quench `U: 0 -> u` at `t = 0`.
fn toa_flex_density_difference(u: f64) -> f64 {
    let cluster = asymmetric_dimer(Coupling::driven(0.0, u, Drive::step(0.0)));
    let run = Run::with_grid(&cluster, 4, 0.5, 20, 24, 5.0, HSTEP);
    let (g_toa, _, _) = solve(&run, &cluster, Approx::Toa);
    let (g_flex, _, _) = solve(&run, &cluster, Approx::Flex);
    let mut worst = 0.0f64;
    for tstp in 0..=run.contour.nt {
        for i in 0..2 {
            let density = |g: &GreenSet| {
                (0..2)
                    .map(|sigma| site_density(g, tstp, i, sigma))
                    .sum::<f64>()
            };
            worst = worst.max((density(&g_toa) - density(&g_flex)).abs());
        }
    }
    worst
}

/// Case F: TOA and FLEX agree through the third order of the self-energy,
/// so the site densities of the asymmetric dimer after the quench differ
/// at the fourth order: the local exponents `log2 (e (u) / e (u / 2))` of
/// the largest density difference lie in `3.5 .. 5.0` at `u = 1/4` and
/// `1/8`.
#[test]
fn difference_from_flex_starts_at_the_fourth_order() {
    let couplings = [0.5, 0.25, 0.125];
    let difference = couplings.map(toa_flex_density_difference);
    let mut text = String::from("# U difference\n");
    for (k, &u) in couplings.iter().enumerate() {
        text.push_str(&format!("{} {}\n", fmt_g17(u), fmt_g17(difference[k])));
        eprintln!("F: U = {u}: |n_TOA - n_FLEX| {:.6e}", difference[k]);
        if k > 0 {
            let x = (difference[k - 1] / difference[k]).log2();
            text.push_str(&format!("{}-exponent {}\n", fmt_g17(u), fmt_g17(x)));
            eprintln!("F: U = {u}: exponent {x:.4}");
            assert!((3.5..=5.0).contains(&x), "U = {u}: exponent {x:.4}");
        }
    }
    fs::create_dir_all(ERROR_DIR).unwrap();
    fs::write(Path::new(ERROR_DIR).join("toa-flex-difference.txt"), text).unwrap();
}

/// Case C: TOA is conservative: after the quench of the dimer and of the
/// atom (a constant Hamiltonian after the step) the particle number and
/// the total energy stay at their initial values up to the truncation
/// error of the solver, and the drifts are those of the self-consistent
/// second Born approximation on the same grid (within one order of
/// magnitude, and below `5e-3`): the drifts shrink by an order of
/// magnitude from the solver order 2 to the order 4, as a truncation error
/// of the propagation does.
#[test]
fn conservation_after_the_quench() {
    // [solver order 2, 4][case][approximation]: (|dN|/N, |dE|/N)
    let mut drift = [[[(-1.0f64, -1.0f64); 2]; 2]; 2];
    for (o, order) in [2, 4].into_iter().enumerate() {
        let dimer = quench_dimer(2.0, 1.0);
        let atom = quench_atom(1.5, 0.5);
        for (c, cluster) in [&dimer, &atom].into_iter().enumerate() {
            let run = Run::new(cluster, order, 0.5);
            for (a, approx) in [Approx::Born, Approx::Toa].into_iter().enumerate() {
                let (_, _, s) = solve(&run, cluster, approx);
                drift[o][c][a] = s.conservation(run.contour.dt(), 0.0);
                eprintln!(
                    "C: order {order}, case {c}, {}: |dN|/N {:.3e} |dE|/N {:.3e}",
                    approx.name(),
                    drift[o][c][a].0,
                    drift[o][c][a].1
                );
            }
        }
    }
    // [case]: the solver order 2 against the order 4; the second Born is
    // `[0]` and TOA `[1]`
    let [order2, order4] = drift;
    for (c, (d2, d4)) in order2.iter().zip(order4).enumerate() {
        let born = (d2[0].0.max(d4[0].0), d2[0].1.max(d4[0].1));
        let toa = (d2[1].0.max(d4[1].0), d2[1].1.max(d4[1].1));
        eprintln!(
            "C: case {c}: worst |dN|/N, |dE|/N: second Born {:.3e} {:.3e}, TOA {:.3e} {:.3e}",
            born.0, born.1, toa.0, toa.1
        );
        // conservative at the truncation error of the solver
        assert!(
            toa.0 <= 5e-3 && toa.1 <= 5e-3,
            "case {c}: TOA |dN|/N {:.3e} |dE|/N {:.3e}",
            toa.0,
            toa.1
        );
        // not worse than the self-consistent second Born
        assert!(
            toa.0 <= 10.0 * born.0 && toa.1 <= 10.0 * born.1,
            "case {c}: TOA {:.3e} {:.3e}, second Born {:.3e} {:.3e}",
            toa.0,
            toa.1,
            born.0,
            born.1
        );
        // the truncation error of the propagation: the order 4 against the order 2
        assert!(
            d4[1].0 <= d2[1].0 / 10.0 && d4[1].1 <= d2[1].1 / 10.0,
            "case {c}: TOA order 2 {:.3e} {:.3e}, order 4 {:.3e} {:.3e}",
            d2[1].0,
            d2[1].1,
            d4[1].0,
            d4[1].1
        );
    }
}

/// Case E: the approximation-error tables of TOA for the
/// two-site Hubbard quench and the Hubbard atom quench against the exact
/// real-time evolution, and the equilibrium dimer at half filling against
/// the exact thermal state as a function of `U`. The grid is fixed (the
/// quick profile, the solver order 4) so that the tables do not depend on
/// the active profile. The largest errors are asserted at 1.5 times the
/// documented values (`docs/acceptance/v2-toa.md`, section 6, and
/// `docs/acceptance/v2-flex.md`, section 4).
#[test]
fn approximation_error_tables() {
    fs::create_dir_all(ERROR_DIR).unwrap();
    let beta = 5.0;
    let cases = [
        ("dimer-quench", quench_dimer(2.0, 1.0)),
        ("atom-quench", quench_atom(1.5, 0.5)),
    ];
    let mut worst = 0.0f64;
    for (name, cluster) in &cases {
        let run = Run::with_grid(cluster, 4, 0.5, 20, 24, beta, HSTEP);
        let (g, _, s) = solve(&run, cluster, Approx::Toa);
        let (model0, model1) = ed_models(cluster);
        let evolution = RealTimeEvolution::new(&model0, &model1, beta);
        let mut text = String::from("# case t observable approximation reference difference\n");
        error_rows(name, cluster, &run, &g, &s, &evolution, &model1, &mut text);
        fs::write(Path::new(ERROR_DIR).join(format!("{name}.txt")), text).unwrap();
        for tstp in 0..=run.contour.nt {
            let t = tstp as f64 * run.contour.dt();
            for i in 0..cluster.n_sites() {
                let approx: f64 = (0..2).map(|sigma| site_density(&g, tstp, i, sigma)).sum();
                let reference: f64 = (0..2)
                    .map(|sigma| evolution.density(&model1, i, sigma, t))
                    .sum();
                worst = worst.max((approx - reference).abs());
            }
        }
    }
    // the equilibrium dimer at half filling as a function of U
    let mut text = String::from("# U n_approx n_exact d_approx d_exact\n");
    let (mut worst_eq_n, mut worst_eq_d) = (0.0f64, 0.0f64);
    for u in [0.5, 1.0, 2.0, 3.0] {
        let cluster = hubbard_dimer(Coupling::constant(u), Coupling::constant(1.0));
        let run = Run::with_grid(&cluster, 4, 0.5, 4, 24, beta, HSTEP);
        let (g, sigma, _, hartree) = solve_with_hartree(&run, &cluster, Approx::Toa);
        let (model, _) = ed_models(&cluster);
        let state = ThermalState::new(&model, beta);
        let rho = density_matrix(g.get(K, 0), MATSUBARA);
        let n_approx: f64 = (0..2)
            .map(|i| {
                (0..2)
                    .map(|s| rho.get(2 * i + s, 2 * i + s).re)
                    .sum::<f64>()
            })
            .sum();
        let n_exact: f64 = (0..2)
            .map(|i| (0..2).map(|s| state.density(&model, i, s)).sum::<f64>())
            .sum();
        let (_, epot, _) = energy(
            MATSUBARA,
            g.get(K, 0),
            sigma.get(K, 0),
            &hartree(MATSUBARA),
            run.h_phys.block(MATSUBARA),
            &rho,
            &run.integ,
            beta,
            run.contour.dt(),
        );
        let d_approx = epot / u;
        let d_exact: f64 = (0..2).map(|i| state.double_occupancy(&model, i)).sum();
        worst_eq_n = worst_eq_n.max((n_approx - n_exact).abs());
        worst_eq_d = worst_eq_d.max((d_approx - d_exact).abs());
        text.push_str(&format!(
            "{u} {} {} {} {}\n",
            fmt_g17(n_approx),
            fmt_g17(n_exact),
            fmt_g17(d_approx),
            fmt_g17(d_exact)
        ));
    }
    fs::write(
        Path::new(ERROR_DIR).join("dimer-equilibrium-vs-U.txt"),
        text,
    )
    .unwrap();
    eprintln!("E: worst |n_approx - n_exact| over the quenches {worst:.3e}");
    let d_quench =
        dimer_double_occupancy_error(2.0, &|cluster, run| solve(run, cluster, Approx::Toa));
    eprintln!("E: worst |d_approx - d_exact| of the dimer quench {d_quench:.4e}");
    eprintln!("E: equilibrium dimer: worst |n_approx - n_exact| {worst_eq_n:.4e}");
    eprintln!("E: equilibrium dimer: worst |d_approx - d_exact| {worst_eq_d:.4e}");
    // the documented values: the site densities of the quenches (`1.2e-6`),
    // the double occupancy of the dimer quench (`1.35e-2`), the density
    // (`0.0059`) and the double occupancy (`0.0782`) of the equilibrium table;
    // the grid is fixed, so the thresholds hold in both profiles
    assert!(
        worst <= 1.5 * 1.2e-6,
        "site density of the quenches: {worst:.3e}"
    );
    assert!(
        d_quench <= 1.5 * 1.35e-2,
        "double occupancy of the dimer quench: {d_quench:.4e}"
    );
    assert!(
        worst_eq_n <= 1.5 * 0.0059,
        "density of the equilibrium dimer: {worst_eq_n:.4e}"
    );
    assert!(
        worst_eq_d <= 1.5 * 0.0782,
        "double occupancy of the equilibrium dimer: {worst_eq_d:.4e}"
    );
}

/// The golden rows of the two-site chain quench at the solver order 4 on
/// the grid of the active test profile: `t`, `N`, `E_kin`, `E_pot`, `E_tot`,
/// `Re G^R_00(t, 0)` and `Im G^<_00(t, t)`.
fn golden_rows() -> Vec<Vec<f64>> {
    let cluster = quench_dimer(2.0, 1.0);
    let run = Run::new(&cluster, 4, 0.5);
    let (g, _, s) = solve(&run, &cluster, Approx::Toa);
    let gb = g.get(K, 0);
    (0..=run.contour.nt)
        .map(|tstp| {
            let gret = gb.ret.block(gb.ret.idx(tstp, 0))[0].re;
            let gless = gb.less.block(gb.less.idx(tstp, tstp))[0].im;
            let k = tstp as usize;
            vec![
                tstp as f64 * HSTEP,
                s.n[k],
                s.ekin[k],
                s.epot[k],
                s.etot[k],
                gret,
                gless,
            ]
        })
        .collect()
}

/// Case G: the golden standard of the active test profile, the two-site
/// chain quench with TOA, is reproduced.
#[test]
fn golden_toa_dimer_quench() {
    let text = fs::read_to_string(golden_path("v2-toa-dimer-quench"))
        .expect("the golden standard is missing: run write_golden_toa_dimer_quench");
    let expected: Vec<Vec<f64>> = text
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect();
    let rows = golden_rows();
    assert_eq!(rows.len(), expected.len());
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!("G: golden standard reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the active test profile (ignored; the file is
/// updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_toa_dimer_quench() {
    let path = golden_path("v2-toa-dimer-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_00", "gless_00"],
        &golden_rows(),
    )
    .unwrap();
}

/// Case L6: one start entry of the k-space TOA is complete. The rung of
/// a start step `n <= k` reads the bubbles of the steps up to `k`, so
/// the self-energy after the first entry on the fixed `g` equals the one
/// after a second entry (a single pass would leave the first entry with
/// the bubbles of the later steps missing). Order 4 on the ring of
/// `N = 4`, the free Green's function as the input.
#[test]
fn l6_one_start_entry_is_complete() {
    let (nt, ntau, hstep) = (4, 32, 0.05);
    let free = ring(4, -1.0, Coupling::constant(0.0), 0.7);
    let lattice = ring(4, -1.0, Coupling::constant(0.2), 0.7);
    let run0 = LatticeRun::with_grid(&free, 4, 0.5, nt, ntau, 5.0, hstep);
    let (g0, _) = run0.solve(&mut KPointHartreeFock::new(&free, nt));
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, nt, ntau, 5.0, hstep);
    let started = |entries: usize| {
        let mut sigma = run.greens();
        let mut h_eff = HamiltonianSet::new(
            &run.contour,
            sigma.layout(),
            sigma.n_points(),
            Complex::ZERO,
        );
        let ctx = run.ctx();
        let mut toa = KPointToa::new(&lattice, nt, hstep);
        toa.matsubara(&ctx, &g0, &mut sigma, &mut h_eff).unwrap();
        for _ in 0..entries {
            toa.start(&ctx, &g0, &mut sigma, &mut h_eff).unwrap();
        }
        sigma
    };
    let d = distance(&started(1), &started(2));
    eprintln!("L6: |start once - start twice| {d:.3e}");
    assert_eq!(
        d, 0.0,
        "one start entry of the k-space TOA is incomplete: {d:.3e}"
    );
}
