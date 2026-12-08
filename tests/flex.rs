//
// Project : QuYuan (曲院)
// File    : tests/flex.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : integration tests of the FLEX approximation
//

//! The acceptance cases of the stage S9 (`docs/acceptance/v2-flex.md`;
//! the theory is `docs/theory/flex.md`): the FLEX approximation of the
//! Hubbard cluster through the public API, against the free solution and
//! the exact diagonalization at `U = 0`, the conservation after a quench
//! against the self-consistent second Born approximation, the spin
//! symmetry, the errors against the exact evolution in the weak-coupling
//! range for the second Born, GW, TPP, TPH and FLEX, and the golden
//! standard of the active test profile.
//!
//! *Remarks* : *Reports*
//!
//! The approximation-error tables are written to
//! `docs/acceptance/approximation-error/v2/flex/` by
//! `approximation_error_tables` and `weak_coupling_errors_against_ed`;
//! the golden standards of the two test profiles are
//! `tests/golden/v2-flex-dimer-quench.txt` and
//! `tests/golden/v2-flex-dimer-quench-release.txt`, written by
//! `write_golden_flex_dimer_quench` (ignored).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::io::fmt_g17;
use kadanoffbaym::observables::density_matrix;

use feynman::ed::{RealTimeEvolution, ThermalState};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling};
use feynman::sigma::{Flex, GW, SecondBorn, TMatrixPH, TMatrixPP};

use feynman::observables::energy;
use feynman::output::write_table;

use util::{Run, Solve, Solved, ZeroSelfEnergy};

use util::{
    HSTEP, K, asymmetric_density_error, dimer_double_occupancy_error,
    dimer_equilibrium_kinetic_error, ed_models, error_rows, golden_path, grid, hubbard_atom,
    hubbard_dimer, max_abs_difference, quench_atom, quench_dimer, site_density,
};

/// The directory of the approximation-error tables.
const ERROR_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/v2/flex"
);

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
        }
    }
}

/// Solves `cluster` with `approx` on `run`: `G`, the two-time self-energy,
/// the observables and the instantaneous block of the approximation.
fn solve_with_hartree(
    run: &Run,
    cluster: &Cluster,
    approx: Approx,
) -> (GreenSet, GreenSet, Solved, Box<dyn Fn(i64) -> DenseMat>) {
    let (nt, dt) = (run.contour.nt, run.contour.dt());
    let (g, sigma, hartree): (GreenSet, GreenSet, Box<dyn Fn(i64) -> DenseMat>) = match approx {
        Approx::Born => {
            let mut born = SecondBorn::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut born);
            (
                g,
                sigma,
                Box::new(move |tstp| born.sigma_hartree_at(tstp).clone()),
            )
        }
        Approx::Gw => {
            let mut gw = GW::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut gw);
            (
                g,
                sigma,
                Box::new(move |tstp| gw.sigma_hartree_at(tstp).clone()),
            )
        }
        Approx::Tpp => {
            let mut tpp = TMatrixPP::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut tpp);
            (
                g,
                sigma,
                Box::new(move |tstp| tpp.sigma_hartree_at(tstp).clone()),
            )
        }
        Approx::Tph => {
            let mut tph = TMatrixPH::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut tph);
            (
                g,
                sigma,
                Box::new(move |tstp| tph.sigma_hartree_at(tstp).clone()),
            )
        }
        Approx::Flex => {
            let mut flex = Flex::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut flex);
            (
                g,
                sigma,
                Box::new(move |tstp| flex.sigma_hartree_at(tstp).clone()),
            )
        }
    };
    let s = Solved::new(run, &g, &sigma, &hartree);
    (g, sigma, s, hartree)
}

/// Solves `cluster` with `approx` on `run`: `G`, the two-time self-energy
/// and the observables.
fn solve(run: &Run, cluster: &Cluster, approx: Approx) -> (GreenSet, GreenSet, Solved) {
    let (g, sigma, s, _) = solve_with_hartree(run, cluster, approx);
    (g, sigma, s)
}

/// Case Z: at `U = 0` FLEX returns the free solution (exactly) and agrees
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
        let (g, _, _) = solve(&run, &cluster, Approx::Flex);
        let g_free = run.solve(&mut ZeroSelfEnergy).0;
        let diff = max_abs_difference(g.get(K, 0), g_free.get(K, 0));
        assert!(
            diff <= 1e-15,
            "order {order}: FLEX at U = 0 vs free: {diff:.3e}"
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

/// Case C: FLEX is conservative: after the quench of the dimer and of the
/// atom the particle number and the total energy stay at their initial
/// values up to the truncation error of the solver, and the drifts are
/// those of the self-consistent second Born approximation on the same
/// grid (within one order of magnitude, and below `5e-3`): the drifts
/// shrink by an order of magnitude from the solver order 2 to the order
/// 4, as a truncation error of the propagation does.
#[test]
fn conservation_after_the_quench() {
    // [solver order 2, 4][case][approximation]: (|dN|/N, |dE|/N)
    let mut drift = [[[(-1.0f64, -1.0f64); 2]; 2]; 2];
    for (o, order) in [2, 4].into_iter().enumerate() {
        let dimer = quench_dimer(2.0, 1.0);
        let atom = quench_atom(1.5, 0.5);
        for (c, cluster) in [&dimer, &atom].into_iter().enumerate() {
            let run = Run::new(cluster, order, 0.5);
            for (a, approx) in [Approx::Born, Approx::Flex].into_iter().enumerate() {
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
    // `[0]` and FLEX `[1]`
    let [order2, order4] = drift;
    for (c, (d2, d4)) in order2.iter().zip(order4).enumerate() {
        let born = (d2[0].0.max(d4[0].0), d2[0].1.max(d4[0].1));
        let flex = (d2[1].0.max(d4[1].0), d2[1].1.max(d4[1].1));
        eprintln!(
            "C: case {c}: worst |dN|/N, |dE|/N: second Born {:.3e} {:.3e}, FLEX {:.3e} {:.3e}",
            born.0, born.1, flex.0, flex.1
        );
        // conservative at the truncation error of the solver
        assert!(
            flex.0 <= 5e-3 && flex.1 <= 5e-3,
            "case {c}: FLEX |dN|/N {:.3e} |dE|/N {:.3e}",
            flex.0,
            flex.1
        );
        // not worse than the self-consistent second Born
        assert!(
            flex.0 <= 10.0 * born.0 && flex.1 <= 10.0 * born.1,
            "case {c}: FLEX {:.3e} {:.3e}, second Born {:.3e} {:.3e}",
            flex.0,
            flex.1,
            born.0,
            born.1
        );
        // the truncation error of the propagation: the order 4 against the order 2
        assert!(
            d4[1].0 <= d2[1].0 / 10.0 && d4[1].1 <= d2[1].1 / 10.0,
            "case {c}: FLEX order 2 {:.3e} {:.3e}, order 4 {:.3e} {:.3e}",
            d2[1].0,
            d2[1].1,
            d4[1].0,
            d4[1].1
        );
    }
}

/// Case S: on a spin-symmetric cluster (no field, unpolarized) the FLEX
/// solution stays spin-symmetric: the two spins of every site carry the
/// same density and no opposite-spin coherence appears, at every step.
#[test]
fn spin_symmetry_is_kept() {
    for cluster in [quench_dimer(2.0, 1.0), quench_atom(1.5, 0.5)] {
        let n = cluster.n_sites();
        let run = Run::new(&cluster, 4, 0.5);
        let (g, _, _) = solve(&run, &cluster, Approx::Flex);
        let (mut polarization, mut coherence) = (0.0f64, 0.0f64);
        for tstp in 0..=run.contour.nt {
            let rho = density_matrix(g.get(K, 0), tstp);
            for i in 0..n {
                polarization = polarization
                    .max((rho.get(2 * i, 2 * i).re - rho.get(2 * i + 1, 2 * i + 1).re).abs());
                for j in 0..n {
                    coherence = coherence
                        .max(rho.get(2 * i, 2 * j + 1).abs())
                        .max(rho.get(2 * i + 1, 2 * j).abs());
                }
            }
        }
        eprintln!(
            "S: {n} site(s): polarization {polarization:.3e}, opposite-spin coherence {coherence:.3e}"
        );
        assert!(polarization <= 1e-12, "{polarization:.3e}");
        assert!(coherence <= 1e-12, "{coherence:.3e}");
    }
}

/// The error of an observable at a coupling, for a solver.
type Measure = fn(f64, &Solve) -> f64;

/// Case W: the errors of one-body observables against the exact
/// reference in the weak-coupling range, at the couplings `u = 1/2, 1/4,
/// 1/8`, for the second Born, GW, TPP, TPH and FLEX, with the local
/// exponents `log2 (e (u) / e (u / 2))`. An approximation exact through
/// the `n`-th order of the self-energy is exact through the `(n + 1)`-th
/// power of `U` in a one-body observable.
///
/// *Remarks* : *The observables*
///
/// - The site densities of the asymmetric dimer after the interaction
///   quench (asserted): the error of the second Born, GW, TPP and TPH
///   starts at `u^3`, the one of FLEX at `u^4`, below a quarter of the one
///   of the second Born at every coupling.
/// - The equilibrium kinetic energy of the half-filled dimer (recorded):
///   at `mu = U / 2` the third-order term of a particle-hole covariant
///   approximation vanishes, so the second Born gains the order of FLEX
///   in a one-body observable and both errors start at `u^4` (FLEX with
///   the larger coefficient: its fourth order is the channel resummation
///   of the frozen definition, `docs/theory/flex.md`, section 5); GW, TPP
///   and TPH alone are not covariant (the transformation maps the pp
///   ladder onto the ph ladder) and keep their `u^3` error.
///
/// The total double occupancy of the half-filled dimer after the quench, a
/// two-body observable (`d = E_U / U`, one power of `U` below the one-body
/// observables), is recorded for the second Born and FLEX. The table is
/// written to the report directory.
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
    ];
    let observables: [(&str, Measure); 2] = [
        ("asymmetric-dimer-density", asymmetric_density_error),
        ("dimer-equilibrium-kinetic", dimer_equilibrium_kinetic_error),
    ];
    let mut text = String::from("# case U approximation error\n");
    // [observable][approximation][coupling]
    let mut error = [[[0.0f64; 3]; 5]; 2];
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
    // [approximation][coupling]
    let mut double = [[0.0f64; 3]; 2];
    for (a, approx) in [Approx::Born, Approx::Flex].into_iter().enumerate() {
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
                    "W: {name}, U = {u}: {} error {:.6e}",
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
                eprintln!("W: {name}, U = {u}: {} exponent {x:.4}", approx.name());
            }
        }
    }
    for (a, approx) in [Approx::Born, Approx::Flex].into_iter().enumerate() {
        for (k, &u) in couplings.iter().enumerate() {
            eprintln!(
                "W: dimer-quench-double, U = {u}: {} error {:.6e}",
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

    // the asymmetric dimer: FLEX is exact through U^3 in the self-energy
    let (born, flex) = (error[0][0], error[0][4]);
    for (k, &u) in couplings.iter().enumerate() {
        assert!(
            flex[k] < born[k] / 4.0,
            "U = {u}: FLEX {:.3e}, second Born {:.3e}",
            flex[k],
            born[k]
        );
    }
    for (a, approx) in approximations.into_iter().enumerate() {
        for (k, &u) in couplings.iter().enumerate().skip(1) {
            let x = exponent(error[0][a], k);
            // the fourth order of FLEX, the third order of the others
            let limit = if a == 4 { 3.9..=5.0 } else { 2.7..=3.6 };
            assert!(
                limit.contains(&x),
                "U = {u}, {}: exponent {x:.4}",
                approx.name()
            );
        }
    }
}

/// Case E: the approximation-error tables of FLEX for the
/// two-site Hubbard quench and the Hubbard atom quench against the exact
/// real-time evolution, and the equilibrium dimer at half filling against
/// the exact thermal state as a function of `U`. The grid is fixed (the
/// quick profile, the solver order 4) so that the tables do not depend on
/// the active profile. The largest errors are asserted at 1.5 times the
/// documented values (`docs/acceptance/v2-flex.md`, section 4).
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
        let (g, _, s) = solve(&run, cluster, Approx::Flex);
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
        let (g, sigma, _, hartree) = solve_with_hartree(&run, &cluster, Approx::Flex);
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
        dimer_double_occupancy_error(2.0, &|cluster, run| solve(run, cluster, Approx::Flex));
    eprintln!("E: worst |d_approx - d_exact| of the dimer quench {d_quench:.4e}");
    eprintln!("E: equilibrium dimer: worst |n_approx - n_exact| {worst_eq_n:.4e}");
    eprintln!("E: equilibrium dimer: worst |d_approx - d_exact| {worst_eq_d:.4e}");
    // the documented values: the site densities of the quenches (`9.6e-6`),
    // the double occupancy of the dimer quench (`6.2e-2`), the density
    // (`0.0040`) and the double occupancy (`0.0976`) of the equilibrium table;
    // the grid is fixed, so the thresholds hold in both profiles
    assert!(
        worst <= 1.5 * 9.6e-6,
        "site density of the quenches: {worst:.3e}"
    );
    assert!(
        d_quench <= 1.5 * 6.2e-2,
        "double occupancy of the dimer quench: {d_quench:.4e}"
    );
    assert!(
        worst_eq_n <= 1.5 * 0.0040,
        "density of the equilibrium dimer: {worst_eq_n:.4e}"
    );
    assert!(
        worst_eq_d <= 1.5 * 0.0976,
        "double occupancy of the equilibrium dimer: {worst_eq_d:.4e}"
    );
}

/// The golden rows of the two-site chain quench at the solver order 4 on
/// the grid of the active test profile: `t`, `N`, `E_kin`, `E_pot`, `E_tot`,
/// `Re G^R_00(t, 0)` and `Im G^<_00(t, t)`.
fn golden_rows() -> Vec<Vec<f64>> {
    let cluster = quench_dimer(2.0, 1.0);
    let run = Run::new(&cluster, 4, 0.5);
    let (g, _, s) = solve(&run, &cluster, Approx::Flex);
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
/// chain quench with FLEX, is reproduced.
#[test]
fn golden_flex_dimer_quench() {
    let text = fs::read_to_string(golden_path("v2-flex-dimer-quench"))
        .expect("the golden standard is missing: run write_golden_flex_dimer_quench");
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
fn write_golden_flex_dimer_quench() {
    let path = golden_path("v2-flex-dimer-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_00", "gless_00"],
        &golden_rows(),
    )
    .unwrap();
}
