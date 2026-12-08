//
// Project : QuYuan (曲院)
// File    : tests/tpp.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : integration tests of the T-matrix approximation
//

//! The acceptance cases of the P6 case table (`docs/acceptance/p6-cases.md`)
//! run through the public API: the T-matrix approximation, the driver, the
//! observables and the exact-diagonalization reference.
//!
//! *Remarks* : *Reports*
//!
//! The approximation-error tables against the exact-diagonalization
//! reference are written to
//! `docs/acceptance/approximation-error/p6/tpp/` by
//! `approximation_error_tables`; the golden standards of the two test
//! profiles are `tests/golden/p6-tpp-chain-quench.txt` and
//! `tests/golden/p6-tpp-chain-quench-release.txt`, written by
//! `write_golden_tpp_chain_quench` (ignored).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::io::fmt_g17;
use kadanoffbaym::observables::density_matrix;

use feynman::config::MatsubaraSolver;
use feynman::driver::{DriverError, Stage};
use feynman::ed::{HubbardModel, RealTimeEvolution, ThermalState};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling, Drive};
use feynman::sigma::{HartreeFock, SecondBorn, TMatrixPP};

use feynman::driver::solve_with_sigma;
use feynman::observables::{double_occupancy_total, energy};
use feynman::output::write_table;

use util::{Run, Solved, ZeroSelfEnergy};

use util::{HSTEP, K, dimer_double_occupancy_error, golden_path, grid, max_abs_difference};

/// The directory of the approximation-error tables.
const ERROR_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/p6/tpp"
);

/// The Hubbard dimer: hopping `t = 1`, the on-site `u` on both sites,
/// `mu`, no `V`.
fn hubbard_dimer(u: Coupling, mu: Coupling) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![u; 2],
        vec![],
        mu,
    )
    .unwrap()
}

/// The Hubbard atom: the on-site `u`, `mu`, no hopping.
fn hubbard_atom(u: Coupling, mu: Coupling) -> Cluster {
    Cluster::new(
        1,
        1,
        vec![Coupling::constant(0.0)],
        vec![],
        vec![u],
        vec![],
        mu,
    )
    .unwrap()
}

/// The quench of the dimer: `U` from 0 to `u1` at `t = 0`, `mu`.
fn quench_dimer(u1: f64, mu: f64) -> Cluster {
    hubbard_dimer(
        Coupling::driven(0.0, u1, Drive::step(0.0)),
        Coupling::constant(mu),
    )
}

/// The quench of the atom: `U` from 0 to `u1` at `t = 0`, `mu`.
fn quench_atom(u1: f64, mu: f64) -> Cluster {
    hubbard_atom(
        Coupling::driven(0.0, u1, Drive::step(0.0)),
        Coupling::constant(mu),
    )
}

/// Solves `cluster` with the T-matrix approximation of the solver order `order`
/// on the grid of the profile, the Matsubara loop mixing with 0.5: `G`,
/// the two-time self-energy, the approximation and the run.
fn solve_tpp(cluster: &Cluster, order: i64) -> (GreenSet, GreenSet, TMatrixPP, Run) {
    let run = Run::new(cluster, order, 0.5);
    let (g, sigma, tpp) = solve_tpp_on(&run, cluster);
    (g, sigma, tpp, run)
}

/// Solves `cluster` with the T-matrix approximation on the given `run`.
fn solve_tpp_on(run: &Run, cluster: &Cluster) -> (GreenSet, GreenSet, TMatrixPP) {
    let mut tpp = TMatrixPP::new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut tpp);
    (g, sigma, tpp)
}

/// The observables of a TPP run.
fn tpp_series(run: &Run, g: &GreenSet, sigma: &GreenSet, tpp: &TMatrixPP) -> Solved {
    Solved::new(run, g, sigma, &|tstp| tpp.sigma_hartree_at(tstp).clone())
}

/// The density `n_{i sigma}(t)` of the library steps `0..=nt`.
fn site_density(g: &GreenSet, tstp: i64, i: usize, sigma: usize) -> f64 {
    let rho = density_matrix(g.get(K, 0), tstp);
    rho.get(2 * i + sigma, 2 * i + sigma).re
}

/// The exact-diagonalization models of a cluster whose couplings are
/// constant before and after a step at `t = 0`: the initial state and the
/// quenched Hamiltonian. One orbital per site, `eps = 0`.
fn ed_models(cluster: &Cluster) -> (HubbardModel, HubbardModel) {
    let n = cluster.n_sites();
    let hopping: Vec<(usize, usize, f64)> = (0..n)
        .flat_map(|i| (i + 1..n).map(move |j| (i, j, 1.0)))
        .collect();
    let u0: Vec<f64> = (0..n).map(|i| cluster.u_initial(i)).collect();
    let u1: Vec<f64> = (0..n).map(|i| cluster.u_at(i, 1.0)).collect();
    let mu = cluster.mu(1.0);
    (
        HubbardModel::new(n, vec![0.0; n], hopping.clone(), u0, mu),
        HubbardModel::new(n, vec![0.0; n], hopping, u1, mu),
    )
}

/// The total double occupancy of a TPP run at `tstp`, `E_U / U`, or `None`
/// when `U = 0`.
fn total_double_occupancy(cluster: &Cluster, run: &Run, s: &Solved, tstp: i64) -> Option<f64> {
    let t = tstp as f64 * run.contour.dt();
    double_occupancy_total(s.epot[tstp as usize], cluster.uniform_hubbard_u(t)?)
}

/// Case Z: at `U = 0` the TPP run is the free solution (it returns to it
/// exactly) and agrees with the exact diagonalization: the Matsubara
/// component and the density matrix on the Matsubara axis, and the
/// real-time densities equal to the equilibrium ones up to the truncation
/// error of the propagation.
#[test]
fn zero_interaction_matches_ed_and_the_free_solution() {
    let cluster = hubbard_dimer(Coupling::constant(0.0), Coupling::constant(0.7));
    let (ed, _) = ed_models(&cluster);
    let mut worst_g = 0.0f64;
    let mut worst_rho = 0.0f64;
    let mut worst_n = 0.0f64;
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 1.0);
        let (g, _, _) = solve_tpp_on(&run, &cluster);
        let g_free = run.solve(&mut ZeroSelfEnergy).0;
        let diff = max_abs_difference(g.get(K, 0), g_free.get(K, 0));
        assert!(
            diff <= 1e-15,
            "order {order}: TPP at U = 0 vs free: {diff:.3e}"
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

/// Case C: the T-matrix approximation is conservative: after the quench of the
/// dimer the particle number and the total energy stay at their initial
/// values, up to the truncation error of the solver.
#[test]
fn particle_number_and_energy_conserved_after_the_quench() {
    let cluster = quench_dimer(2.0, 1.0);
    let mut worst = (0.0f64, 0.0f64);
    for order in [2, 4] {
        let (g, sigma, tpp, run) = solve_tpp(&cluster, order);
        let s = tpp_series(&run, &g, &sigma, &tpp);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        worst.0 = worst.0.max(dn);
        worst.1 = worst.1.max(de);
        eprintln!("C: order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
    }
    assert!(worst.0 <= 5e-3, "|dN|/N: {:.3e}", worst.0);
    assert!(worst.1 <= 5e-3, "|dE|/N: {:.3e}", worst.1);
}

/// The rows of one time step of an approximation-error table: `n_i` per
/// site and the total double occupancy, the approximation against the
/// exact reference.
#[allow(clippy::too_many_arguments)]
fn error_rows(
    label: &str,
    cluster: &Cluster,
    run: &Run,
    g: &GreenSet,
    s: &Solved,
    evolution: &RealTimeEvolution,
    model1: &HubbardModel,
    out: &mut String,
) {
    let n = cluster.n_sites();
    for tstp in 0..=run.contour.nt {
        let t = tstp as f64 * run.contour.dt();
        for i in 0..n {
            let approx: f64 = (0..2).map(|sigma| site_density(g, tstp, i, sigma)).sum();
            let reference: f64 = (0..2)
                .map(|sigma| evolution.density(model1, i, sigma, t))
                .sum();
            out.push_str(&format!(
                "{label} {t} n_{i} {} {} {}\n",
                fmt_g17(approx),
                fmt_g17(reference),
                fmt_g17(approx - reference)
            ));
        }
        let approx = total_double_occupancy(cluster, run, s, tstp);
        let reference: f64 = (0..n)
            .map(|i| evolution.double_occupancy(model1, i, t))
            .sum();
        let approx = approx
            .map(fmt_g17)
            .unwrap_or_else(|| "unavailable".to_string());
        let diff = match total_double_occupancy(cluster, run, s, tstp) {
            Some(x) => fmt_g17(x - reference),
            None => "unavailable".to_string(),
        };
        out.push_str(&format!(
            "{label} {t} d_total {approx} {} {diff}\n",
            fmt_g17(reference)
        ));
    }
}

/// Case E: the approximation-error tables of the two-site
/// Hubbard quench and of the Hubbard atom quench against the exact
/// real-time evolution, and the equilibrium densities and double
/// occupancies of the dimer against the exact thermal state as functions
/// of `U`. The grid is fixed (the quick profile, solver order 4) so that
/// the tables do not depend on the active profile.
///
/// The largest errors are asserted at 1.5 times the documented values
/// (`docs/acceptance/p6-cases.md`, case E, and the tables of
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
        eprintln!("E: {name}");
        let run = Run::with_grid(cluster, 4, 0.5, 20, 24, beta, HSTEP);
        let (g, sigma, tpp) = solve_tpp_on(&run, cluster);
        let s = tpp_series(&run, &g, &sigma, &tpp);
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
    // the equilibrium dimer at half filling as a function of U (up to the
    // RPA pole of the half-filled atom, U^2 P^2 = 1 at U = 4)
    let mut text = String::from("# U n_approx n_exact d_approx d_exact\n");
    let (mut worst_eq_n, mut worst_eq_d) = (0.0f64, 0.0f64);
    for u in [0.5, 1.0, 2.0, 3.0] {
        let cluster = hubbard_dimer(Coupling::constant(u), Coupling::constant(1.0));
        let run = Run::with_grid(&cluster, 4, 0.5, 4, 24, beta, HSTEP);
        eprintln!("E: equilibrium dimer at U = {u}");
        let (g, sigma, tpp) = solve_tpp_on(&run, &cluster);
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
        let d_h = tpp.sigma_hartree_at(MATSUBARA).clone();
        let (_, epot, _) = energy(
            MATSUBARA,
            g.get(K, 0),
            sigma.get(K, 0),
            &d_h,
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
    let d_quench = dimer_double_occupancy_error(2.0, &|cluster, run| {
        let (g, sigma, tpp) = solve_tpp_on(run, cluster);
        let s = tpp_series(run, &g, &sigma, &tpp);
        (g, sigma, s)
    });
    eprintln!("E: worst |d_approx - d_exact| of the dimer quench {d_quench:.4e}");
    eprintln!("E: equilibrium dimer: worst |n_approx - n_exact| {worst_eq_n:.4e}");
    eprintln!("E: equilibrium dimer: worst |d_approx - d_exact| {worst_eq_d:.4e}");
    // the documented values: the site densities of the quenches (`7.8e-6`),
    // the double occupancy of the dimer quench (`3.8e-2`), the density
    // (`0.0412`) and the double occupancy (`0.1354`) of the equilibrium table;
    // the grid is fixed, so the thresholds hold in both profiles
    assert!(
        worst <= 1.5 * 7.8e-6,
        "site density of the quenches: {worst:.3e}"
    );
    assert!(
        d_quench <= 1.5 * 3.8e-2,
        "double occupancy of the dimer quench: {d_quench:.4e}"
    );
    assert!(
        worst_eq_n <= 1.5 * 0.0412,
        "density of the equilibrium dimer: {worst_eq_n:.4e}"
    );
    assert!(
        worst_eq_d <= 1.5 * 0.1354,
        "double occupancy of the equilibrium dimer: {worst_eq_d:.4e}"
    );
}

/// The golden rows of the two-site chain quench at the solver order 4 on
/// the grid of the active test profile: `t`, `N`, `E_kin`, `E_pot`, `E_tot`,
/// `Re G^R_00(t, 0)` and `Im G^<_00(t, t)`.
fn golden_rows() -> Vec<Vec<f64>> {
    let cluster = quench_dimer(2.0, 1.0);
    let run = Run::new(&cluster, 4, 0.5);
    let (g, sigma, tpp) = solve_tpp_on(&run, &cluster);
    let s = tpp_series(&run, &g, &sigma, &tpp);
    let gb = g.get(K, 0);
    let mut rows = Vec::new();
    for tstp in 0..=run.contour.nt {
        let gret = gb.ret.block(gb.ret.idx(tstp, 0))[0].re;
        let gless = gb.less.block(gb.less.idx(tstp, tstp))[0].im;
        let k = tstp as usize;
        rows.push(vec![
            tstp as f64 * HSTEP,
            s.n[k],
            s.ekin[k],
            s.epot[k],
            s.etot[k],
            gret,
            gless,
        ]);
    }
    rows
}

/// Case G: the golden standard of the active test profile, the two-site
/// chain quench with the T-matrix approximation, is reproduced.
#[test]
fn golden_tpp_chain_quench() {
    let text = fs::read_to_string(golden_path("p6-tpp-chain-quench"))
        .expect("the golden standard is missing: run write_golden_tpp_chain_quench");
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
fn write_golden_tpp_chain_quench() {
    let path = golden_path("p6-tpp-chain-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_00", "gless_00"],
        &golden_rows(),
    )
    .unwrap();
}

/// The auxiliary solve of the T matrix that does not meet `residual_tol`
/// is an inner error of the Matsubara stage (V2a of the v4 plan): with a
/// threshold no residual can meet the TPP dimer fails at its first solve
/// after the largest number of corrections, and the message names the
/// approximation, the residual and the threshold.
#[test]
fn auxiliary_residual_above_the_threshold_is_an_inner_error() {
    let cluster = hubbard_dimer(Coupling::constant(2.0), Coupling::constant(1.0));
    let mut run = Run::new(&cluster, 4, 0.5);
    run.solver.residual_tol = f64::MIN_POSITIVE;
    let mut g = run.greens();
    let mut sigma = run.greens();
    let mut tpp = TMatrixPP::new(&cluster, run.contour.nt, HSTEP);
    let err = solve_with_sigma(&mut tpp, &run.ctx(), &mut g, &mut sigma, &mut |_| {}).unwrap_err();
    let text = err.to_string();
    assert!(
        matches!(err, DriverError::Inner(Stage::Matsubara, 0, _)),
        "{text}"
    );
    assert!(text.contains("TPP: "), "{text}");
    assert!(text.contains("preconditioned corrections"), "{text}");
    assert!(
        text.ends_with(&format!("above residual_tol {:.6e}", f64::MIN_POSITIVE)),
        "{text}"
    );
    eprintln!("V2a: {text}");
}

/// The auxiliary VIE2 takes the fixed-point solver of the library under
/// every Matsubara method of the Dyson equation (decision D2 of the v4
/// plan): with `cg` and `fourier` the TPP dimer meets `residual_tol = 1e-10`
/// at every solve, where the conjugate-gradient and the Fourier solutions
/// of the auxiliary equation alone stayed between `1.4e-4` and `7.9e-4`
/// (measured on 2026-12-07).
#[test]
fn auxiliary_solve_takes_the_fixed_point_solver_under_every_method() {
    let cluster = hubbard_dimer(Coupling::constant(2.0), Coupling::constant(1.0));
    for method in [MatsubaraSolver::Cg, MatsubaraSolver::Fourier] {
        let mut run = Run::with_grid(&cluster, 4, 0.5, 10, 64, 5.0, HSTEP);
        run.solver.method = method;
        run.solver.residual_tol = 1e-10;
        let mut g = run.greens();
        let mut sigma = run.greens();
        let mut tpp = TMatrixPP::new(&cluster, run.contour.nt, HSTEP);
        solve_with_sigma(&mut tpp, &run.ctx(), &mut g, &mut sigma, &mut |_| {})
            .unwrap_or_else(|err| panic!("{method:?}: {err}"));
    }
}
