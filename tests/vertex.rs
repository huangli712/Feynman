//
// Project : QuYuan (曲院)
// File    : tests/vertex.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : acceptance cases of the non-local vertex (P7)
//

//! The acceptance cases of PLAN.md stage P7 (`docs/acceptance/p7-cases.md`):
//! the Hartree-Fock, second Born and GW approximations through the
//! density-density vertex of the on-site `U` and the non-local `V_ij`
//! (`docs/theory/vertex.md`). Case R0 reproduces the golden standards of
//! P3 and P5 through the vertex; cases S, C and C' check the stationarity
//! of an undriven `V`-only cluster and the conservation after a quench of
//! `V`, where the Fock term and the second-order exchange are active; case
//! W checks the weak-coupling scaling in `V`; case G is the golden standard
//! of a quench with both couplings, `tests/golden/p7-2v-chain-quench.txt`,
//! written by `write_golden_with_v` (ignored). The ladders of P6 with the
//! pair basis of `docs/theory/vertex.md`, section 5 (`TMatrixPP`,
//! `TMatrixPH`), run the same stationarity and conservation cases with
//! `V`: the conservation of the particle-hole ladder in the pure-`V`
//! quench is the gate of its acceptance, and case E tabulates the
//! equilibrium dimer with `U` and `V` against the exact thermal state
//! (`docs/acceptance/approximation-error/p7/`).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::{Path, PathBuf};

use kadanoffbaym::complex::Complex;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::io::fmt_g17;
use kadanoffbaym::observables::density_matrix;

use feynman::ed::{KanamoriModel, SectorModel, ThermalState};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling, Drive};
use feynman::output::write_table;
use feynman::sigma::{GW, HartreeFock, SecondBorn, TMatrixPH, TMatrixPP};

use util::{HSTEP, K, Run, Solved, ZeroSelfEnergy, is_release};

/// The golden standard of P3 (second Born).
const GOLDEN_2B: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/golden/p3-2b-chain-quench.txt"
);

/// The golden standard of P5 (GW).
const GOLDEN_GW: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/golden/p5-gw-chain-quench.txt"
);

/// The golden standard of P7 (second Born with `U` and `V`).
const GOLDEN_V: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/golden/p7-2v-chain-quench.txt"
);

/// The directory of the approximation-error tables of P7.
const ERROR_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/p7"
);

/// A dimer with hopping `t = 1`, the on-site `u` on both sites, the bond
/// `v` between them (no bond when `None`) and `mu`.
fn dimer(u: Coupling, v: Option<Coupling>, mu: f64) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![u; 2],
        v.map(|v| vec![(0, 1, v)]).unwrap_or_default(),
        Coupling::constant(mu),
    )
    .unwrap()
}

/// The quench of the dimer with `U` and `V` both stepping from zero.
fn quench(u1: f64, v1: f64, mu: f64) -> Cluster {
    dimer(
        Coupling::driven(0.0, u1, Drive::step(0.0)),
        Some(Coupling::driven(0.0, v1, Drive::step(0.0))),
        mu,
    )
}

/// Solves `cluster` with the second Born on `run`.
fn solve_2b(run: &Run, cluster: &Cluster) -> (GreenSet, GreenSet, SecondBorn) {
    let mut born = SecondBorn::new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut born);
    (g, sigma, born)
}

/// Solves `cluster` with GW on `run`.
fn solve_gw(run: &Run, cluster: &Cluster) -> (GreenSet, GreenSet, GW) {
    let mut gw = GW::new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut gw);
    (g, sigma, gw)
}

/// The observables of a second Born run.
fn series_2b(run: &Run, g: &GreenSet, sigma: &GreenSet, born: &SecondBorn) -> Solved {
    Solved::new(run, g, sigma, &|tstp| born.sigma_hartree_at(tstp).clone())
}

/// The observables of a GW run.
fn series_gw(run: &Run, g: &GreenSet, sigma: &GreenSet, gw: &GW) -> Solved {
    Solved::new(run, g, sigma, &|tstp| gw.sigma_hartree_at(tstp).clone())
}

/// Solves `cluster` with the particle-particle ladder on `run`.
fn solve_tpp(run: &Run, cluster: &Cluster) -> (GreenSet, GreenSet, TMatrixPP) {
    let mut tpp = TMatrixPP::new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut tpp);
    (g, sigma, tpp)
}

/// Solves `cluster` with the particle-hole ladder on `run`.
fn solve_tph(run: &Run, cluster: &Cluster) -> (GreenSet, GreenSet, TMatrixPH) {
    let mut tph = TMatrixPH::new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut tph);
    (g, sigma, tph)
}

/// The observables of a particle-particle ladder run.
fn series_tpp(run: &Run, g: &GreenSet, sigma: &GreenSet, tpp: &TMatrixPP) -> Solved {
    Solved::new(run, g, sigma, &|tstp| tpp.sigma_hartree_at(tstp).clone())
}

/// The observables of a particle-hole ladder run.
fn series_tph(run: &Run, g: &GreenSet, sigma: &GreenSet, tph: &TMatrixPH) -> Solved {
    Solved::new(run, g, sigma, &|tstp| tph.sigma_hartree_at(tstp).clone())
}

/// `N` and the interaction energy of the exact thermal state, at `beta`,
/// of the dimer with the on-site `u`, the bond `v` and hopping `t = 1`:
/// the Kanamori image of one site with two orbitals (`U' = v`, `J = 0`).
fn ed_dimer(u: f64, v: f64, mu: f64, beta: f64) -> (f64, f64) {
    let model = KanamoriModel::new(
        1,
        2,
        vec![0.0; 2],
        vec![(0, 1, 1.0)],
        vec![u; 2],
        vec![v; 2],
        vec![0.0; 2],
        mu,
    );
    let state = ThermalState::new(&model, beta);
    let e_int: f64 = (0..=model.n_spin_orbitals())
        .map(|p| {
            let sector = &model.sectors()[p];
            state.expectation(p, &model.interaction_matrix(sector))
        })
        .sum();
    let n = model.n_spin_orbitals();
    let rho = state.density_matrix(&model);
    ((0..n).map(|a| rho[a * n + a]).sum(), e_int)
}

/// Solves `cluster` with Hartree-Fock: `G` and the observables.
fn solve_hf(run: &Run, cluster: &Cluster) -> (GreenSet, Solved) {
    let mut hf = HartreeFock::new(cluster, run.contour.nt);
    let (g, _) = run.solve(&mut hf);
    let sigma = run.greens();
    let s = Solved::new(run, &g, &sigma, &|tstp| hf.sigma_at(tstp).clone());
    (g, s)
}

/// The site density `n_{i sigma}(t)` of a library step.
fn site_density(g: &GreenSet, tstp: i64, i: usize, sigma: usize) -> f64 {
    let rho = density_matrix(g.get(K, 0), tstp);
    rho.get(2 * i + sigma, 2 * i + sigma).re
}

/// The golden rows of a run on the grid of the quick profile: `t`, `N`,
/// `E_kin`, `E_pot`, `E_tot`, `Re G^R_00(t, 0)` and `Im G^<_00(t, t)`.
fn golden_rows(run: &Run, g: &GreenSet, s: &Solved) -> Vec<Vec<f64>> {
    let gb = g.get(K, 0);
    let mut rows = Vec::new();
    for tstp in 0..=run.contour.nt {
        let gret = gb.ret.block(gb.ret.idx(tstp, 0))[0].re;
        let gless = gb.less.block(gb.less.idx(tstp, tstp))[0].im;
        let k = tstp as usize;
        rows.push(vec![
            tstp as f64 * run.contour.dt(),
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

/// The largest absolute difference between the rows and the golden
/// standard at `path`.
fn golden_difference(path: &str, rows: &[Vec<f64>]) -> f64 {
    let text = fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("the golden standard {path} is missing: {e}"));
    let expected: Vec<Vec<f64>> = text
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), expected.len(), "{path}");
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    worst
}

/// Case R0: the golden cases of P3 and P5, the dimer quench `U: 0 -> 2`
/// at `mu = 1` with the on-site interaction only, are reproduced through
/// the vertex matrix by the second Born and by GW.
#[test]
fn r0_onsite_goldens_through_the_vertex() {
    if is_release() {
        // the golden standards are quick-profile numbers
        return;
    }
    let cluster = dimer(Coupling::driven(0.0, 2.0, Drive::step(0.0)), None, 1.0);
    let run = Run::with_grid(&cluster, 4, 0.5, 20, 24, 5.0, HSTEP);
    let (g, sigma, born) = solve_2b(&run, &cluster);
    let s = series_2b(&run, &g, &sigma, &born);
    let worst = golden_difference(GOLDEN_2B, &golden_rows(&run, &g, &s));
    eprintln!("R0: golden standard of P3 through the vertex: {worst:.3e}");
    assert!(worst <= 1e-12, "P3 golden: {worst:.3e}");
    let (g, sigma, gw) = solve_gw(&run, &cluster);
    let s = series_gw(&run, &g, &sigma, &gw);
    let worst = golden_difference(GOLDEN_GW, &golden_rows(&run, &g, &s));
    eprintln!("R0: golden standard of P5 through the vertex: {worst:.3e}");
    assert!(worst <= 1e-12, "P5 golden: {worst:.3e}");
}

/// The stationarity of an undriven run: the largest drift of `N(t)` away
/// from `N^M` and of `E_tot(t)` away from its first value, per particle,
/// and of the site densities away from their Matsubara values.
fn stationarity(run: &Run, g: &GreenSet, s: &Solved) -> (f64, f64, f64) {
    let rho = density_matrix(g.get(K, 0), MATSUBARA);
    let mut n_drift = 0.0f64;
    let mut e_drift = 0.0f64;
    let mut site_drift = 0.0f64;
    for tstp in 0..=run.contour.nt {
        let k = tstp as usize;
        n_drift = n_drift.max((s.n[k] - s.n_m).abs() / s.n_m);
        e_drift = e_drift.max((s.etot[k] - s.etot[0]).abs() / s.n_m);
        for i in 0..2 {
            for sigma in 0..2 {
                let a = 2 * i + sigma;
                let x = site_density(g, tstp, i, sigma);
                site_drift = site_drift.max((x - rho.get(a, a).re).abs());
            }
        }
    }
    (n_drift, e_drift, site_drift)
}

/// The frozen threshold of the stationarity drifts of case S, per solver
/// order and test profile: the truncation error of the second-order
/// propagation at `h = 0.05` at order 2, that of the fourth-order
/// propagation at order 4 (PLAN.md 6.1, frozen per profile).
fn stationarity_tolerance(order: i64) -> f64 {
    match (order, is_release()) {
        (2, false) => 1e-3,
        (2, true) => 3e-3,
        (_, _) => 1e-5,
    }
}

/// The frozen threshold of the conservation drifts of cases C and C', per
/// solver order and test profile, calibrated as `stationarity_tolerance`.
fn conservation_tolerance(order: i64) -> f64 {
    match (order, is_release()) {
        (2, false) => 5e-4,
        (2, true) => 1e-3,
        (_, _) => 1e-4,
    }
}

/// Case S: a dimer with `U = 0`, `V = 0.5`, hopping `t = 1` at `mu = 1`
/// and no drive is stationary under Hartree-Fock, the second Born and
/// GW: the Matsubara self-energy and the real-time one describe the same
/// state, so `N`, `E_tot` and the site densities stay at their Matsubara
/// values up to the truncation error of the propagation.
#[test]
fn s_only_v_undriven_is_stationary() {
    let cluster = dimer(Coupling::constant(0.0), Some(Coupling::constant(0.5)), 1.0);
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 0.5);
        let tol = stationarity_tolerance(order);
        let (g, s) = solve_hf(&run, &cluster);
        let (dn, de, ds) = stationarity(&run, &g, &s);
        eprintln!("S: HF order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e} |dn_i| {ds:.3e}");
        assert!(
            dn <= tol && de <= tol && ds <= tol,
            "HF order {order}: {dn:.3e} {de:.3e} {ds:.3e}"
        );
        let (g, sigma, born) = solve_2b(&run, &cluster);
        let s = series_2b(&run, &g, &sigma, &born);
        let (dn, de, ds) = stationarity(&run, &g, &s);
        eprintln!("S: 2B order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e} |dn_i| {ds:.3e}");
        assert!(
            dn <= tol && de <= tol && ds <= tol,
            "2B order {order}: {dn:.3e} {de:.3e} {ds:.3e}"
        );
        let (g, sigma, gw) = solve_gw(&run, &cluster);
        let s = series_gw(&run, &g, &sigma, &gw);
        let (dn, de, ds) = stationarity(&run, &g, &s);
        eprintln!("S: GW order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e} |dn_i| {ds:.3e}");
        assert!(
            dn <= tol && de <= tol && ds <= tol,
            "GW order {order}: {dn:.3e} {de:.3e} {ds:.3e}"
        );
    }
}

/// Case C: with `U = 0` and `V: 0.2 -> 1.0` at `t = 0` (hopping `t = 1`,
/// `mu = 1`: `rho` has inter-site elements, so the Fock term and the
/// second-order exchange are active), the particle number and the total
/// energy are conserved after the quench by Hartree-Fock, the second Born
/// and GW.
#[test]
fn c_only_v_quench_conserves() {
    let cluster = dimer(
        Coupling::constant(0.0),
        Some(Coupling::driven(0.2, 1.0, Drive::step(0.0))),
        1.0,
    );
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 0.5);
        let tol = conservation_tolerance(order);
        let (_, s) = solve_hf(&run, &cluster);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("C: HF order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
        assert!(
            dn <= tol && de <= tol,
            "HF order {order}: {dn:.3e} {de:.3e}"
        );
        let (g, sigma, born) = solve_2b(&run, &cluster);
        let s = series_2b(&run, &g, &sigma, &born);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("C: 2B order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
        assert!(
            dn <= tol && de <= tol,
            "2B order {order}: {dn:.3e} {de:.3e}"
        );
        let (g, sigma, gw) = solve_gw(&run, &cluster);
        let s = series_gw(&run, &g, &sigma, &gw);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("C: GW order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
        assert!(
            dn <= tol && de <= tol,
            "GW order {order}: {dn:.3e} {de:.3e}"
        );
    }
}

/// Case C': as case C with both couplings, `U = 1` and `V: 0 -> 0.6`.
#[test]
fn c_prime_u_and_v_quench_conserves() {
    let cluster = dimer(
        Coupling::constant(1.0),
        Some(Coupling::driven(0.0, 0.6, Drive::step(0.0))),
        1.0,
    );
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 0.5);
        let tol = conservation_tolerance(order);
        let (g, sigma, born) = solve_2b(&run, &cluster);
        let s = series_2b(&run, &g, &sigma, &born);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("C': 2B order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
        assert!(
            dn <= tol && de <= tol,
            "2B order {order}: {dn:.3e} {de:.3e}"
        );
        let (g, sigma, gw) = solve_gw(&run, &cluster);
        let s = series_gw(&run, &g, &sigma, &gw);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("C': GW order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
        assert!(
            dn <= tol && de <= tol,
            "GW order {order}: {dn:.3e} {de:.3e}"
        );
    }
}

/// Case W: with `U = 0` and a constant `V`, the correlated density
/// correction of the second Born, the difference to the
/// self-consistent Hartree-Fock density, scales as `V^2` at weak coupling.
#[test]
fn w_weak_coupling_with_v() {
    let mut correction = Vec::new();
    for v in [0.05, 0.1] {
        let cluster = dimer(Coupling::constant(0.0), Some(Coupling::constant(v)), 1.3);
        let run = Run::new(&cluster, 2, 0.5);
        let (g, sigma, born) = solve_2b(&run, &cluster);
        let n_born = series_2b(&run, &g, &sigma, &born).n_m;
        let (_, s) = solve_hf(&run, &cluster);
        let n_hf = s.n_m;
        correction.push((n_born - n_hf) / (v * v));
    }
    let (c1, c2) = (correction[1], correction[0]);
    eprintln!("W: (n_2B - n_HF)/V^2 at V = 0.1: {c1:.6}, at V = 0.05: {c2:.6}");
    assert!(((c1 - c2) / c2).abs() < 0.1, "{c1} vs {c2}");
}

/// Case G: the golden standard of the quick profile, the dimer quench
/// `U: 0 -> 0.5`, `V: 0 -> 0.5` at `mu = 1` with the second Born, is
/// reproduced.
#[test]
fn g_golden_with_v() {
    if is_release() {
        return;
    }
    let cluster = quench(0.5, 0.5, 1.0);
    let run = Run::with_grid(&cluster, 4, 0.5, 20, 24, 5.0, HSTEP);
    let (g, sigma, born) = solve_2b(&run, &cluster);
    let s = series_2b(&run, &g, &sigma, &born);
    let worst = golden_difference(GOLDEN_V, &golden_rows(&run, &g, &s));
    eprintln!("G: golden standard with V reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the quick profile (ignored; the file is
/// updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_with_v() {
    let cluster = quench(0.5, 0.5, 1.0);
    let run = Run::with_grid(&cluster, 4, 0.5, 20, 24, 5.0, HSTEP);
    let (g, sigma, born) = solve_2b(&run, &cluster);
    let s = series_2b(&run, &g, &sigma, &born);
    let path = PathBuf::from(GOLDEN_V);
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_00", "gless_00"],
        &golden_rows(&run, &g, &s),
    )
    .unwrap();
}

/// The run of the golden case with `V` converges in the release profile
/// too.
#[test]
fn golden_with_v_converges() {
    let cluster = quench(0.5, 0.5, 1.0);
    let run = Run::new(&cluster, 4, 0.5);
    let _ = solve_2b(&run, &cluster);
}

/// Case S-L: the undriven `V`-only dimer of case S is stationary under the
/// two ladders in the pair basis.
#[test]
fn s_ladders_only_v_undriven_is_stationary() {
    let cluster = dimer(Coupling::constant(0.0), Some(Coupling::constant(0.5)), 1.0);
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 0.5);
        let tol = stationarity_tolerance(order);
        let (g, sigma, tpp) = solve_tpp(&run, &cluster);
        let s = series_tpp(&run, &g, &sigma, &tpp);
        let (dn, de, ds) = stationarity(&run, &g, &s);
        eprintln!("S: TPP order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e} |dn_i| {ds:.3e}");
        assert!(
            dn <= tol && de <= tol && ds <= tol,
            "TPP order {order}: {dn:.3e} {de:.3e} {ds:.3e}"
        );
        let (g, sigma, tph) = solve_tph(&run, &cluster);
        let s = series_tph(&run, &g, &sigma, &tph);
        let (dn, de, ds) = stationarity(&run, &g, &s);
        eprintln!("S: TPH order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e} |dn_i| {ds:.3e}");
        assert!(
            dn <= tol && de <= tol && ds <= tol,
            "TPH order {order}: {dn:.3e} {de:.3e} {ds:.3e}"
        );
    }
}

/// Case C-L: the quench of `V` alone of case C conserves the particle
/// number and the total energy under the two ladders; the particle-hole
/// ladder in the pair basis passes its gate here.
#[test]
fn c_ladders_only_v_quench_conserves() {
    let cluster = dimer(
        Coupling::constant(0.0),
        Some(Coupling::driven(0.2, 1.0, Drive::step(0.0))),
        1.0,
    );
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 0.5);
        let tol = conservation_tolerance(order);
        let (g, sigma, tpp) = solve_tpp(&run, &cluster);
        let s = series_tpp(&run, &g, &sigma, &tpp);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("C: TPP order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
        assert!(
            dn <= tol && de <= tol,
            "TPP order {order}: {dn:.3e} {de:.3e}"
        );
        let (g, sigma, tph) = solve_tph(&run, &cluster);
        let s = series_tph(&run, &g, &sigma, &tph);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("C: TPH order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
        assert!(
            dn <= tol && de <= tol,
            "TPH order {order}: {dn:.3e} {de:.3e}"
        );
    }
}

/// Case C'-L: as case C' with both couplings, `U = 1` and `V: 0 -> 0.6`,
/// under the two ladders.
#[test]
fn c_prime_ladders_u_and_v_quench_conserves() {
    let cluster = dimer(
        Coupling::constant(1.0),
        Some(Coupling::driven(0.0, 0.6, Drive::step(0.0))),
        1.0,
    );
    for order in [2, 4] {
        let run = Run::new(&cluster, order, 0.5);
        let tol = conservation_tolerance(order);
        let (g, sigma, tpp) = solve_tpp(&run, &cluster);
        let s = series_tpp(&run, &g, &sigma, &tpp);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("C': TPP order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
        assert!(
            dn <= tol && de <= tol,
            "TPP order {order}: {dn:.3e} {de:.3e}"
        );
        let (g, sigma, tph) = solve_tph(&run, &cluster);
        let s = series_tph(&run, &g, &sigma, &tph);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("C': TPH order {order} |dN|/N {dn:.3e} |dE|/N {de:.3e}");
        assert!(
            dn <= tol && de <= tol,
            "TPH order {order}: {dn:.3e} {de:.3e}"
        );
    }
}

/// Case E (report only): the equilibrium dimer with `U` and `V = U / 2`
/// at `mu = 1` against the exact thermal state: `N` and the interaction
/// energy per site under the Hartree-Fock theory, the second Born, GW and
/// the two ladders, on a fixed grid (the quick profile, solver order 2),
/// written to
/// `docs/acceptance/approximation-error/p7/dimer-u+v-equilibrium.txt`.
#[test]
fn e_approximation_error_tables_with_v() {
    fs::create_dir_all(ERROR_DIR).unwrap();
    let (beta, mu) = (5.0, 1.0);
    let mut text = String::from(
        "# dimer with U and V = U / 2 at mu = 1, beta = 5, order 2\n# U V mu | N: HF 2B GW TPP TPH ED | E_int per site: HF 2B GW TPP TPH ED\n",
    );
    let mut worst = 0.0f64;
    for u in [0.5, 1.0, 2.0, 3.0] {
        let v = 0.5 * u;
        let cluster = dimer(Coupling::constant(u), Some(Coupling::constant(v)), mu);
        let run = Run::with_grid(&cluster, 2, 0.5, 3, 24, beta, HSTEP);
        let (_, s_hf) = solve_hf(&run, &cluster);
        let (g, sigma, born) = solve_2b(&run, &cluster);
        let s_2b = series_2b(&run, &g, &sigma, &born);
        let (g, sigma, gw) = solve_gw(&run, &cluster);
        let s_gw = series_gw(&run, &g, &sigma, &gw);
        let (g, sigma, tpp) = solve_tpp(&run, &cluster);
        let s_tpp = series_tpp(&run, &g, &sigma, &tpp);
        let (g, sigma, tph) = solve_tph(&run, &cluster);
        let s_tph = series_tph(&run, &g, &sigma, &tph);
        let (n_ed, e_ed) = ed_dimer(u, v, mu, beta);
        let approximations: [&Solved; 5] = [&s_hf, &s_2b, &s_gw, &s_tpp, &s_tph];
        let n: Vec<f64> = approximations.iter().map(|s| s.n_m).collect();
        let e: Vec<f64> = approximations.iter().map(|s| s.epot[0] / 2.0).collect();
        worst = worst.max(n.iter().map(|x| (x - n_ed).abs()).fold(0.0, f64::max));
        text.push_str(&format!("{u} {v} {mu} "));
        for x in n.iter().chain(std::iter::once(&n_ed)) {
            text.push_str(&format!("{} ", fmt_g17(*x)));
        }
        text.push_str("| ");
        let e_ed = e_ed / 2.0;
        for x in e.iter().chain(std::iter::once(&e_ed)) {
            text.push_str(&format!("{} ", fmt_g17(*x)));
        }
        text.push('\n');
        eprintln!(
            "E: U = {u}, V = {v}, mu = {mu:.6}: N TPP {:.6} TPH {:.6} ED {n_ed:.6}; E_int/site TPP {:.6} TPH {:.6} ED {:.6}",
            n[3], n[4], e[3], e[4], e_ed
        );
    }
    fs::write(Path::new(ERROR_DIR).join("dimer-u+v-equilibrium.txt"), text).unwrap();
    eprintln!("E: worst |N_approx - N_exact| over the table {worst:.3e}");
}
