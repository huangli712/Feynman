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
//! of a quench with both couplings, `tests/golden/p7-2v-chain-quench.txt`
//! (and `-release.txt`), written by `write_golden_with_v` (ignored). The
//! ladders of P6 with the
//! pair basis of `docs/theory/vertex.md`, section 5 (`TMatrixPP`,
//! `TMatrixPH`), run the same stationarity and conservation cases with
//! `V`: the conservation of the particle-hole ladder in the pure-`V`
//! quench is the gate of its acceptance, and case E tabulates the
//! equilibrium dimer with `U` and `V` against the exact thermal state
//! (`docs/acceptance/approximation-error/p7/`). Cases X and X-K (V16 (c) of
//! the v5 plan) measure the weak-coupling exponent of the five
//! approximations with the bond against the exact evolution, on the cluster
//! and in momentum space.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;

use kadanoffbaym::complex::Complex;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::io::fmt_g17;
use kadanoffbaym::observables::density_matrix;

use feynman::ed::{HubbardModel, KanamoriModel, RealTimeEvolution, SectorModel, ThermalState};
use feynman::greens::{GreenSet, KPointIdx};
use feynman::model::{Cluster, Coupling, Drive, Lattice};
use feynman::output::write_table;
use feynman::sigma::{
    GW, HartreeFock, KPointGW, KPointHartreeFock, KPointSecondBorn, KPointTPH, KPointTPP,
    SecondBorn, TMatrixPH, TMatrixPP,
};

use util::{
    HSTEP, K, LatticeRun, Run, Solved, ZeroSelfEnergy, fourier_to_cluster, golden_path, is_release,
    ring_with_bonds,
};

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
fn golden_difference(path: &Path, rows: &[Vec<f64>]) -> f64 {
    let text = fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("the golden standard {} is missing: {e}", path.display()));
    let expected: Vec<Vec<f64>> = text
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), expected.len(), "{}", path.display());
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
    let cluster = dimer(Coupling::driven(0.0, 2.0, Drive::step(0.0)), None, 1.0);
    let run = Run::new(&cluster, 4, 0.5);
    let (g, sigma, born) = solve_2b(&run, &cluster);
    let s = series_2b(&run, &g, &sigma, &born);
    let worst = golden_difference(
        &golden_path("p3-2b-chain-quench"),
        &golden_rows(&run, &g, &s),
    );
    eprintln!("R0: golden standard of P3 through the vertex: {worst:.3e}");
    assert!(worst <= 1e-12, "P3 golden: {worst:.3e}");
    let (g, sigma, gw) = solve_gw(&run, &cluster);
    let s = series_gw(&run, &g, &sigma, &gw);
    let worst = golden_difference(
        &golden_path("p5-gw-chain-quench"),
        &golden_rows(&run, &g, &s),
    );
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

/// The approximations of the weak-coupling cases with the bond.
#[derive(Clone, Copy)]
enum Bonded {
    /// The Hartree-Fock theory.
    Hf,

    /// The second Born approximation.
    Born,

    /// GW.
    Gw,

    /// The particle-particle ladder.
    Tpp,

    /// The particle-hole ladder.
    Tph,
}

impl Bonded {
    /// The name in the tables.
    fn name(self) -> &'static str {
        match self {
            Bonded::Hf => "hf",
            Bonded::Born => "2b",
            Bonded::Gw => "gw",
            Bonded::Tpp => "tpp",
            Bonded::Tph => "tph",
        }
    }

    /// The range of the weak-coupling exponent of a one-body observable
    /// that the case asserts, `None` where the exponent is recorded alone.
    /// The error of the Hartree-Fock density starts at the second order of
    /// the couplings, the one of the second Born and of the particle-particle
    /// ladder at the third order (`docs/theory/vertex.md`, section 5: at
    /// order `V^2` the particle-particle self-energy carries the direct and
    /// the exchange term of the second Born); GW and the particle-hole
    /// ladder close the direct term alone with a bond, so their error starts
    /// at the second order and is recorded.
    fn asserted_range(self) -> Option<std::ops::RangeInclusive<f64>> {
        match self {
            Bonded::Hf => Some(1.7..=2.6),
            Bonded::Born | Bonded::Tpp => Some(2.7..=3.6),
            Bonded::Gw | Bonded::Tph => None,
        }
    }
}

/// The couplings `lambda` of the weak-coupling cases with the bond.
const LAMBDAS: [f64; 3] = [0.5, 0.25, 0.125];

/// The asymmetric dimer with the bond `v` between the sites: hopping `1`,
/// the on-site energies `- 0.4` and `0.6`, `mu = 0.1`.
fn asymmetric_bonded_dimer(u: Coupling, v: Coupling) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(-0.4), Coupling::constant(0.6)],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![u; 2],
        vec![(0, 1, v)],
        Coupling::constant(0.1),
    )
    .unwrap()
}

/// The exact evolution of the asymmetric dimer after the quench
/// `(U, V): (0, 0) -> (u, v)` at `t = 0` at `beta`: the quenched model and
/// the evolution of the free thermal state.
fn bonded_evolution(u: f64, v: f64, beta: f64) -> (HubbardModel, RealTimeEvolution) {
    let sites = vec![-0.4, 0.6];
    let hopping = vec![(0, 1, 1.0)];
    let model0 = HubbardModel::new(2, sites.clone(), hopping.clone(), vec![0.0; 2], 0.1);
    let model1 = HubbardModel::new(2, sites, hopping, vec![u; 2], 0.1).with_v(vec![(0, 1, v)]);
    let evolution = RealTimeEvolution::new(&model0, &model1, beta);
    (model1, evolution)
}

/// The exact evolution of the ring of four sites (hopping `- 1`, `mu = 1`)
/// with the nearest-neighbour bond after the quench
/// `(U, V): (0, 0) -> (u, v)` at `t = 0` at `beta`: the quenched model and
/// the evolution of the free thermal state.
fn ring_bonded_evolution(u: f64, v: f64, beta: f64) -> (HubbardModel, RealTimeEvolution) {
    let mut hopping = Vec::new();
    let mut bonds = Vec::new();
    for i in 0..3 {
        hopping.push((i, i + 1, -1.0));
        bonds.push((i, i + 1, v));
    }
    hopping.push((0, 3, -1.0));
    bonds.push((0, 3, v));
    let model0 = HubbardModel::new(4, vec![0.0; 4], hopping.clone(), vec![0.0; 4], 1.0);
    let model1 = HubbardModel::new(4, vec![0.0; 4], hopping, vec![u; 4], 1.0).with_v(bonds);
    let evolution = RealTimeEvolution::new(&model0, &model1, beta);
    (model1, evolution)
}

/// The times `t = 0 .. nt hstep` of the steps `0..=nt`.
fn times(nt: i64) -> Vec<f64> {
    (0..=nt).map(|tstp| tstp as f64 * HSTEP).collect()
}

/// The exact site densities `n_i` of the evolution at the steps `0..=nt`:
/// `exact[tstp][i]`, the spin sum.
fn exact_site_densities(
    evolution: &RealTimeEvolution,
    model: &HubbardModel,
    nt: i64,
) -> Vec<Vec<f64>> {
    let d = model.n_spin_orbitals();
    evolution
        .density_matrix_values(model, &times(nt))
        .iter()
        .map(|rho| {
            (0..model.n_sites)
                .map(|i| {
                    (0..2)
                        .map(|sigma| rho[(2 * i + sigma) * d + 2 * i + sigma].re)
                        .sum()
                })
                .collect()
        })
        .collect()
}

/// The exact momentum distribution `n_k` of the evolution of the ring at
/// the steps `0..=nt`: `exact[tstp][k]`, the spin sum,
/// `n_k = sum_{i j} e^{i k (R_i - R_j)} < c^dag_i c_j > / N` at the phases
/// `ks` of `Lattice::k_point`.
fn exact_momentum_distribution(
    evolution: &RealTimeEvolution,
    model: &HubbardModel,
    ks: &[f64],
    nt: i64,
) -> Vec<Vec<f64>> {
    let n = model.n_sites;
    let d = model.n_spin_orbitals();
    evolution
        .density_matrix_values(model, &times(nt))
        .iter()
        .map(|rho| {
            ks.iter()
                .map(|&k| {
                    (0..n)
                        .map(|i| {
                            (0..n)
                                .map(|j| {
                                    let phase = k * (i as f64 - j as f64);
                                    (0..2)
                                        .map(|sigma| {
                                            // < c^dag_i c_j > is rho_{j i}
                                            let x = rho[(2 * j + sigma) * d + 2 * i + sigma];
                                            x.re * phase.cos() - x.im * phase.sin()
                                        })
                                        .sum::<f64>()
                                })
                                .sum::<f64>()
                        })
                        .sum::<f64>()
                        / n as f64
                })
                .collect()
        })
        .collect()
}

/// Solves the cluster with the approximation `approx` on `run`: `G`.
fn solve_bonded(run: &Run, cluster: &Cluster, approx: Bonded) -> GreenSet {
    match approx {
        Bonded::Hf => solve_hf(run, cluster).0,
        Bonded::Born => solve_2b(run, cluster).0,
        Bonded::Gw => solve_gw(run, cluster).0,
        Bonded::Tpp => solve_tpp(run, cluster).0,
        Bonded::Tph => solve_tph(run, cluster).0,
    }
}

/// Solves the lattice with the approximation `approx` on `run`: `G`.
fn solve_bonded_lattice(run: &LatticeRun, lattice: &Lattice, approx: Bonded) -> GreenSet {
    let nt = run.contour.nt;
    match approx {
        Bonded::Hf => run.solve(&mut KPointHartreeFock::new(lattice, nt)).0,
        Bonded::Born => run.solve(&mut KPointSecondBorn::new(lattice, nt, HSTEP)).0,
        Bonded::Gw => run.solve(&mut KPointGW::new(lattice, nt, HSTEP)).0,
        Bonded::Tpp => run.solve(&mut KPointTPP::new(lattice, nt, HSTEP)).0,
        Bonded::Tph => run.solve(&mut KPointTPH::new(lattice, nt, HSTEP)).0,
    }
}

/// The site densities of the asymmetric dimer with the bond after the
/// quench `(U, V): (0, 0) -> (u, v)` at `t = 0` under the approximation
/// `approx`: the largest error over the sites and the steps against the
/// exact densities `exact`, on the fixed grid of the weak-coupling cases of
/// `tests/toa.rs` (the quick grid, solver order 4).
fn bonded_density_error(u: f64, v: f64, exact: &[Vec<f64>], approx: Bonded) -> f64 {
    let cluster = asymmetric_bonded_dimer(
        Coupling::driven(0.0, u, Drive::step(0.0)),
        Coupling::driven(0.0, v, Drive::step(0.0)),
    );
    let run = Run::with_grid(&cluster, 4, 0.5, 20, 24, 5.0, HSTEP);
    let g = solve_bonded(&run, &cluster, approx);
    (0..=run.contour.nt)
        .map(|tstp| {
            (0..2)
                .map(|i| {
                    let found: f64 = (0..2).map(|sigma| site_density(&g, tstp, i, sigma)).sum();
                    (found - exact[tstp as usize][i]).abs()
                })
                .fold(0.0, f64::max)
        })
        .fold(0.0, f64::max)
}

/// The momentum distribution `n_k (t)` of the ring of four sites with the
/// bond in momentum space after the quench `(U, V): (0, 0) -> (u, v)` at
/// `t = 0` under the approximation `approx`: the largest error over the k
/// points and the steps against the exact distribution `exact`, on the
/// fixed grid of `bonded_density_error`. The site densities are no
/// observable of the ring: the state and the quench are translation
/// invariant, so a site density is the filling at every time.
fn ring_bonded_momentum_error(u: f64, v: f64, exact: &[Vec<f64>], approx: Bonded) -> f64 {
    let lattice = ring_with_bonds(
        4,
        -1.0,
        Coupling::driven(0.0, u, Drive::step(0.0)),
        Coupling::driven(0.0, v, Drive::step(0.0)),
        1.0,
    );
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, 20, 24, 5.0, HSTEP);
    let g = solve_bonded_lattice(&run, &lattice, approx);
    (0..=run.contour.nt)
        .map(|tstp| {
            (0..lattice.nk())
                .map(|k| {
                    // the block of a k point and a spin is `1 x 1`
                    let found: f64 = (0..2)
                        .map(|spin| density_matrix(g.get(KPointIdx(k), spin), tstp).get(0, 0).re)
                        .sum();
                    (found - exact[tstp as usize][k]).abs()
                })
                .fold(0.0, f64::max)
        })
        .fold(0.0, f64::max)
}

/// The errors at `lambda = 1 / 2, 1 / 4, 1 / 8` of `(U, V) = (1, 0.5)` and
/// the local exponents `log2 ( e (lambda) / e (lambda / 2) )` of the five
/// approximations for the measure `measure` (`(u, v, exact, approx)`): the
/// exact observable at every step is taken from the evolution
/// `evolution` `(u, v)` by `exact_of`; printed, and asserted for the
/// approximations of `asserted_range`.
fn exponents_with_v(
    case: &str,
    measure: impl Fn(f64, f64, &[Vec<f64>], Bonded) -> f64,
    evolution: impl Fn(f64, f64) -> (HubbardModel, RealTimeEvolution),
    exact_of: impl Fn(&HubbardModel, &RealTimeEvolution) -> Vec<Vec<f64>>,
) {
    let (u0, v0) = (1.0, 0.5);
    let mut exact = Vec::new();
    for lambda in LAMBDAS {
        let (model, evolution) = evolution(lambda * u0, lambda * v0);
        exact.push(exact_of(&model, &evolution));
    }
    for approx in [
        Bonded::Hf,
        Bonded::Born,
        Bonded::Gw,
        Bonded::Tpp,
        Bonded::Tph,
    ] {
        let mut error = [0.0f64; 3];
        for (k, lambda) in LAMBDAS.into_iter().enumerate() {
            error[k] = measure(lambda * u0, lambda * v0, &exact[k], approx);
            eprintln!(
                "X{case}: {}, lambda = {lambda}: error {:.6e}",
                approx.name(),
                error[k]
            );
        }
        for k in 1..3 {
            let x = (error[k - 1] / error[k]).log2();
            eprintln!(
                "X{case}: {}, lambda = {}: exponent {x:.4}",
                approx.name(),
                LAMBDAS[k]
            );
            if let Some(limit) = approx.asserted_range() {
                assert!(
                    limit.contains(&x),
                    "X{case}: lambda = {}, {}: exponent {x:.4}",
                    LAMBDAS[k],
                    approx.name()
                );
            }
        }
    }
}

/// Case X (V16 (c) of the v5 plan): the weak-coupling exponent with the
/// bond on the cluster. The exact reference with a bond,
/// `HubbardModel::with_v`, enters an integration test here for the first
/// time and is checked once against the Kanamori image of `ed_dimer`
/// (`U' = V`, `J = 0`) on the equilibrium site densities. The site densities
/// of the asymmetric dimer after the quench
/// `(U, V): (0, 0) -> lambda (1, 0.5)` at `lambda = 1 / 2, 1 / 4, 1 / 8`
/// against the exact evolution: the error of the Hartree-Fock theory starts
/// at the second order (the exponent near 2), the one of the second Born and
/// of the particle-particle ladder at the third order (near 3); the
/// exponents of GW and of the particle-hole ladder, near 2, are recorded.
#[test]
fn x_weak_coupling_exponent_with_v() {
    let (u, v, mu, beta) = (1.0, 0.5, 0.1, 5.0);
    let model = HubbardModel::new(2, vec![-0.4, 0.6], vec![(0, 1, 1.0)], vec![u; 2], mu)
        .with_v(vec![(0, 1, v)]);
    let state = ThermalState::new(&model, beta);
    let image = KanamoriModel::new(
        1,
        2,
        vec![-0.4, 0.6],
        vec![(0, 1, 1.0)],
        vec![u; 2],
        vec![v; 2],
        vec![0.0; 2],
        mu,
    );
    let rho = ThermalState::new(&image, beta).density_matrix(&image);
    for i in 0..2 {
        let found: f64 = (0..2).map(|sigma| state.density(&model, i, sigma)).sum();
        // the site `i` is the orbital `i` of the image: the spin-orbital
        // `(m, sigma)` sits at `2 m + sigma`
        let exact = rho[4 * (2 * i) + 2 * i] + rho[4 * (2 * i + 1) + 2 * i + 1];
        assert!(
            (found - exact).abs() <= 1e-12,
            "X: site {i}: {found:.12} against the Kanamori image {exact:.12}"
        );
    }
    exponents_with_v(
        "",
        bonded_density_error,
        |u, v| bonded_evolution(u, v, beta),
        |model, evolution| exact_site_densities(evolution, model, 20),
    );
}

/// Case X-K (V16 (c) of the v5 plan): case X in momentum space, the ring
/// of four sites with the nearest-neighbour bond under the momentum-space
/// Hartree-Fock theory, second Born, GW and the two ladders of the pair
/// basis (`docs/theory/kpoint_ladder.md`, section 6), against the exact
/// evolution of `HubbardModel::new(4, ..).with_v(..)`: the momentum
/// distribution `n_k (t)`, with the same expectations as case X.
#[test]
fn x_weak_coupling_exponent_with_v_in_momentum_space() {
    let lattice = ring_with_bonds(
        4,
        -1.0,
        Coupling::constant(0.0),
        Coupling::constant(0.0),
        1.0,
    );
    let ks: Vec<f64> = (0..lattice.nk())
        .map(|k| lattice.k_point(KPointIdx(k))[0])
        .collect();
    exponents_with_v(
        "-K",
        ring_bonded_momentum_error,
        |u, v| ring_bonded_evolution(u, v, 5.0),
        |model, evolution| exact_momentum_distribution(evolution, model, &ks, 20),
    );
}

/// Case G: the golden standard of the active test profile, the dimer quench
/// `U: 0 -> 0.5`, `V: 0 -> 0.5` at `mu = 1` with the second Born, is
/// reproduced.
#[test]
fn g_golden_with_v() {
    let cluster = quench(0.5, 0.5, 1.0);
    let run = Run::new(&cluster, 4, 0.5);
    let (g, sigma, born) = solve_2b(&run, &cluster);
    let s = series_2b(&run, &g, &sigma, &born);
    let worst = golden_difference(
        &golden_path("p7-2v-chain-quench"),
        &golden_rows(&run, &g, &s),
    );
    eprintln!("G: golden standard with V reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the active test profile (ignored; the file is
/// updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_with_v() {
    let cluster = quench(0.5, 0.5, 1.0);
    let run = Run::new(&cluster, 4, 0.5);
    let (g, sigma, born) = solve_2b(&run, &cluster);
    let s = series_2b(&run, &g, &sigma, &born);
    let path = golden_path("p7-2v-chain-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_00", "gless_00"],
        &golden_rows(&run, &g, &s),
    )
    .unwrap();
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

/// Case E: the equilibrium dimer with `U` and `V = U / 2`
/// at `mu = 1` against the exact thermal state: `N` and the interaction
/// energy per site under the Hartree-Fock theory, the second Born, GW and
/// the two ladders, on a fixed grid (the quick profile, solver order 2),
/// written to
/// `docs/acceptance/approximation-error/p7/dimer-u+v-equilibrium.txt`. The
/// largest errors of `N` and of the interaction energy per site are asserted
/// at 1.5 times the documented values (`docs/acceptance/p7-cases.md`,
/// section 2.1: the Hartree-Fock theory at `U = 3`).
#[test]
fn e_approximation_error_tables_with_v() {
    fs::create_dir_all(ERROR_DIR).unwrap();
    let (beta, mu) = (5.0, 1.0);
    let mut text = String::from(
        "# dimer with U and V = U / 2 at mu = 1, beta = 5, order 2\n# U V mu | N: HF 2B GW TPP TPH ED | E_int per site: HF 2B GW TPP TPH ED\n",
    );
    let (mut worst, mut worst_e) = (0.0f64, 0.0f64);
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
        worst_e = worst_e.max(e.iter().map(|x| (x - e_ed).abs()).fold(0.0, f64::max));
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
    eprintln!("E: worst |E_int/site approx - exact| over the table {worst_e:.3e}");
    // the documented values: `0.3343` (`N`, HF at `U = 3`: 1.55523 against
    // 1.22091) and `0.4610` (`E_int / site`, HF at `U = 3`)
    assert!(worst <= 1.5 * 0.3343, "particle number: {worst:.3e}");
    assert!(
        worst_e <= 1.5 * 0.4610,
        "interaction energy per site: {worst_e:.3e}"
    );
}
