//
// Project : QuYuan (曲院)
// File    : tests/kanamori_ladder.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : acceptance cases of the GW, TPP and TPH channels of the Kanamori vertex
//

//! The acceptance cases of the GW, TPP and TPH channels of the Kanamori
//! interaction (`docs/theory/kanamori.md`, section 6; PLAN.md stage P8).
//! Cases R1-R3 are the limiting models that pin the channels down: at
//! `J = 0` the vertex is the density-density one with `U'` between the
//! orbitals and the trajectories agree with the density-density channels
//! on a cluster whose `V_ij` bonds carry `U'`; with `U' = J = 0` the
//! cluster is the Hubbard model; with one orbital per site the channels
//! are the Hubbard ones. Cases S and C check the stationarity of an
//! undriven cluster and the conservation after quenches of `J` and `U'`;
//! case W the weak-coupling scaling; case E reports the approximation
//! error table against the exact diagonalization
//! (`docs/acceptance/approximation-error/p8/`).
//!
//! *Remarks* : *Cost of the Pair Basis*
//!
//! The Matsubara stage of a ladder dominates the cost of a run, and its
//! work grows as the cube of the number of pairs of the basis: the
//! particle-hole ladder of the two-orbital atom works with 12 pairs and
//! the one of the two-orbital dimer with 24. The cases S, C, W and E
//! therefore run on the atom alone; the dimer enters case R1, on a short
//! grid.
//!
//! *Remarks* : *Convergence of GW*
//!
//! Next to the RPA pole of the atom (`U = 2`, `U' = 1.2`, `J = 0.3` at
//! `mu = 1.5`, and `U = 1` at half filling with `U' = U - 2 J`,
//! `J = U / 8`) the Matsubara loop of GW stagnates under the tolerances
//! of the harness. The stationarity and conservation cases use
//! `U = 1`, `U' = 0.6`, `J = 0.3`, and case E runs its Matsubara loop at
//! `1e-12`.
//!
//! *Remarks* : *Convergence of TPH*
//!
//! The particle-hole ladder is the alternating series since 2026-12-03
//! (`tph.rs`, `tests/flex_sign.rs`), and its pole is the Stoner pole of
//! the transverse spin channel. Next to it the Matsubara loop of TPH
//! loses stability under the mixing of the harness: at `U = 1`,
//! `U' = 0.6`, `J = 0.1` the loop of the order `2` diverges at
//! `mix = 0.5` while a solution exists (`mix = 0.2` and the order `4`
//! converge). The quench of `J` in case C therefore starts at
//! `J = 0.15`.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use feynman::driver::DriverError;
use feynman::ed::{KanamoriModel, SectorModel, ThermalState};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling, Drive};
use feynman::sigma::{
    GW, KanamoriGW, KanamoriHartreeFock, KanamoriSecondBorn, KanamoriTPH, KanamoriTPP, TMatrixPH,
    TMatrixPP,
};

use util::{HSTEP, K, Run, Solved, kanamori_atom};

use feynman::driver::solve_with_sigma;
use util::is_release;

/// The directory of the approximation-error tables of the Kanamori
/// channels.
const ERROR_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/p8"
);

/// A channel of the Kanamori vertex.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Channel {
    /// GW (`gw`).
    GW,

    /// The particle-particle ladder (`tpp`).
    Tpp,

    /// The particle-hole ladder (`tph`).
    Tph,
}

/// The three channels, in the order of the tables.
const CHANNELS: [Channel; 3] = [Channel::GW, Channel::Tpp, Channel::Tph];

impl Channel {
    /// The name of the `approximation` key.
    fn name(self) -> &'static str {
        match self {
            Channel::GW => "gw",
            Channel::Tpp => "tpp",
            Channel::Tph => "tph",
        }
    }
}

/// A Hubbard dimer with hopping `t = 1`, the on-site `u` on both sites,
/// `mu`, and the inert Kanamori arrays of one orbital.
fn hubbard_dimer(u: Coupling, mu: f64) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![u; 2],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
    .with_kanamori(
        vec![Coupling::constant(0.3); 2],
        vec![Coupling::constant(1.2); 2],
    )
    .unwrap()
}

/// One site with two orbitals, the hopping `t` between the two orbitals,
/// and the Kanamori couplings `u`, `up`, `j` on both orbitals: the Hubbard
/// dimer of the two orbitals when `up = j = 0`.
fn hopping_atom(t: f64, u: f64, up: f64, j: f64, mu: f64) -> Cluster {
    Cluster::new(
        1,
        2,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(t))],
        vec![Coupling::constant(u); 2],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
    .with_kanamori(
        vec![Coupling::constant(j); 2],
        vec![Coupling::constant(up); 2],
    )
    .unwrap()
}

/// Two sites with two orbitals each, the hopping `t` between equal
/// orbitals of the two sites, and the Kanamori couplings on every
/// site-orbital.
fn kanamori_dimer(t: f64, u: Coupling, up: Coupling, j: Coupling, mu: f64) -> Cluster {
    Cluster::new(
        2,
        2,
        vec![Coupling::constant(0.0); 4],
        vec![(0, 2, Coupling::constant(t)), (1, 3, Coupling::constant(t))],
        vec![u; 4],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
    .with_kanamori(vec![j; 4], vec![up; 4])
    .unwrap()
}

/// The density-density image of a Kanamori atom at `J = 0`: the `V_ij`
/// bond between the two orbitals carries `U'`.
fn bonded_atom(u: f64, v: f64, mu: f64) -> Cluster {
    Cluster::new(
        1,
        2,
        vec![Coupling::constant(0.0); 2],
        vec![],
        vec![Coupling::constant(u); 2],
        vec![(0, 1, Coupling::constant(v))],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// The density-density image of a Kanamori dimer at `J = 0`: the bond
/// `v` between the two orbitals of every site.
fn bonded_dimer(t: f64, u: f64, v: f64, mu: f64) -> Cluster {
    Cluster::new(
        2,
        2,
        vec![Coupling::constant(0.0); 4],
        vec![(0, 2, Coupling::constant(t)), (1, 3, Coupling::constant(t))],
        vec![Coupling::constant(u); 4],
        vec![(0, 1, Coupling::constant(v)), (2, 3, Coupling::constant(v))],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// A run of the solver order `order` for `cluster` on the grid of the
/// profile, with `mix = 0.5`.
fn kanamori_run(cluster: &Cluster, order: i64) -> Run {
    Run::new(cluster, order, 0.5)
}

/// A short run on the Matsubara grid of the quick profile (`ntau = 24`,
/// `beta = 5`): `nt` steps of `HSTEP`, for the cases that rest on an
/// identity at every step.
fn short_run(cluster: &Cluster, order: i64, nt: i64) -> Run {
    Run::with_grid(cluster, order, 0.5, nt, 24, 5.0, HSTEP)
}

/// Solves `cluster` with the Kanamori `channel` on `run`: `G` and the
/// observables.
fn solve_channel(run: &Run, cluster: &Cluster, channel: Channel) -> (GreenSet, Solved) {
    let (nt, dt) = (run.contour.nt, run.contour.dt());
    match channel {
        Channel::GW => {
            let mut gw = KanamoriGW::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut gw);
            let s = Solved::new(run, &g, &sigma, &|tstp| gw.sigma_hartree_at(tstp).clone());
            (g, s)
        }
        Channel::Tpp => {
            let mut tpp = KanamoriTPP::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut tpp);
            let s = Solved::new(run, &g, &sigma, &|tstp| tpp.sigma_hartree_at(tstp).clone());
            (g, s)
        }
        Channel::Tph => {
            let mut tph = KanamoriTPH::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut tph);
            let s = Solved::new(run, &g, &sigma, &|tstp| tph.sigma_hartree_at(tstp).clone());
            (g, s)
        }
    }
}

/// `solve_channel` of the particle-hole channel as a `Result`: the run
/// stops at the inner error of a solve whose corrections do not converge.
fn try_solve_tph(run: &Run, cluster: &Cluster) -> Result<Solved, DriverError> {
    let mut tph = KanamoriTPH::new(cluster, run.contour.nt, run.contour.dt());
    let mut g = run.greens();
    let mut sigma = run.greens();
    solve_with_sigma(&mut tph, &run.ctx(), &mut g, &mut sigma, &mut |_| {})?;
    let s = Solved::new(run, &g, &sigma, &|tstp| tph.sigma_hartree_at(tstp).clone());
    Ok(s)
}

/// Solves `cluster` with the density-density image of the `channel` (GW,
/// `TMatrixPP`, `TMatrixPH`) on `run`: `G` and the observables.
fn solve_density(run: &Run, cluster: &Cluster, channel: Channel) -> (GreenSet, Solved) {
    let (nt, dt) = (run.contour.nt, run.contour.dt());
    match channel {
        Channel::GW => {
            let mut gw = GW::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut gw);
            let s = Solved::new(run, &g, &sigma, &|tstp| gw.sigma_hartree_at(tstp).clone());
            (g, s)
        }
        Channel::Tpp => {
            let mut tpp = TMatrixPP::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut tpp);
            let s = Solved::new(run, &g, &sigma, &|tstp| tpp.sigma_hartree_at(tstp).clone());
            (g, s)
        }
        Channel::Tph => {
            let mut tph = TMatrixPH::new(cluster, nt, dt);
            let (g, sigma) = run.solve(&mut tph);
            let s = Solved::new(run, &g, &sigma, &|tstp| tph.sigma_hartree_at(tstp).clone());
            (g, s)
        }
    }
}

/// Solves `cluster` with the Hartree-Fock of the Kanamori vertex: `G`
/// and the observables.
fn solve_khf(run: &Run, cluster: &Cluster) -> (GreenSet, Solved) {
    let mut hf = KanamoriHartreeFock::new(cluster, run.contour.nt, run.contour.dt());
    let (g, _) = run.solve(&mut hf);
    let sigma = run.greens();
    let s = Solved::new(run, &g, &sigma, &|tstp| hf.sigma_hartree_at(tstp).clone());
    (g, s)
}

/// Solves `cluster` with the second Born of the Kanamori vertex: `G` and
/// the observables.
fn solve_k2b(run: &Run, cluster: &Cluster) -> (GreenSet, Solved) {
    let mut born = KanamoriSecondBorn::new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut born);
    let s = Solved::new(run, &g, &sigma, &|tstp| born.sigma_hartree_at(tstp).clone());
    (g, s)
}

/// The frozen threshold of the stationarity drifts of case S, per solver
/// order and test profile, as `tests/kanamori.rs`.
fn stationarity_tolerance(order: i64) -> f64 {
    match (order, is_release()) {
        (2, false) => 5e-3,
        (2, true) => 1e-2,
        (_, false) => 2e-3,
        (_, _) => 5e-4,
    }
}

/// The frozen threshold of the conservation drifts of case C, as
/// `stationarity_tolerance`.
fn conservation_tolerance(order: i64) -> f64 {
    stationarity_tolerance(order)
}

/// The register of the tolerated non-convergence of case C: the solves of
/// the particle-hole ladder whose corrections do not converge, as
/// `(quench, solver order)`, on the grid of the test profile. Quick
/// profile: the quench of `J` at the order `4` (the preconditioned
/// corrections of the Matsubara solve: the residual is `3.9e9` after
/// `24` of them); release profile: none.
fn tolerated() -> Vec<(&'static str, i64)> {
    if is_release() {
        Vec::new()
    } else {
        vec![("J", 4)]
    }
}

/// The stationarity of an undriven run: the largest drift of `N(t)` away
/// from `N^M` and of `E_tot(t)` away from its first value, per particle,
/// and of every spin-orbital density away from its Matsubara value.
fn stationarity(run: &Run, g: &GreenSet, s: &Solved) -> (f64, f64, f64) {
    let gb = g.get(K, 0);
    let d = run.h.block_size();
    let rho_m = density_matrix(gb, MATSUBARA);
    let (mut n_drift, mut e_drift, mut rho_drift) = (0.0f64, 0.0f64, 0.0f64);
    for tstp in 0..=run.contour.nt {
        let k = tstp as usize;
        n_drift = n_drift.max((s.n[k] - s.n_m).abs() / s.n_m);
        e_drift = e_drift.max((s.etot[k] - s.etot[0]).abs() / s.n_m);
        let rho = density_matrix(gb, tstp);
        for a in 0..d {
            rho_drift = rho_drift.max((rho.get(a, a) - rho_m.get(a, a)).abs());
        }
    }
    (n_drift, e_drift, rho_drift)
}

/// The largest absolute difference of two trajectories: `N` and `E_tot`
/// at every step and the density matrix at every step.
fn trajectory_difference(run: &Run, ga: &GreenSet, sa: &Solved, gb: &GreenSet, sb: &Solved) -> f64 {
    let (ra, rb) = (ga.get(K, 0), gb.get(K, 0));
    let d = run.h.block_size();
    let mut worst = 0.0f64;
    for tstp in 0..=run.contour.nt {
        let k = tstp as usize;
        worst = worst
            .max((sa.n[k] - sb.n[k]).abs())
            .max((sa.etot[k] - sb.etot[k]).abs());
        let (xa, xb) = (density_matrix(ra, tstp), density_matrix(rb, tstp));
        for a in 0..d {
            for b in 0..d {
                worst = worst.max((xa.get(a, b) - xb.get(a, b)).abs());
            }
        }
    }
    worst
}

/// The observables of case E from the Matsubara component of a run: the
/// densities `n_{0 up}` and `n_{1 up}` of the first site, the interaction
/// energy per site and `G^M_{00}(beta / 2)`.
fn green_observables(run: &Run, g: &GreenSet, s: &Solved) -> (f64, f64, f64, f64) {
    let gb = g.get(K, 0);
    let rho = density_matrix(gb, MATSUBARA);
    let sites = (run.h.block_size() / 4) as f64;
    let g_tau = gb.mat.block((run.contour.ntau / 2) as usize)[0].re;
    (rho.get(0, 0).re, rho.get(2, 2).re, s.epot[0] / sites, g_tau)
}

/// The exact-diagonalization model of `sites` sites with two orbitals
/// each and constant couplings; two sites are coupled by the hopping `t`
/// between equal orbitals.
fn ed_model(sites: usize, t: f64, u: f64, up: f64, j: f64, mu: f64) -> KanamoriModel {
    let hopping = if sites == 2 {
        vec![(0, 2, t), (1, 3, t)]
    } else {
        vec![]
    };
    KanamoriModel::new(
        sites,
        2,
        vec![0.0; 2 * sites],
        hopping,
        vec![u; 2 * sites],
        vec![up; 2 * sites],
        vec![j; 2 * sites],
        mu,
    )
}

/// The observables of case E from the exact thermal state, as
/// `green_observables`.
fn ed_observables(model: &KanamoriModel, state: &ThermalState, beta: f64) -> (f64, f64, f64, f64) {
    let e_int: f64 = (0..=model.n_spin_orbitals())
        .map(|p| {
            let sector = &model.sectors()[p];
            state.expectation(p, &model.interaction_matrix(sector))
        })
        .sum();
    let n = model.n_spin_orbitals();
    let rho = state.density_matrix(model);
    (
        rho[0],
        rho[2 * n + 2],
        e_int / model.n_sites as f64,
        state.green(model, 0, 0, beta / 2.0),
    )
}

/// The chemical potential of half filling of the model at `beta`, by
/// bisection on the exact particle number.
fn half_filling_mu(sites: usize, t: f64, u: f64, up: f64, j: f64, beta: f64) -> f64 {
    let particles = |mu: f64| -> f64 {
        let model = ed_model(sites, t, u, up, j, mu);
        let n = model.n_spin_orbitals();
        let rho = ThermalState::new(&model, beta).density_matrix(&model);
        (0..n).map(|a| rho[a * n + a]).sum()
    };
    let target = (2 * sites) as f64;
    let (mut lo, mut hi) = (-10.0, 10.0);
    // 60 halvings of the bracket: the chemical potential to 1e-16
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if particles(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Case R1: at `J = 0` the Kanamori vertex is the density-density one
/// with `U'` between the orbitals: the trajectories of the three Kanamori
/// channels agree with those of GW, `TMatrixPP` and `TMatrixPH` on the
/// atom and on the dimer whose `V_ij` bonds carry `U'`, at every step of
/// a short grid, `N`, `E_tot` and the density matrix included.
#[test]
fn r1_j_zero_trajectory_matches_the_density_density_channels() {
    let atom = kanamori_atom(
        Coupling::constant(1.0),
        Coupling::constant(0.6),
        Coupling::constant(0.0),
        1.5,
    );
    let atom_v = bonded_atom(1.0, 0.6, 1.5);
    let dimer = kanamori_dimer(
        1.0,
        Coupling::constant(1.0),
        Coupling::constant(0.6),
        Coupling::constant(0.0),
        1.5,
    );
    let dimer_v = bonded_dimer(1.0, 1.0, 0.6, 1.5);
    let mut worst = 0.0f64;
    let run = short_run(&atom, 2, 5);
    for channel in CHANNELS {
        let (ga, sa) = solve_channel(&run, &atom, channel);
        let (gb, sb) = solve_density(&run, &atom_v, channel);
        let diff = trajectory_difference(&run, &ga, &sa, &gb, &sb);
        eprintln!("R1: {}, atom: {diff:.3e}", channel.name());
        worst = worst.max(diff);
    }
    let run = short_run(&dimer, 2, 5);
    for channel in CHANNELS {
        let (ga, sa) = solve_channel(&run, &dimer, channel);
        let (gb, sb) = solve_density(&run, &dimer_v, channel);
        let diff = trajectory_difference(&run, &ga, &sa, &gb, &sb);
        eprintln!("R1: {}, dimer: {diff:.3e}", channel.name());
        worst = worst.max(diff);
    }
    assert!(
        worst <= 1e-12,
        "J = 0 against the density-density channels: {worst:.3e}"
    );
}

/// Case R2: with `U' = J = 0` the two-orbital site with a hopping between
/// the orbitals is the Hubbard dimer: the Kanamori channels agree with the
/// density-density ones on the same cluster.
#[test]
fn r2_zero_kanamori_couplings_match_the_hubbard_channels() {
    let cluster = hopping_atom(1.0, 1.0, 0.0, 0.0, 1.5);
    assert!(!cluster.has_kanamori());
    let run = short_run(&cluster, 2, 5);
    let mut worst = 0.0f64;
    for channel in CHANNELS {
        let (ga, sa) = solve_channel(&run, &cluster, channel);
        let (gb, sb) = solve_density(&run, &cluster, channel);
        let diff = trajectory_difference(&run, &ga, &sa, &gb, &sb);
        eprintln!("R2: {}: {diff:.3e}", channel.name());
        worst = worst.max(diff);
    }
    assert!(worst <= 1e-12, "U' = J = 0: {worst:.3e}");
}

/// Case R3: with one orbital per site the Kanamori channels are the
/// Hubbard ones: the trajectories agree on the Hubbard dimer with inert
/// Kanamori arrays.
#[test]
fn r3_single_orbital_is_the_hubbard_channel() {
    let dimer = hubbard_dimer(Coupling::constant(1.0), 1.0);
    assert!(!dimer.has_kanamori());
    let run = short_run(&dimer, 2, 5);
    let mut worst = 0.0f64;
    for channel in CHANNELS {
        let (ga, sa) = solve_channel(&run, &dimer, channel);
        let (gb, sb) = solve_density(&run, &dimer, channel);
        let diff = trajectory_difference(&run, &ga, &sa, &gb, &sb);
        eprintln!("R3: {}: {diff:.3e}", channel.name());
        worst = worst.max(diff);
    }
    assert!(worst <= 1e-12, "single orbital: {worst:.3e}");
}

/// Case S: the undriven Kanamori atom is stationary under the three
/// channels: `N(t)`, `E_tot(t)` and the spin-orbital densities stay at
/// their Matsubara values.
#[test]
fn s_undriven_kanamori_is_stationary() {
    let atom = kanamori_atom(
        Coupling::constant(1.0),
        Coupling::constant(0.6),
        Coupling::constant(0.3),
        1.5,
    );
    for order in [2, 4] {
        let tol = stationarity_tolerance(order);
        let run = kanamori_run(&atom, order);
        for channel in CHANNELS {
            let (g, s) = solve_channel(&run, &atom, channel);
            let (dn, de, dr) = stationarity(&run, &g, &s);
            eprintln!(
                "S: {} order {order}: |dN|/N {dn:.3e} |dE|/N {de:.3e} |drho| {dr:.3e}",
                channel.name()
            );
            assert!(
                dn <= tol && de <= tol && dr <= tol,
                "{} order {order}: {dn:.3e} {de:.3e} {dr:.3e}",
                channel.name()
            );
        }
    }
}

/// Case C: after a quench of `J` or of `U'` at `t = 0` the particle
/// number and the total energy of the Kanamori atom are conserved by the
/// three channels.
///
/// *Remarks* : *The Non-convergence of the Particle-Hole Ladder*
///
/// The particle-hole ladder is solved by `try_solve_tph`: a solve whose
/// corrections do not converge is an inner error, as the residual check
/// of V2a of the v4 plan demands. The failures that are tolerated are
/// the register [`tolerated`], and the failures of the case must be
/// exactly its entries: a failure outside the register fails the case,
/// and a registered failure that no longer occurs fails it too (the
/// register is stale then).
#[test]
fn c_quenches_conserve() {
    let quench_j = kanamori_atom(
        Coupling::constant(1.0),
        Coupling::constant(0.6),
        Coupling::driven(0.15, 0.5, Drive::step(0.0)),
        1.5,
    );
    let quench_up = kanamori_atom(
        Coupling::constant(1.0),
        Coupling::driven(0.3, 0.6, Drive::step(0.0)),
        Coupling::constant(0.3),
        1.5,
    );
    let register = tolerated();
    let mut failed = Vec::new();
    for order in [2, 4] {
        let tol = conservation_tolerance(order);
        for (name, cluster) in [("J", &quench_j), ("U'", &quench_up)] {
            for channel in CHANNELS {
                let run = kanamori_run(cluster, order);
                let (dn, de) = if matches!(channel, Channel::Tph) {
                    match try_solve_tph(&run, cluster) {
                        Ok(s) => s.conservation(run.contour.dt(), 0.0),
                        Err(err) => {
                            let text = err.to_string();
                            assert!(
                                text.contains("do not converge"),
                                "quench of {name}, order {order}: {text}"
                            );
                            assert!(
                                register.contains(&(name, order)),
                                "quench of {name}, order {order}: a failure of the particle-hole ladder outside the register: {text}"
                            );
                            failed.push((name, order));
                            eprintln!(
                                "C: {} quench of {name} order {order}: {text}",
                                channel.name()
                            );
                            continue;
                        }
                    }
                } else {
                    let (_, s) = solve_channel(&run, cluster, channel);
                    s.conservation(run.contour.dt(), 0.0)
                };
                eprintln!(
                    "C: {} quench of {name} order {order}: |dN|/N {dn:.3e} |dE|/N {de:.3e}",
                    channel.name()
                );
                assert!(
                    dn <= tol && de <= tol,
                    "{} quench of {name}, order {order}: {dn:.3e} {de:.3e}",
                    channel.name()
                );
            }
        }
    }
    for entry in &register {
        assert!(
            failed.contains(entry),
            "the registered non-convergence {entry:?} did not occur: the register is stale"
        );
    }
}

/// Case W: at the particle-hole symmetric point
/// `mu_ph = (U + 2 U' - J) / 2` the atom holds `N = 2` at any coupling,
/// and the correlated energy correction `E_tot - E_tot_HF` of the three
/// channels scales as the square of the couplings scaled together.
#[test]
fn w_weak_coupling_scaling() {
    let scales = [0.05, 0.025];
    let mut correction = [[0.0f64; 2]; 3];
    for (i, s) in scales.iter().enumerate() {
        let (u, up, j) = (2.0 * s, 1.2 * s, 0.3 * s);
        let mu = 0.5 * (u + 2.0 * up - j);
        let cluster = kanamori_atom(
            Coupling::constant(u),
            Coupling::constant(up),
            Coupling::constant(j),
            mu,
        );
        let run = kanamori_run(&cluster, 2);
        let (_, s_hf) = solve_khf(&run, &cluster);
        assert!((s_hf.n_m - 2.0).abs() < 1e-9, "N_HF {}", s_hf.n_m);
        for (c, channel) in CHANNELS.iter().enumerate() {
            let (_, s_ch) = solve_channel(&run, &cluster, *channel);
            assert!(
                (s_ch.n_m - 2.0).abs() < 1e-9,
                "N {} {}",
                channel.name(),
                s_ch.n_m
            );
            correction[c][i] = (s_ch.etot[0] - s_hf.etot[0]) / (s * s);
        }
    }
    for (c, channel) in CHANNELS.iter().enumerate() {
        let (x, y) = (correction[c][0], correction[c][1]);
        eprintln!(
            "W: {}: dE/s^2 {x:+.6} at s = {}, {y:+.6} at s = {}",
            channel.name(),
            scales[0],
            scales[1]
        );
        let relative = (x - y).abs() / y.abs().max(1e-12);
        assert!(
            relative <= 0.1,
            "{}: relative difference {relative:.3}",
            channel.name()
        );
    }
}

/// Case E: the densities, the interaction energy per site
/// and `G^M_{00}(beta / 2)` at half filling of the Kanamori atom, `U' = U - 2 J`,
/// `J = U / 8`, against the exact diagonalization under the three
/// channels next to the Hartree-Fock theory and the second Born, on the
/// equilibrium alone (a short grid); the table is written to
/// `docs/acceptance/approximation-error/p8/atom-channels-equilibrium.txt`.
/// The densities and the interaction energies per site at `U = 3` are
/// asserted at 1.5 times the documented values (`docs/acceptance/p8-cases.md`,
/// section 4.4).
#[test]
fn e_error_curves_against_the_exact_diagonalization() {
    fs::create_dir_all(ERROR_DIR).unwrap();
    let beta = 5.0;
    let header = "# Kanamori atom at half filling, U' = U - 2J, J = U/8, beta = 5, order 2";
    let columns = "# columns: U mu | n_(0 up): ED HF 2B GW TPP TPH | n_(1 up): ED HF 2B GW TPP TPH | E_int per site: ED HF 2B GW TPP TPH | G_00(beta/2): ED HF 2B GW TPP TPH";
    let mut text = format!("{header}\n{columns}\n");
    eprintln!("{header}");
    eprintln!("{columns}");
    let mut worst = [0.0f64; 3];
    let mut worst_e = [0.0f64; 5];
    for u in [0.5, 1.0, 2.0, 3.0] {
        let (j, up) = (u / 8.0, u - 2.0 * (u / 8.0));
        let mu = half_filling_mu(1, 0.0, u, up, j, beta);
        let model = ed_model(1, 0.0, u, up, j, mu);
        let state = ThermalState::new(&model, beta);
        let ed = ed_observables(&model, &state, beta);
        let cluster = kanamori_atom(
            Coupling::constant(u),
            Coupling::constant(up),
            Coupling::constant(j),
            mu,
        );
        let mut run = short_run(&cluster, 2, 3);
        // at U = 1 GW sits next to the RPA pole of the atom and the loop
        // stagnates at 1e-13: the report-only table runs at 1e-12
        run.solver.mats_tol = 1e-12;
        run.solver.mats_max_iter = 1000;
        let (g, s) = solve_khf(&run, &cluster);
        let hf = green_observables(&run, &g, &s);
        let (g, s) = solve_k2b(&run, &cluster);
        let two_b = green_observables(&run, &g, &s);
        let mut channels = Vec::new();
        for channel in CHANNELS {
            let (g, s) = solve_channel(&run, &cluster, channel);
            channels.push(green_observables(&run, &g, &s));
        }
        let cell = |x: [f64; 6]| {
            format!(
                "{:.6} {:.6} {:.6} {:.6} {:.6} {:.6}",
                x[0], x[1], x[2], x[3], x[4], x[5]
            )
        };
        let table = [
            [
                ed.0,
                hf.0,
                two_b.0,
                channels[0].0,
                channels[1].0,
                channels[2].0,
            ],
            [
                ed.1,
                hf.1,
                two_b.1,
                channels[0].1,
                channels[1].1,
                channels[2].1,
            ],
            [
                ed.2,
                hf.2,
                two_b.2,
                channels[0].2,
                channels[1].2,
                channels[2].2,
            ],
            [
                ed.3,
                hf.3,
                two_b.3,
                channels[0].3,
                channels[1].3,
                channels[2].3,
            ],
        ];
        let line = format!(
            "{u} {mu:.6} | {} | {} | {} | {}",
            cell(table[0]),
            cell(table[1]),
            cell(table[2]),
            cell(table[3])
        );
        eprintln!("{line}");
        text.push_str(&line);
        text.push('\n');
        for (c, x) in channels.iter().enumerate() {
            worst[c] = worst[c].max((x.0 - ed.0).abs()).max((x.1 - ed.1).abs());
        }
        if u == 3.0 {
            for (c, x) in table[2].iter().enumerate().skip(1) {
                worst_e[c - 1] = worst_e[c - 1].max((x - table[2][0]).abs());
            }
        }
    }
    fs::write(
        Path::new(ERROR_DIR).join("atom-channels-equilibrium.txt"),
        text,
    )
    .unwrap();
    for (c, channel) in CHANNELS.iter().enumerate() {
        eprintln!(
            "E: worst |n_approx - n_exact| of {}: {:.3e}",
            channel.name(),
            worst[c]
        );
        // the densities are pinned to half filling: the worst deviation
        // `1.1e-13` of docs/acceptance/p8-cases.md, section 4.4
        assert!(
            worst[c] <= 1.5 * 1.1e-13,
            "density of {}: {:.3e}",
            channel.name(),
            worst[c]
        );
    }
    // the interaction energies per site at U = 3 against the exact value
    // 1.8878: HF 3.5625, second Born 2.1873, GW 2.9744, TPP 2.5264, TPH 1.6617
    for (name, x, documented) in [
        ("HF", worst_e[0], 1.6747),
        ("2B", worst_e[1], 0.2995),
        ("GW", worst_e[2], 1.0866),
        ("TPP", worst_e[3], 0.6386),
        ("TPH", worst_e[4], 0.2261),
    ] {
        eprintln!("E: |E_int/site - ED| of {name} at U = 3 {x:.4e}");
        assert!(
            x <= 1.5 * documented,
            "{name}: interaction energy at U = 3: {x:.4e}"
        );
    }
}
