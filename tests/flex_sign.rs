//
// Project : QuYuan (曲院)
// File    : tests/flex_sign.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the sign of the third-order chains of FLEX against ED
//

//! The sign check of the two third-order chains of FLEX
//! (`docs/theory/flex.md`, reviewer point 6). On the Hubbard atom away from
//! half filling, the third-order coefficient of `G^M (tau)` of the exact
//! thermal state is compared with the self-consistent second Born, pp and
//! ph ladders at `U = u0, u0 / 2, u0 / 4, u0 / 8`, for `u0 = U0` and
//! `U0 / 2` and on the two sides of half filling (`eps = EPS` and
//! `-EPS`). Every approximation is exact through the second order, so the
//! difference `z_exact - z_2B` is the two chains, `z_2B` the insertion
//! diagrams alone, and `z_TPP - z_2B`, `z_TPH - z_2B` the chains as the
//! ladders carry them.
//!
//! *Remarks* : *Finding*
//!
//! The exact pair of chains is the *sum* of the pp and the ph chains: the
//! residual of the sum is a fraction of the pair and shrinks by about
//! `32` when the base is halved (the fifth order left by the four points),
//! while the residual of the difference stays at twice the ph chain. The
//! ladder of `tph.rs` was the all-plus one until 2026-12-03 (`T = (1 -
//! Pi V)^{-1} Pi`, the sign of the frozen contract
//! `docs/acceptance/v2-contracts.md`, section 11.1, before its
//! correction); with it the exact pair was the pp chain *minus* the ph
//! chain, which settled the sign of the particle-hole channel: the ladder
//! is the alternating one, `T = (1 + Pi V)^{-1} Pi`, as the
//! particle-particle channel.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use feynman::ed::{HubbardModel, ThermalState};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling};
use feynman::sigma::{SecondBorn, TMatrixPH, TMatrixPP};

use util::{HSTEP, K, Run};

/// The on-site energy of the atom, away from half filling.
const EPS: f64 = -0.3;

/// The inverse temperature.
const BETA: f64 = 5.0;

/// The largest coupling; four points separate the third order.
const U0: f64 = 0.2;

/// The number of Matsubara points of the runs.
const NTAU: i64 = 48;

/// The weights of `u0, u0 / 2, u0 / 4, u0 / 8` that pick the third-order
/// coefficient of a function of `U` and remove the first, second and
/// fourth orders.
const WEIGHTS: [f64; 4] = [-8.0 / 3.0, 176.0 / 3.0, -832.0 / 3.0, 1024.0 / 3.0];

/// The Hubbard atom with the on-site energy `eps` and the coupling `u`.
fn atom(eps: f64, u: f64) -> Cluster {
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

/// The exact-diagonalization model of the atom with the on-site energy
/// `eps` at the coupling `u`.
fn ed_model(eps: f64, u: f64) -> HubbardModel {
    HubbardModel::new(1, vec![eps], vec![], vec![u], 0.0)
}

/// The Matsubara component `G^M_{00} (tau_m)` of the exact thermal state
/// at the coupling `u`.
fn exact_matsubara(eps: f64, u: f64) -> Vec<f64> {
    let model = ed_model(eps, u);
    let state = ThermalState::new(&model, BETA);
    (0..=NTAU)
        .map(|m| state.green(&model, 0, 0, m as f64 * BETA / NTAU as f64))
        .collect()
}

/// The Matsubara component `G^M_{00} (tau_m)` of the self-consistent run
/// of the approximation on the atom at the coupling `u`.
fn run_matsubara(eps: f64, u: f64, solve: fn(&Run, &Cluster) -> GreenSet) -> Vec<f64> {
    let cluster = atom(eps, u);
    let run = Run::with_grid(&cluster, 4, 0.5, 4, NTAU, BETA, HSTEP);
    let g = solve(&run, &cluster);
    let gb = g.get(K, 0);
    (0..=NTAU).map(|m| gb.mat.block(m as usize)[0].re).collect()
}

/// Solves the cluster with the second Born approximation on `run`.
fn solve_born(run: &Run, cluster: &Cluster) -> GreenSet {
    let mut born = SecondBorn::new(cluster, run.contour.nt, run.contour.dt());
    run.solve(&mut born).0
}

/// Solves the cluster with the pp ladder on `run`.
fn solve_pp(run: &Run, cluster: &Cluster) -> GreenSet {
    let mut tpp = TMatrixPP::new(cluster, run.contour.nt, run.contour.dt());
    run.solve(&mut tpp).0
}

/// Solves the cluster with the ph ladder on `run`.
fn solve_ph(run: &Run, cluster: &Cluster) -> GreenSet {
    let mut tph = TMatrixPH::new(cluster, run.contour.nt, run.contour.dt());
    run.solve(&mut tph).0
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

/// The third-order coefficient of the Matsubara component of the exact
/// thermal state and of the three approximations, on the four points
/// `u0, u0 / 2, u0 / 4, u0 / 8`.
fn coefficients(eps: f64, u0: f64) -> [Vec<f64>; 4] {
    let us = [u0, u0 / 2.0, u0 / 4.0, u0 / 8.0];
    [
        third_order(us.map(|u| exact_matsubara(eps, u))),
        third_order(us.map(|u| run_matsubara(eps, u, solve_born))),
        third_order(us.map(|u| run_matsubara(eps, u, solve_pp))),
        third_order(us.map(|u| run_matsubara(eps, u, solve_ph))),
    ]
}

/// The largest absolute value over the Matsubara points.
fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0.0f64, f64::max)
}

/// The sizes at the base `u0`: the exact pair of chains, the pp chain, the
/// ph chain, and the residuals of the two sign rules (the sum and the
/// difference of the two ladders).
fn sizes(eps: f64, u0: f64) -> [f64; 5] {
    let [exact, born, pp, ph] = coefficients(eps, u0);
    let point = |f: &dyn Fn(usize) -> f64| -> Vec<f64> { (0..exact.len()).map(f).collect() };
    let pair = point(&|i| exact[i] - born[i]);
    let pp_chain = point(&|i| pp[i] - born[i]);
    let ph_chain = point(&|i| ph[i] - born[i]);
    [
        norm(&pair),
        norm(&pp_chain),
        norm(&ph_chain),
        norm(&point(&|i| pair[i] - pp_chain[i] - ph_chain[i])),
        norm(&point(&|i| pair[i] - pp_chain[i] + ph_chain[i])),
    ]
}

/// Case S: the signs of the two third-order chains on the two sides of
/// half filling at the bases `U0` and `U0 / 2`. The exact pair is the sum
/// of the pp and the ph chains: the residual of the sum is a fraction of
/// the pair and shrinks by more than twenty with the base halved, the
/// residual of the difference stays at the size of the pair.
#[test]
fn third_order_chains_match_the_exact_atom() {
    for eps in [EPS, -EPS] {
        let [pair, pp_chain, ph_chain, sum, difference] = sizes(eps, U0);
        let [pair_half, _, _, sum_half, difference_half] = sizes(eps, U0 / 2.0);
        eprintln!(
            "S: eps {eps}, u0 {U0}: |z_exact - z_2B| {pair:.6e}, pp chain {pp_chain:.6e}, ph chain {ph_chain:.6e}"
        );
        eprintln!(
            "S: eps {eps}, u0 {U0}: |pair - pp - ph| {sum:.6e}, |pair - pp + ph| {difference:.6e}"
        );
        eprintln!(
            "S: eps {eps}, u0 {}: |z_exact - z_2B| {pair_half:.6e}",
            U0 / 2.0
        );
        eprintln!(
            "S: eps {eps}, u0 {}: |pair - pp - ph| {sum_half:.6e}, |pair - pp + ph| {difference_half:.6e}",
            U0 / 2.0
        );
        assert!(
            pp_chain >= 0.5 * pair && ph_chain >= 0.5 * pair,
            "the chains vanish"
        );
        assert!(
            sum <= 0.3 * pair,
            "eps {eps}, u0 {U0}: |pair - pp - ph| {sum:.3e}"
        );
        assert!(
            sum_half <= 0.15 * pair_half,
            "eps {eps}, u0 {}: |pair - pp - ph| {sum_half:.3e}",
            U0 / 2.0
        );
        assert!(
            difference >= pair,
            "eps {eps}, u0 {U0}: |pair - pp + ph| {difference:.3e}"
        );
        assert!(
            difference_half >= pair_half,
            "eps {eps}, u0 {}: |pair - pp + ph| {difference_half:.3e}",
            U0 / 2.0
        );
        assert!(
            sum / sum_half >= 20.0,
            "eps {eps}: the residual does not shrink: {}",
            sum / sum_half
        );
    }
}
