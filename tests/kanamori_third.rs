//
// Project : QuYuan (曲院)
// File    : tests/kanamori_third.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : acceptance cases of the third-order approximations of the Kanamori vertex
//

//! The acceptance cases of the third-order approximations of the
//! antisymmetrized Kanamori vertex (`docs/theory/kanamori-third-order.md`):
//! `KanamoriToa` and `KanamoriFlex`, the keys `toa` and `flex` of
//! `[kanamori]`, and the particle-hole ladder of the full kernel, the key
//! `tph-full` (V10a of the v4 plan). The model is the two-orbital atom with the hopping `T`
//! between the orbitals, away from half filling (`mu = MU`, about `2.1`
//! electrons of four spin-orbitals), and the reference is its exact
//! thermal state (`ED`), at the coupling scales `l0, l0 / 2, l0 / 4,
//! l0 / 8` of `(U, U', J) = l (U0, U', J)`.
//!
//! *Remarks* : *Cases*
//!
//! Case K1 measures the second-order content of the four chains against
//! the second Born; case T1 the third-order error of the two
//! approximations against ED on three sets of couplings (the Kanamori
//! ratios, the density-density vertex at `J = 0` and the on-site `U`
//! alone); case T2 the reduction to the Hubbard approximations at
//! `U' = J = 0`; case C the conservation after a quench of `U`; case K2
//! the full particle-hole ladder against the Hubbard TPH at `U' = J = 0`
//! in the ratio form of K1: the ladder plus the second Born (V10a); case
//! G its golden standard.
//!
//! *Remarks* : *Cost*
//!
//! Every table of case K1 and T1 runs the self-consistent Matsubara loop
//! at four couplings on a grid of `48` Matsubara points. Case T1 is split
//! into tests of at most two tables per approximation: the longest one, the
//! contraction of the FLEX residual, takes about `50 s`; the suite takes
//! about a minute when the tests run in parallel.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::MATSUBARA;

use feynman::ed::{HubbardModel, KanamoriModel, ThermalState};
use feynman::greens::GreenSet;
use kadanoffbaym::observables::density_matrix;

use feynman::model::{Cluster, Coupling, Drive};
use feynman::sigma::{
    Chain, Flex, HartreeFock, KanamoriFlex, KanamoriHartreeFock, KanamoriSecondBorn,
    KanamoriTPHFull, KanamoriTPP, KanamoriToa, KanamoriTruncated, SecondBorn, SelfEnergy,
    TMatrixPH, Toa,
};

use feynman::output::write_table;

use util::{HSTEP, K, Run, Solved};

use util::golden_path;
use util::is_release;

/// The hopping between the two orbitals of the atom.
const T: f64 = 0.5;

/// The chemical potential.
const MU: f64 = 0.5;

/// The hopping of the Hubbard dimer of case T2.
const TD: f64 = 1.0;

/// The chemical potential of the Hubbard dimer of case T2.
const MUD: f64 = 0.5;

/// The inverse temperature.
const BETA: f64 = 5.0;

/// The base of the couplings.
const U0: f64 = 0.2;

/// The number of Matsubara points of the runs of cases K1, T1 and T2.
const NTAU: i64 = 48;

/// The weights of `l0, l0 / 2, l0 / 4, l0 / 8` that pick the third-order
/// coefficient of a function of `l` vanishing at `l = 0` and remove the
/// first, second and fourth orders.
const WEIGHTS: [f64; 4] = [-8.0 / 3.0, 176.0 / 3.0, -832.0 / 3.0, 1024.0 / 3.0];

/// The weights of `l0 / 4, l0 / 2, l0` that pick the second-order
/// coefficient of a difference of two approximations, which vanishes at
/// `l = 0`, and remove the third and fourth orders.
const WEIGHTS2: [f64; 3] = [-32.0, 20.0, -2.0];

/// The Matsubara elements `(a, b)` of the atom that are compared.
const ELEMENTS: [(usize, usize); 3] = [(0, 0), (0, 2), (0, 1)];

/// The Matsubara elements `(a, b)` of the Hubbard dimer that are compared.
const ELEMENTS_D: [(usize, usize); 2] = [(0, 0), (0, 1)];

/// A set of couplings: the ratios `U' / U` and `J / U`.
#[derive(Clone, Copy)]
struct Set {
    /// The name.
    name: &'static str,

    /// The ratio `U' / U`.
    up: f64,

    /// The ratio `J / U`.
    j: f64,
}

/// The Kanamori ratios of cases K1 and T1 and of the examples.
const KANAMORI: Set = Set {
    name: "U' = 0.6 U, J = 0.3 U",
    up: 0.6,
    j: 0.3,
};

/// The three sets of case T1: the Kanamori ratios, the density-density
/// vertex and the on-site `U` alone.
const SETS: [Set; 3] = [
    KANAMORI,
    Set {
        name: "U' = 0.6 U, J = 0",
        up: 0.6,
        j: 0.0,
    },
    Set {
        name: "U' = J = 0",
        up: 0.0,
        j: 0.0,
    },
];

/// The couplings of the set at the scale `l`.
fn couplings(set: &Set, l: f64) -> (f64, f64, f64) {
    (l * U0, l * set.up * U0, l * set.j * U0)
}

/// The two-orbital atom with the hopping `T` and the couplings
/// `(u, up, j)` on both orbitals.
fn atom(u: Coupling, up: Coupling, j: Coupling) -> Cluster {
    Cluster::new(
        1,
        2,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(T))],
        vec![u; 2],
        vec![],
        Coupling::constant(MU),
    )
    .unwrap()
    .with_kanamori(vec![j; 2], vec![up; 2])
    .unwrap()
}

/// The exact-diagonalization model of the atom at constant couplings.
fn ed_model(u: f64, up: f64, j: f64) -> KanamoriModel {
    KanamoriModel::new(
        1,
        2,
        vec![0.0; 2],
        vec![(0, 1, T)],
        vec![u; 2],
        vec![up; 2],
        vec![j; 2],
        MU,
    )
}

/// The Hubbard dimer with the hopping `TD` and the on-site `u`, with the
/// inert Kanamori arrays of one orbital.
fn dimer(u: f64) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(TD))],
        vec![Coupling::constant(u); 2],
        vec![],
        Coupling::constant(MUD),
    )
    .unwrap()
    .with_kanamori(
        vec![Coupling::constant(0.0); 2],
        vec![Coupling::constant(0.0); 2],
    )
    .unwrap()
}

/// The exact-diagonalization model of the Hubbard dimer.
fn ed_dimer(u: f64) -> HubbardModel {
    HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, TD)], vec![u; 2], MUD)
}

/// The Matsubara elements `G^M_{a b} (tau_m)` at every Matsubara point,
/// from `green(a, b, tau)`.
fn elements(list: &[(usize, usize)], green: &dyn Fn(usize, usize, f64) -> f64) -> Vec<f64> {
    let mut out = Vec::new();
    for &(a, b) in list {
        for m in 0..=NTAU {
            out.push(green(a, b, m as f64 * BETA / NTAU as f64));
        }
    }
    out
}

/// The Matsubara elements of the exact thermal state of the atom.
fn exact_atom(u: f64, up: f64, j: f64) -> Vec<f64> {
    let model = ed_model(u, up, j);
    let state = ThermalState::new(&model, BETA);
    elements(&ELEMENTS, &|a, b, tau| state.green(&model, a, b, tau))
}

/// The Matsubara elements of the exact thermal state of the Hubbard dimer.
fn exact_dimer(u: f64) -> Vec<f64> {
    let model = ed_dimer(u);
    let state = ThermalState::new(&model, BETA);
    elements(&ELEMENTS_D, &|a, b, tau| state.green(&model, a, b, tau))
}

/// The Matsubara elements of the block of `g`.
fn block_elements(d: usize, list: &[(usize, usize)], g: &GreenSet) -> Vec<f64> {
    let gb = g.get(K, 0);
    let mut out = Vec::new();
    for &(a, b) in list {
        for m in 0..=NTAU {
            out.push(gb.mat.block(m as usize)[a * d + b].re);
        }
    }
    out
}

/// The approximations of cases K1 and T1.
#[derive(Clone, Copy)]
enum Approx {
    /// The Hartree-Fock theory.
    Hartree,

    /// The second Born approximation.
    Born,

    /// The full pp ladder.
    Tpp,

    /// The full ph ladder with the antisymmetrized kernel.
    TphFull,

    /// The pp chain.
    Pair,

    /// The ph chain.
    Hole,

    /// TOA with the weight of the second Born entry.
    Toa(f64),

    /// FLEX.
    Flex,
}

impl Approx {
    /// The name.
    fn name(self) -> String {
        match self {
            Approx::Hartree => "HF".to_string(),
            Approx::Born => "2B".to_string(),
            Approx::Tpp => "TPP".to_string(),
            Approx::TphFull => "TPHf".to_string(),
            Approx::Pair => "Lpp".to_string(),
            Approx::Hole => "Lph".to_string(),
            Approx::Toa(w) => format!("TOA w={w}"),
            Approx::Flex => "FLEX".to_string(),
        }
    }

    /// Solves the approximation on `run`: `G`.
    fn solve(self, run: &Run, cluster: &Cluster) -> GreenSet {
        let (nt, dt) = (run.contour.nt, run.contour.dt());
        match self {
            Approx::Hartree => run.solve(&mut KanamoriHartreeFock::new(cluster, nt, dt)).0,
            Approx::Born => run.solve(&mut KanamoriSecondBorn::new(cluster, nt, dt)).0,
            Approx::Tpp => run.solve(&mut KanamoriTPP::new(cluster, nt, dt)).0,
            Approx::TphFull => run.solve(&mut KanamoriTPHFull::new(cluster, nt, dt)).0,
            Approx::Pair => {
                run.solve(&mut KanamoriTruncated::new(cluster, nt, dt, Chain::Pair))
                    .0
            }
            Approx::Hole => {
                run.solve(&mut KanamoriTruncated::new(cluster, nt, dt, Chain::Hole))
                    .0
            }
            Approx::Toa(w) => {
                run.solve(&mut KanamoriToa::with_weight(cluster, nt, dt, w))
                    .0
            }
            Approx::Flex => run.solve(&mut KanamoriFlex::new(cluster, nt, dt)).0,
        }
    }
}

/// A weak-coupling grid: the solver order `4`, `mix = 0.5`, `nt = 4` and
/// `NTAU` Matsubara points.
fn weak_run(cluster: &Cluster) -> Run {
    Run::with_grid(cluster, 4, 0.5, 4, NTAU, BETA, HSTEP)
}

/// The Matsubara elements of the self-consistent run of `a` on the atom.
fn run_atom(a: Approx, u: f64, up: f64, j: f64) -> Vec<f64> {
    let cluster = atom(
        Coupling::constant(u),
        Coupling::constant(up),
        Coupling::constant(j),
    );
    block_elements(4, &ELEMENTS, &a.solve(&weak_run(&cluster), &cluster))
}

/// The elements of the exact atom and of the approximations at the `n`
/// scales `l0 / 2^i` of the set.
fn tables(set: &Set, l0: f64, n: usize, approxs: &[Approx]) -> Vec<Vec<Vec<f64>>> {
    let mut out = vec![Vec::new(); approxs.len() + 1];
    for i in 0..n {
        let (u, up, j) = couplings(set, l0 / 2f64.powi(i as i32));
        out[0].push(exact_atom(u, up, j));
        for (k, a) in approxs.iter().enumerate() {
            out[k + 1].push(run_atom(*a, u, up, j));
        }
    }
    out
}

/// The difference of two vectors.
fn difference(x: &[f64], y: &[f64]) -> Vec<f64> {
    x.iter().zip(y).map(|(a, b)| a - b).collect()
}

/// The third-order coefficient of a table of four points, the free point
/// removed.
fn third_order(t: &[Vec<f64>], free: &[f64]) -> Vec<f64> {
    (0..free.len())
        .map(|i| {
            t.iter()
                .zip(WEIGHTS)
                .map(|(x, w)| w * (x[i] - free[i]))
                .sum()
        })
        .collect()
}

/// The second-order coefficient of the difference of two tables of three
/// points `l0 / 4, l0 / 2, l0`.
fn second_order(x: &[Vec<f64>], y: &[Vec<f64>]) -> Vec<f64> {
    (0..x[0].len())
        .map(|i| {
            WEIGHTS2
                .iter()
                .enumerate()
                .map(|(k, w)| w * (x[2 - k][i] - y[2 - k][i]))
                .sum()
        })
        .collect()
}

/// The largest absolute value over the elements.
fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0.0f64, f64::max)
}

/// The ratio of two vectors in the least-squares sense.
fn ratio(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>() / y.iter().map(|b| b * b).sum::<f64>()
}

/// The distances of a table to the reference at its points and their
/// local exponents under the halving of the coupling.
fn distances(t: &[Vec<f64>], reference: &[Vec<f64>]) -> (Vec<f64>, Vec<f64>) {
    let d: Vec<f64> = (0..t.len())
        .map(|i| norm(&difference(&t[i], &reference[i])))
        .collect();
    let e: Vec<f64> = (0..d.len() - 1).map(|i| (d[i] / d[i + 1]).log2()).collect();
    (d, e)
}

/// Case K1: the second-order content of the chains at the base `U0 / 4`.
/// The pp chain and the pp ladder carry the second Born once, the ph chain
/// and the ph ladder of the antisymmetrized kernel twice: the excess over
/// the second Born is zero for the pp channel and the pure second Born
/// term for the ph channel.
#[test]
fn k1_second_order_content_of_the_chains() {
    let (l0, approxs) = (
        0.25,
        [
            Approx::Hartree,
            Approx::Born,
            Approx::Tpp,
            Approx::TphFull,
            Approx::Pair,
            Approx::Hole,
        ],
    );
    let t = tables(&KANAMORI, l0, 3, &approxs);
    // the pure second Born term: the second Born minus the Hartree-Fock theory
    let born = second_order(&t[2], &t[1]);
    for (k, a) in approxs.iter().enumerate().skip(2) {
        let x = second_order(&t[k + 1], &t[2]);
        let r = ratio(&x, &born);
        eprintln!(
            "K1: |2B - HF| {:.3e}, |{} - 2B| {:.3e}, ratio {r:+.4}",
            norm(&born),
            a.name(),
            norm(&x)
        );
        let expected = if matches!(a, Approx::TphFull | Approx::Hole) {
            1.0
        } else {
            0.0
        };
        assert!((r - expected).abs() <= 0.05, "{}: ratio {r:+.4}", a.name());
    }
}

/// The third-order residual of the approximations (next to the second
/// Born) on the atom at the base `l0` of the set, with the assertions of
/// case T1 at one base: the distance to the exact state scales as the
/// fourth power of the couplings and the residual is a fraction of the
/// third-order signal. Returns the residual of every approximation.
fn t1_at_base(set: &Set, l0: f64, free: &[f64], approxs: &[Approx]) -> Vec<f64> {
    let mut all = vec![Approx::Born];
    all.extend_from_slice(approxs);
    let t = tables(set, l0, 4, &all);
    let e3 = third_order(&t[0], free);
    let signal = norm(&difference(&e3, &third_order(&t[1], free)));
    eprintln!(
        "T1: {} l0 {l0}: |ED - 2B| third order {signal:.3e}",
        set.name
    );
    let mut residual = Vec::new();
    for (k, a) in approxs.iter().enumerate() {
        let (d, e) = distances(&t[k + 2], &t[0]);
        let r = norm(&difference(&e3, &third_order(&t[k + 2], free)));
        eprintln!(
            "T1: {} l0 {l0}: |{} - ED| {:.3e} {:.3e} {:.3e} {:.3e}, exponents {:.2} {:.2} {:.2}, third-order residual {r:.3e}",
            set.name,
            a.name(),
            d[0],
            d[1],
            d[2],
            d[3],
            e[0],
            e[1],
            e[2]
        );
        assert!(
            *e.last().expect("exponents") >= 3.7,
            "{} l0 {l0}: {} is not exact through the third order",
            set.name,
            a.name()
        );
        assert!(
            r <= 0.6 * signal,
            "{}: the residual {r:.3e} is not a fraction of the signal {signal:.3e}",
            a.name()
        );
        residual.push(r);
    }
    residual
}

/// Case T1: the third-order error against ED on the three sets of
/// couplings. The distance of TOA and FLEX to the exact state scales as
/// the fourth power of the couplings and the third-order residual is a
/// fraction of the signal, at every set and base: the two bases of the
/// Kanamori ratios are asserted inside the two contraction tests below,
/// the other two sets here. This test is the density-density vertex
/// (`J = 0`).
#[test]
fn t1_density_density_u1() {
    let free = exact_atom(0.0, 0.0, 0.0);
    let approxs = [Approx::Toa(-2.0), Approx::Flex];
    t1_at_base(&SETS[1], 1.0, &free, &approxs);
}

/// Case T1 on the on-site `U` alone (`U' = J = 0`).
#[test]
fn t1_u_alone_u1() {
    let free = exact_atom(0.0, 0.0, 0.0);
    let approxs = [Approx::Toa(-2.0), Approx::Flex];
    t1_at_base(&SETS[2], 1.0, &free, &approxs);
}

/// Case T1 (the contraction): the third-order residual of TOA shrinks
/// with the base.
#[test]
fn t1_toa_residual_shrinks_with_the_base() {
    let free = exact_atom(0.0, 0.0, 0.0);
    let approxs = [Approx::Toa(-2.0)];
    let r0 = t1_at_base(&SETS[0], 1.0, &free, &approxs)[0];
    let r1 = t1_at_base(&SETS[0], 0.5, &free, &approxs)[0];
    eprintln!("T1: TOA residual {r0:.3e} at U0, {r1:.3e} at U0 / 2");
    assert!(
        r1 <= r0 / 12.0,
        "TOA: the residual does not shrink with the base: {r0} {r1}"
    );
}

/// Case T1 (the contraction): the third-order residual of FLEX shrinks
/// with the base.
#[test]
fn t1_flex_residual_shrinks_with_the_base() {
    let free = exact_atom(0.0, 0.0, 0.0);
    let approxs = [Approx::Flex];
    let r0 = t1_at_base(&SETS[0], 1.0, &free, &approxs)[0];
    let r1 = t1_at_base(&SETS[0], 0.5, &free, &approxs)[0];
    eprintln!("T1: FLEX residual {r0:.3e} at U0, {r1:.3e} at U0 / 2");
    assert!(
        r1 <= r0 / 12.0,
        "FLEX: the residual does not shrink with the base: {r0} {r1}"
    );
}

/// Case T1: the weight `- 1` of the second Born entry, the one of the
/// Hubbard approximations, leaves a second-order error.
#[test]
fn t1_weight_minus_one() {
    let t = tables(&KANAMORI, 1.0, 4, &[Approx::Toa(-1.0)]);
    let (_, e) = distances(&t[1], &t[0]);
    eprintln!(
        "T1: TOA w = -1: exponents {:.2} {:.2} {:.2}",
        e[0], e[1], e[2]
    );
    assert!(*e.last().expect("exponents") <= 2.1);
}

/// Case T2: with `U' = J = 0` the Kanamori TOA and FLEX are the Hubbard
/// ones. On the Hubbard dimer the third-order coefficients of the
/// Matsubara elements of `KanamoriToa` and `Toa` coincide to the
/// rounding (the diagonal pairs of the full kernel decouple for a
/// spin-diagonal `G`), and the trajectories of the two FLEX
/// approximations coincide.
#[test]
fn t2_zero_kanamori_couplings_are_the_hubbard_approximations() {
    let free = exact_dimer(0.0);
    let mut residual = [0.0f64; 2];
    for (b, l0) in [1.0, 0.5].iter().enumerate() {
        let mut tab = Vec::new();
        for i in 0..4 {
            let u = l0 * U0 / 2f64.powi(i);
            let cluster = dimer(u);
            let run = weak_run(&cluster);
            let (g_k, _) = run.solve(&mut KanamoriToa::new(
                &cluster,
                run.contour.nt,
                run.contour.dt(),
            ));
            let (g_h, _) = run.solve(&mut Toa::new(&cluster, run.contour.nt, run.contour.dt()));
            let (g_b, _) = run.solve(&mut SecondBorn::new(
                &cluster,
                run.contour.nt,
                run.contour.dt(),
            ));
            tab.push([
                exact_dimer(u),
                block_elements(2, &ELEMENTS_D, &g_b),
                block_elements(2, &ELEMENTS_D, &g_k),
                block_elements(2, &ELEMENTS_D, &g_h),
            ]);
        }
        let c: [Vec<f64>; 4] = std::array::from_fn(|k| {
            third_order(&tab.iter().map(|x| x[k].clone()).collect::<Vec<_>>(), &free)
        });
        let signal = norm(&difference(&c[0], &c[1]));
        residual[b] = norm(&difference(&c[2], &c[3]));
        eprintln!(
            "T2: l0 {l0}: |ED - 2B| third order {signal:.3e}, |KanamoriTOA - TOA| third order {:.3e}, |ED - KanamoriTOA| {:.3e}",
            residual[b],
            norm(&difference(&c[0], &c[2]))
        );
        assert!(
            residual[b] <= 1e-9 * signal,
            "l0 {l0}: the third-order coefficients differ"
        );
    }

    // FLEX: the trajectories of the two approximations agree at every
    // step with a coupling of the weak-coupling regime
    let cluster = dimer(0.1);
    let run = weak_run(&cluster);
    let (ga, _) = run.solve(&mut KanamoriFlex::new(
        &cluster,
        run.contour.nt,
        run.contour.dt(),
    ));
    let (gb, _) = run.solve(&mut Flex::new(&cluster, run.contour.nt, run.contour.dt()));
    let worst = density_gap(run.contour.nt, &ga, &gb);
    eprintln!("T2: FLEX at U = 0.1: largest difference of the density matrices {worst:.3e}");
    assert!(worst <= 1e-12, "FLEX: {worst:.3e}");
}

/// The largest absolute difference of the density matrices of two
/// trajectories at the steps `0..=nt` and the Matsubara slot.
fn density_gap(nt: i64, ga: &GreenSet, gb: &GreenSet) -> f64 {
    let (ra, rb) = (ga.get(K, 0), gb.get(K, 0));
    let d = ra.size1;
    let mut worst = 0.0f64;
    for tstp in (0..=nt).chain([MATSUBARA]) {
        let (xa, xb) = (density_matrix(ra, tstp), density_matrix(rb, tstp));
        for a in 0..d {
            for b in 0..d {
                worst = worst.max((xa.get(a, b) - xb.get(a, b)).abs());
            }
        }
    }
    worst
}

/// The frozen threshold of the conservation drifts of case C, as
/// `tests/kanamori_ladder.rs`.
fn conservation_tolerance(order: i64) -> f64 {
    match (order, is_release()) {
        (2, false) => 5e-3,
        (2, true) => 1e-2,
        (_, false) => 2e-3,
        (_, _) => 5e-4,
    }
}

/// The conservation drifts of the approximation `approx` on `run`: the
/// drifts of `Solved` built from the entry of `approx` and its Hartree
/// blocks.
fn drifts<T>(run: &Run, approx: &mut T, hartree: impl Fn(&T, i64) -> DenseMat) -> (f64, f64)
where
    T: SelfEnergy,
{
    let (g, sigma) = run.solve(approx);
    let s = Solved::new(run, &g, &sigma, &|tstp| hartree(approx, tstp));
    s.conservation(run.contour.dt(), 0.0)
}

/// Case C: after a quench of `U` from `0.5` to `1` at `t = 0`, with `U'`
/// and `J` of the Kanamori ratios constant, the particle number and the
/// total energy of the atom are conserved by the second Born, the full
/// particle-hole ladder (`tph-full`) and the two combinations TOA and FLEX.
#[test]
fn c_quench_conserves() {
    let cluster = atom(
        Coupling::driven(0.5, 1.0, Drive::step(0.0)),
        Coupling::constant(0.3),
        Coupling::constant(0.15),
    );
    for order in [2, 4] {
        let tol = conservation_tolerance(order);
        let run = Run::new(&cluster, order, 0.5);
        let (nt, dt) = (run.contour.nt, run.contour.dt());
        let mut born = KanamoriSecondBorn::new(&cluster, nt, dt);
        let mut toa = KanamoriToa::new(&cluster, nt, dt);
        let mut flex = KanamoriFlex::new(&cluster, nt, dt);
        let mut tph_full = KanamoriTPHFull::new(&cluster, nt, dt);
        for (name, (dn, de)) in [
            (
                "2B",
                drifts(&run, &mut born, |x, t| x.sigma_hartree_at(t).clone()),
            ),
            (
                "TPHf",
                drifts(&run, &mut tph_full, |x, t| x.sigma_hartree_at(t).clone()),
            ),
            (
                "TOA",
                drifts(&run, &mut toa, |x, t| x.sigma_hartree_at(t).clone()),
            ),
            (
                "FLEX",
                drifts(&run, &mut flex, |x, t| x.sigma_hartree_at(t).clone()),
            ),
        ] {
            eprintln!("C: {name} order {order}: |dN|/N {dn:.3e} |dE|/N {de:.3e}");
            assert!(
                dn <= tol && de <= tol,
                "{name} order {order}: {dn:.3e} {de:.3e}"
            );
        }
    }
}

/// The tables at `U' = J = 0` on the model `model` at the four points
/// `l0 / 2^i` of the base `l0`: the Hartree-Fock theory, the second Born,
/// the Hubbard TPH and the particle-hole ladder of the full kernel; the
/// Matsubara elements `list` of the block of width `d`.
fn tph_tables(
    model: &dyn Fn(f64) -> Cluster,
    d: usize,
    list: &[(usize, usize)],
    l0: f64,
) -> [Vec<Vec<f64>>; 4] {
    let mut tab: [Vec<Vec<f64>>; 4] = std::array::from_fn(|_| Vec::new());
    for i in 0..4 {
        let u = l0 * U0 / 2f64.powi(i);
        let cluster = model(u);
        let run = weak_run(&cluster);
        let (nt, dt) = (run.contour.nt, run.contour.dt());
        let mut hartree = HartreeFock::new(&cluster, nt);
        let (g_h, _) = run.solve(&mut hartree);
        let (g_b, _) = run.solve(&mut SecondBorn::new(&cluster, nt, dt));
        let (g_t, _) = run.solve(&mut TMatrixPH::new(&cluster, nt, dt));
        let (g_f, _) = run.solve(&mut KanamoriTPHFull::new(&cluster, nt, dt));
        tab[0].push(block_elements(d, list, &g_h));
        tab[1].push(block_elements(d, list, &g_b));
        tab[2].push(block_elements(d, list, &g_t));
        tab[3].push(block_elements(d, list, &g_f));
    }
    tab
}

/// Case K2 (V10a of the v4 plan): the particle-hole ladder of the full
/// antisymmetrized kernel (the key `tph-full`) at `U' = J = 0` against
/// the Hubbard TPH (`TMatrixPH`, the key `tph` of `[cluster]`), in the
/// ratio form of case K1. The antisymmetrized kernel carries the
/// second-order skeleton twice (both pairings of the two opposite-spin
/// lines are in the tuple list) and the density rung of `tph.rs` once:
/// the excess over the second Born is `1` for `tph-full` and `0` for the
/// Hubbard TPH, so `tph-full` is the Hubbard TPH plus the second Born,
/// on the Hubbard dimer (one orbital per site) as on the two-orbital
/// atom: measured at `l0 = 1` and `l0 / 2`, the difference is `+1.0065`
/// and `+1.0014` on the dimer, `+1.0212` and `+1.0076` on the atom. The
/// third order agrees within the remainder of the four-point formula:
/// the third-order coefficient of the difference minus the second Born
/// is a small fraction of the third-order coefficient of the ladder over
/// the second Born (`2.3e-2` and `6.2e-3` on the dimer, `2.7e-2` and
/// `9.8e-3` on the atom, at the two bases) and shrinks with the base.
/// The relation is the one behind case T2: the Kanamori combinations
/// take the weight `- 2` of the second Born where the Hubbard ones take
/// `- 1`.
#[test]
fn k2_tph_full_is_the_hubbard_tph_plus_the_second_born() {
    let dimer_model = |u: f64| dimer(u);
    let atom_model = |u: f64| {
        atom(
            Coupling::constant(u),
            Coupling::constant(0.0),
            Coupling::constant(0.0),
        )
    };
    // one model of the case: its name, the builder, the width of its block
    // and the compared elements
    type Case<'a> = (
        &'a str,
        &'a dyn Fn(f64) -> Cluster,
        usize,
        &'a [(usize, usize)],
    );

    let cases: [Case; 2] = [
        ("the dimer", &dimer_model, 2, &ELEMENTS_D),
        ("the atom", &atom_model, 4, &ELEMENTS),
    ];
    for (name, model, d, list) in cases {
        let mut previous = f64::INFINITY;
        for l0 in [1.0, 0.5] {
            let t = tph_tables(model, d, list, l0);
            // the second order at the three points l0 / 4, l0 / 2, l0
            let born = second_order(&t[1], &t[0]);
            let r_tph = ratio(&second_order(&t[2], &t[1]), &born);
            let r_full = ratio(&second_order(&t[3], &t[1]), &born);
            let r_diff = ratio(&second_order(&t[3], &t[2]), &born);
            // the third order at the four points: the ladder over the
            // second Born, and the difference over the second Born
            let zeros = vec![0.0; t[0][0].len()];
            let signal = third_order(
                &(0..4)
                    .map(|i| difference(&t[3][i], &t[1][i]))
                    .collect::<Vec<_>>(),
                &zeros,
            );
            let excess: Vec<Vec<f64>> = (0..4)
                .map(|i| {
                    difference(
                        &difference(&t[3][i], &t[2][i]),
                        &difference(&t[1][i], &t[0][i]),
                    )
                })
                .collect();
            let residual = norm(&third_order(&excess, &zeros)) / norm(&signal);
            eprintln!(
                "K2: {name}, l0 {l0}: TPH {r_tph:+.4}, TPHf {r_full:+.4}, TPHf - TPH {r_diff:+.4}; third order |TPHf - TPH - 2B| / |TPHf - 2B| {residual:.3e}"
            );
            assert!(
                r_tph.abs() <= 0.05,
                "{name}, l0 {l0}: the Hubbard TPH over the second Born: {r_tph:.4}"
            );
            assert!(
                (r_full - 1.0).abs() <= 0.05,
                "{name}, l0 {l0}: tph-full over the second Born: {r_full:.4}"
            );
            assert!(
                (r_diff - 1.0).abs() <= 0.05,
                "{name}, l0 {l0}: tph-full over the Hubbard TPH: {r_diff:.4}"
            );
            assert!(
                residual <= 0.05,
                "{name}, l0 {l0}: the third order of the difference: {residual:.3e}"
            );
            assert!(
                residual < previous,
                "{name}, l0 {l0}: the third-order residual does not shrink with the base: {residual:.3e}"
            );
            previous = residual;
        }
    }
}
/// The golden rows of the quench of the atom under the ladder of the full
/// kernel (`tph-full`, V10a of the v4 plan) on the grid of the active
/// profile: `t`, `N`, `E_kin`, `E_pot`, `E_tot`, `Re G^R_00 (t, 0)` and
/// `Im G^<_00 (t, t)`; the quench of case C at the solver order 4.
fn golden_rows_tph_full() -> Vec<Vec<f64>> {
    let cluster = atom(
        Coupling::driven(0.5, 1.0, Drive::step(0.0)),
        Coupling::constant(0.3),
        Coupling::constant(0.15),
    );
    let run = Run::new(&cluster, 4, 0.5);
    let mut tph_full = KanamoriTPHFull::new(&cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut tph_full);
    let s = Solved::new(&run, &g, &sigma, &|tstp| {
        tph_full.sigma_hartree_at(tstp).clone()
    });
    let gb = g.get(K, 0);
    (0..=run.contour.nt)
        .map(|tstp| {
            let gret = gb.ret.block(gb.ret.idx(tstp, 0))[0].re;
            let gless = gb.less.block(gb.less.idx(tstp, tstp))[0].im;
            let k = tstp as usize;
            vec![
                tstp as f64 * run.contour.dt(),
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

/// Case G (V10a of the v4 plan): the golden standard of the quench of the
/// atom under `tph-full` is reproduced.
#[test]
fn g_golden_tph_full_atom_quench() {
    let worst = golden_difference(
        &golden_path("v4-kanamori-tph-full-atom-quench"),
        &golden_rows_tph_full(),
    );
    eprintln!("G: golden standard of the tph-full atom quench reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the active test profile (ignored; the
/// file is updated only with the consent of the user): `cargo test --test
/// kanamori_third write_golden_tph_full_atom_quench -- --ignored`.
#[test]
#[ignore]
fn write_golden_tph_full_atom_quench() {
    let path = golden_path("v4-kanamori-tph-full-atom-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_00", "gless_00"],
        &golden_rows_tph_full(),
    )
    .unwrap();
}
