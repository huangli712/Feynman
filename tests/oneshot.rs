//
// Project : QuYuan (曲院)
// File    : tests/oneshot.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the one-shot mode
//

//! The acceptance cases of the one-shot mode
//! (`docs/acceptance/p13-cases.md`): every combination of the support
//! matrix solves in the one-shot mode, returns the free propagator at
//! zero coupling, logs one solve per component, and agrees with the
//! self-consistent result of the same approximation up to the common
//! perturbative order of its channel (`docs/theory/oneshot.md`, section
//! 3): the output `G` up to the order of the feedback of the
//! instantaneous part, the two-time self-energy up to the order below
//! the feedback of the correlation part; the golden standard of the
//! one-shot second Born.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;

use kadanoffbaym::complex::Complex;

use feynman::driver::{
    LogEvent, Phase, SolverContext, Stage, evaluate_one_shot, solve_one_shot, solve_with_sigma,
};
use feynman::greens::{GreenSet, KPointIdx};
use feynman::model::{Cluster, Coupling, Drive, Lattice, Term};
use feynman::observables::cell_particle_number;
use feynman::output::write_table;
use feynman::sigma::{
    GW, HartreeFock, KPointGW, KPointHartreeFock, KPointHubbardHolstein, KPointMigdal,
    KPointSecondBorn, KPointTPH, KPointTPP, KanamoriHartreeFock, KanamoriSecondBorn, SecondBorn,
    SelfEnergy, TMatrixPH, TMatrixPP,
};

use crate::util::{
    HSTEP, LatticeRun, Run, golden_path, grid, holstein, max_abs_difference, ring, ring_cluster,
};

/// The grid of the comparison cases: six steps, the solver order 2,
/// `ntau = 12`.
const NT: i64 = 6;

const NTAU: i64 = 12;

const ORDER: i64 = 2;

/// The scales of the couplings of a channel: the distance of the one-shot
/// result from the self-consistent result is measured at the scales 1,
/// `1 / 2` and `1 / 4` of the small couplings `lambda = 0.1` of the
/// cases, and its local exponent `log2 ( d (lambda / 2) / d (lambda / 4) )`
/// is the common perturbative order of the channel.
const LAMBDA: f64 = 0.1;

/// The window of the exponent of the output `G` of a channel with an
/// instantaneous part: the feedback of the density into the Hartree
/// field, `U^2`.
const OUTPUT: [f64; 2] = [1.7, 2.3];

/// The window of the exponent of the two-time self-energy of the
/// second-order channels, `U^3`.
const SECOND: [f64; 2] = [2.6, 3.4];

/// The window of the exponent of the two-time self-energy of the Migdal
/// channel, `g^4`.
const MIGDAL: [f64; 2] = [3.6, 4.4];

/// The step of a coupling `a -> b` at `t = 0`.
fn quench(a: f64, b: f64) -> Coupling {
    Coupling::driven(a, b, Drive::step(0.0))
}

/// The largest element distance of two sets over the four components
/// and every block.
fn set_difference(a: &GreenSet, b: &GreenSet) -> f64 {
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| max_abs_difference(x, y))
        .fold(0.0, f64::max)
}

/// The Euclidean distance of two sets over every stored element of the
/// four components and every block: a smooth measure whose order in the
/// couplings is that of the channel.
fn set_distance(a: &GreenSet, b: &GreenSet) -> f64 {
    let sum = |u: &[Complex], v: &[Complex]| -> f64 {
        u.iter().zip(v).map(|(p, q)| (*p - *q).abs_sqr()).sum()
    };
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| {
            sum(x.mat.raw(), y.mat.raw())
                + sum(x.ret.raw(), y.ret.raw())
                + sum(x.lmix.raw(), y.lmix.raw())
                + sum(x.less.raw(), y.less.raw())
        })
        .sum::<f64>()
        .sqrt()
}

/// The log of a one-shot run: one solve of the output per component and
/// no residual (case O2 of the unit tests).
fn check_log(events: &[LogEvent], nt: i64, order: i64) {
    let solves = |stage: Stage| {
        events
            .iter()
            .filter(|e| e.stage == stage && e.phase == Phase::Iteration)
            .count() as i64
    };
    assert_eq!(solves(Stage::Matsubara), 1, "one Matsubara solve");
    assert_eq!(solves(Stage::Start), 1, "one start solve");
    assert_eq!(solves(Stage::Propagate), nt - order, "one solve per step");
    assert!(events.iter().all(|e| e.phase != Phase::Residual));
}

/// The one-shot solve of `approx` on `ctx` with the sets of `greens`:
/// `G0`, `G` and `Sigma`.
fn one_shot(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    greens: impl Fn() -> GreenSet,
) -> (GreenSet, GreenSet, GreenSet) {
    let (mut g0, mut g, mut sigma) = (greens(), greens(), greens());
    let mut events = Vec::new();
    solve_one_shot(approx, ctx, &mut g0, &mut g, &mut sigma, &mut |e| {
        events.push(*e)
    })
    .unwrap();
    check_log(&events, ctx.contour.nt, ctx.solver.order);
    (g0, g, sigma)
}

/// The real-space cluster approximation named `"hf"`, `"2b"`, `"gw"`,
/// `"tpp"`, `"tph"`, `"khf"` or `"k2b"` (the Kanamori channels).
fn cluster_approx(cluster: &Cluster, name: &str, nt: i64, h: f64) -> Box<dyn SelfEnergy> {
    match name {
        "hf" => Box::new(HartreeFock::new(cluster, nt)),
        "2b" => Box::new(SecondBorn::new(cluster, nt, h)),
        "gw" => Box::new(GW::new(cluster, nt, h)),
        "tpp" => Box::new(TMatrixPP::new(cluster, nt, h)),
        "tph" => Box::new(TMatrixPH::new(cluster, nt, h)),
        "khf" => Box::new(KanamoriHartreeFock::new(cluster, nt, h)),
        _ => Box::new(KanamoriSecondBorn::new(cluster, nt, h)),
    }
}

/// The momentum-space approximation named `"hf"`, `"2b"`, `"gw"`,
/// `"tpp"` or `"tph"`.
fn lattice_approx(lattice: &Lattice, name: &str, nt: i64, h: f64) -> Box<dyn SelfEnergy> {
    match name {
        "hf" => Box::new(KPointHartreeFock::new(lattice, nt)),
        "2b" => Box::new(KPointSecondBorn::new(lattice, nt, h)),
        "gw" => Box::new(KPointGW::new(lattice, nt, h)),
        "tpp" => Box::new(KPointTPP::new(lattice, nt, h)),
        _ => Box::new(KPointTPH::new(lattice, nt, h)),
    }
}

/// The expected orders of a channel: the window of the exponent of the
/// output `G` (`None`: report only) and of the two-time self-energy
/// (`None` for a channel without a two-time self-energy).
#[derive(Clone, Copy)]
struct Orders {
    output: Option<[f64; 2]>,

    sigma: Option<[f64; 2]>,
}

/// The orders of the Hartree-Fock channels.
const HF_ORDERS: Orders = Orders {
    output: Some(OUTPUT),
    sigma: None,
};

/// The orders of the second-order channels.
const SECOND_ORDERS: Orders = Orders {
    output: Some(OUTPUT),
    sigma: Some(SECOND),
};

/// The orders of the Migdal channel: the feedback of its mean field is
/// of the order `g^4`, and the distance of `G` is dominated by the
/// difference of the truncation errors, so only `Sigma` is checked.
const MIGDAL_ORDERS: Orders = Orders {
    output: None,
    sigma: Some(MIGDAL),
};

/// The distances of a channel at the scales `0` (the couplings off), 1,
/// `1 / 2` and `1 / 4`: of the output from `G0` at the scale `0`, and of
/// the output and of the two-time self-energy from the self-consistent
/// result at the other scales; `make` builds the approximation of the
/// channel at the scale `s`.
struct Distances {
    zero: f64,

    output: [f64; 3],

    sigma: [f64; 3],
}

fn distances(
    ctx: &SolverContext,
    greens: &impl Fn() -> GreenSet,
    make: &impl Fn(f64) -> Box<dyn SelfEnergy>,
) -> Distances {
    let mut zero = 0.0;
    let mut output = [0.0; 3];
    let mut sigma = [0.0; 3];
    for (i, s) in [0.0, 1.0, 0.5, 0.25].into_iter().enumerate() {
        let mut sc = make(s * LAMBDA);
        let (mut g_sc, mut sigma_sc) = (greens(), greens());
        solve_with_sigma(sc.as_mut(), ctx, &mut g_sc, &mut sigma_sc, &mut |_| {}).unwrap();
        let mut os = make(s * LAMBDA);
        let (g0, g, sigma_os) = one_shot(os.as_mut(), ctx, greens);
        if i == 0 {
            zero = set_difference(&g, &g0);
        } else {
            output[i - 1] = set_distance(&g, &g_sc);
            sigma[i - 1] = set_distance(&sigma_os, &sigma_sc);
        }
    }
    Distances {
        zero,
        output,
        sigma,
    }
}

/// Checks the distances of a channel: the output equals `G0` at the zero
/// coupling, and the local exponents of the distances from the
/// self-consistent result on the two smallest scales lie in the windows
/// of the channel.
fn report(case: &str, name: &str, orders: Orders, d: &Distances) {
    let exponent = |x: [f64; 3]| ((x[1] / x[2]).log2(), (x[0] / x[1]).log2());
    let (ge, gw) = exponent(d.output);
    let (se, sw) = if d.sigma[2] > 0.0 {
        exponent(d.sigma)
    } else {
        (f64::NAN, f64::NAN)
    };
    eprintln!(
        "S{case} {name}: zero coupling |G - G0| {:.3e}; |G - G_sc| {:.3e} / {:.3e} / {:.3e}, exponent {ge:.3} (the wide pair {gw:.3}); |Sigma - Sigma_sc| {:.3e} / {:.3e} / {:.3e}, exponent {se:.3} (the wide pair {sw:.3})",
        d.zero, d.output[0], d.output[1], d.output[2], d.sigma[0], d.sigma[1], d.sigma[2]
    );
    assert!(
        d.zero <= 1e-14,
        "S{case} {name}: zero coupling {:.3e}",
        d.zero
    );
    if let Some(window) = orders.output {
        assert!(
            (window[0]..=window[1]).contains(&ge),
            "S{case} {name}: the exponent of G {ge:.3} is outside {window:?}"
        );
    }
    if let Some(window) = orders.sigma {
        assert!(
            (window[0]..=window[1]).contains(&se),
            "S{case} {name}: the exponent of Sigma {se:.3} is outside {window:?}"
        );
    }
}

/// The ring of `N = 4` sites as a real-space cluster at `mu = 1` with the
/// hopping `-1`, the on-site `u` and the bonds `v` (none when empty).
fn ring_bonds(u: Coupling, v: Vec<(usize, usize, Coupling)>) -> Cluster {
    Cluster::new(
        4,
        1,
        vec![Coupling::constant(0.0); 4],
        vec![
            (0, 1, Coupling::constant(-1.0)),
            (1, 2, Coupling::constant(-1.0)),
            (2, 3, Coupling::constant(-1.0)),
            (0, 3, Coupling::constant(-1.0)),
        ],
        vec![u; 4],
        v,
        Coupling::constant(1.0),
    )
    .unwrap()
}

/// The Kanamori cluster of two sites with two orbitals: the couplings
/// `U = 0.5`, `U' = 0.3`, `J = 0.15` scaled by `s`.
fn kanamori(s: f64) -> Cluster {
    let c = |x| Coupling::constant(x * s);
    Cluster::new(
        2,
        2,
        vec![Coupling::constant(0.0); 4],
        vec![
            (0, 2, Coupling::constant(1.0)),
            (1, 3, Coupling::constant(1.0)),
        ],
        vec![c(0.5); 4],
        vec![],
        Coupling::constant(1.0),
    )
    .unwrap()
    .with_kanamori(vec![c(0.15); 4], vec![c(0.3); 4])
    .unwrap()
}

/// The lattice of the ring of `N = 4` k points at `mu = 1` with the
/// hopping `-1`, the on-site `u` and the bond `v` (none when `None`).
fn ring_lattice(u: Coupling, v: Option<Coupling>) -> Lattice {
    Lattice::new(
        vec![4],
        vec![vec![1.0]],
        vec![vec![0.0]],
        1,
        vec![Coupling::constant(0.0)],
        vec![Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: Coupling::constant(-1.0),
        }],
        vec![u],
        v.map(|v| {
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: v,
            }]
        })
        .unwrap_or_default(),
        Coupling::constant(1.0),
    )
    .unwrap()
}

/// The quench `U: 0.5 -> 1` scaled by `s`.
fn u_quench(s: f64) -> Coupling {
    quench(0.5 * s, s)
}

/// Case S1: the ring of `N = 4` as a real-space cluster at `mu = 1`, the
/// quench `U: 0.5 -> 1` scaled by `lambda`; HF, 2B, GW, TPP and TPH.
#[test]
fn s1_cluster_on_site_u() {
    for (name, orders) in [
        ("hf", HF_ORDERS),
        ("2b", SECOND_ORDERS),
        ("gw", SECOND_ORDERS),
        ("tpp", SECOND_ORDERS),
        ("tph", SECOND_ORDERS),
    ] {
        let run = Run::with_grid(
            &ring_bonds(Coupling::constant(0.0), vec![]),
            ORDER,
            0.5,
            NT,
            NTAU,
            5.0,
            HSTEP,
        );
        let make = |s: f64| cluster_approx(&ring_bonds(u_quench(s), vec![]), name, NT, HSTEP);
        report(
            "1",
            name,
            orders,
            &distances(&run.ctx(), &|| run.greens(), &make),
        );
    }
}

/// Case S2: the same ring with the bonds `V_ij: 0.2 -> 0.4` scaled by
/// `lambda`; HF, 2B, GW.
#[test]
fn s2_cluster_with_bonds() {
    for (name, orders) in [
        ("hf", HF_ORDERS),
        ("2b", SECOND_ORDERS),
        ("gw", SECOND_ORDERS),
    ] {
        let run = Run::with_grid(
            &ring_bonds(Coupling::constant(0.0), vec![]),
            ORDER,
            0.5,
            NT,
            NTAU,
            5.0,
            HSTEP,
        );
        let make = |s: f64| {
            let v = quench(0.2 * s, 0.4 * s);
            cluster_approx(
                &ring_bonds(
                    u_quench(s),
                    vec![
                        (0, 1, v.clone()),
                        (1, 2, v.clone()),
                        (2, 3, v.clone()),
                        (0, 3, v),
                    ],
                ),
                name,
                NT,
                HSTEP,
            )
        };
        report(
            "2",
            name,
            orders,
            &distances(&run.ctx(), &|| run.greens(), &make),
        );
    }
}

/// Case S3: the two-site Kanamori cluster, the couplings scaled by
/// `lambda`; HF, 2B.
#[test]
fn s3_kanamori_cluster() {
    for (name, orders) in [("khf", HF_ORDERS), ("k2b", SECOND_ORDERS)] {
        let run = Run::with_grid(&kanamori(0.0), ORDER, 0.5, NT, NTAU, 5.0, HSTEP);
        let make = |s: f64| cluster_approx(&kanamori(s), name, NT, HSTEP);
        report(
            "3",
            name,
            orders,
            &distances(&run.ctx(), &|| run.greens(), &make),
        );
    }
}

/// Case S4: the ring of `N = 4` k points at `mu = 1`, the quench
/// `U: 0.5 -> 1` scaled by `lambda`; HF, 2B, GW, TPP and TPH in momentum
/// space.
#[test]
fn s4_lattice_on_site_u() {
    for (name, orders) in [
        ("hf", HF_ORDERS),
        ("2b", SECOND_ORDERS),
        ("gw", SECOND_ORDERS),
        ("tpp", SECOND_ORDERS),
        ("tph", SECOND_ORDERS),
    ] {
        let run = LatticeRun::with_grid(
            &ring_lattice(Coupling::constant(0.0), None),
            ORDER,
            0.5,
            NT,
            NTAU,
            5.0,
            HSTEP,
        );
        let make = |s: f64| lattice_approx(&ring_lattice(u_quench(s), None), name, NT, HSTEP);
        report(
            "4",
            name,
            orders,
            &distances(&run.ctx(), &|| run.greens(), &make),
        );
    }
}

/// Case S5: the same lattice with the bond `V: 0.2 -> 0.4` scaled by
/// `lambda`; HF and GW in momentum space.
#[test]
fn s5_lattice_with_bonds() {
    for (name, orders) in [("hf", HF_ORDERS), ("gw", SECOND_ORDERS)] {
        let run = LatticeRun::with_grid(
            &ring_lattice(Coupling::constant(0.0), None),
            ORDER,
            0.5,
            NT,
            NTAU,
            5.0,
            HSTEP,
        );
        let make = |s: f64| {
            let lattice = ring_lattice(u_quench(s), Some(quench(0.2 * s, 0.4 * s)));
            lattice_approx(&lattice, name, NT, HSTEP)
        };
        report(
            "5",
            name,
            orders,
            &distances(&run.ctx(), &|| run.greens(), &make),
        );
    }
}

/// Case S6: the ring of `N = 4` k points at `mu = 1`, the quench
/// `g: 0.2 -> 0.4` scaled by `lambda`, `Omega = 1`; Migdal.
#[test]
fn s6_holstein_migdal() {
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let run = LatticeRun::with_grid(&lattice, ORDER, 0.5, NT, NTAU, 5.0, HSTEP);
    let make = |s: f64| {
        let model = holstein(&lattice, vec![quench(0.2 * s, 0.4 * s); 4], vec![1.0; 4]);
        Box::new(KPointMigdal::new(&model, NT, HSTEP)) as Box<dyn SelfEnergy>
    };
    report(
        "6",
        "migdal",
        MIGDAL_ORDERS,
        &distances(&run.ctx(), &|| run.greens(), &make),
    );
}

/// Case S7: the same lattice with `U = 0.5` and the quench
/// `g: 0.2 -> 0.4`, every coupling scaled by `lambda`: the
/// Hubbard-Holstein combination.
#[test]
fn s7_hubbard_holstein() {
    let run = LatticeRun::with_grid(
        &ring(4, -1.0, Coupling::constant(0.0), 1.0),
        ORDER,
        0.5,
        NT,
        NTAU,
        5.0,
        HSTEP,
    );
    let make = |s: f64| {
        let lattice = ring(4, -1.0, Coupling::constant(0.5 * s), 1.0);
        let model = holstein(&lattice, vec![quench(0.2 * s, 0.4 * s); 4], vec![1.0; 4]);
        Box::new(KPointHubbardHolstein::new(&model, NT, HSTEP)) as Box<dyn SelfEnergy>
    };
    report(
        "7",
        "hh",
        SECOND_ORDERS,
        &distances(&run.ctx(), &|| run.greens(), &make),
    );
}

/// Case B1 (V7 of the v4 plan): the one evaluation on the self-consistent
/// solution of the same approximation reproduces that solution. Returns
/// the distances of the evaluation from the solution, of the two-time
/// self-energy and of the output.
fn own_base(
    ctx: &SolverContext,
    greens: &impl Fn() -> GreenSet,
    make: &impl Fn(f64) -> Box<dyn SelfEnergy>,
) -> (f64, f64) {
    let mut sc = make(LAMBDA);
    let (mut g_sc, mut sigma_sc) = (greens(), greens());
    solve_with_sigma(sc.as_mut(), ctx, &mut g_sc, &mut sigma_sc, &mut |_| {}).unwrap();
    let mut os = make(LAMBDA);
    let (mut g, mut sigma) = (greens(), greens());
    evaluate_one_shot(os.as_mut(), ctx, &g_sc, &mut g, &mut sigma, &mut |_| {}).unwrap();
    (set_difference(&sigma, &sigma_sc), set_difference(&g, &g_sc))
}

/// The bound of case B1: `10` times the `residual_tol` of the helpers.
const OWN: f64 = 1e-9;

/// Reports and checks case B1 for the channels `names` of one run:
/// `run` builds the approximation of a channel at the scale of `LAMBDA`.
fn check_own_base(
    case: &str,
    run: &impl Fn(&str, f64) -> Box<dyn SelfEnergy>,
    ctx: &SolverContext,
    greens: &impl Fn() -> GreenSet,
    names: &[&str],
) {
    for name in names {
        let make = |s: f64| run(name, s);
        let (ds, dg) = own_base(ctx, greens, &make);
        eprintln!("B1.{case} {name}: |Sigma - Sigma_sc| {ds:.3e}; |G - G_sc| {dg:.3e}");
        assert!(ds <= OWN, "B1.{case} {name}: Sigma {ds:.3e}");
        assert!(dg <= OWN, "B1.{case} {name}: G {dg:.3e}");
    }
}

/// Case B1.1: the ring of `N = 4` as a real-space cluster, the quench
/// `U: 0.5 -> 1` scaled by `lambda`; HF, 2B, GW, TPP and TPH, and the
/// Kanamori cluster with `khf` and `k2b`.
#[test]
fn b1_own_base_cluster() {
    let run = Run::with_grid(
        &ring_bonds(Coupling::constant(0.0), vec![]),
        ORDER,
        0.5,
        NT,
        NTAU,
        5.0,
        HSTEP,
    );
    let make =
        |name: &str, s: f64| cluster_approx(&ring_bonds(u_quench(s), vec![]), name, NT, HSTEP);
    check_own_base(
        "1",
        &make,
        &run.ctx(),
        &|| run.greens(),
        &["hf", "2b", "gw", "tpp", "tph"],
    );
    let krun = Run::with_grid(&kanamori(0.0), ORDER, 0.5, NT, NTAU, 5.0, HSTEP);
    let make = |name: &str, s: f64| cluster_approx(&kanamori(s), name, NT, HSTEP);
    check_own_base("1", &make, &krun.ctx(), &|| krun.greens(), &["khf", "k2b"]);
}

/// Case B1.2: the same ring in momentum space; HF, 2B, GW, TPP and TPH,
/// and HF and GW with the bond `V: 0.2 -> 0.4` scaled by `lambda`.
#[test]
fn b1_own_base_lattice() {
    let run = LatticeRun::with_grid(
        &ring_lattice(Coupling::constant(0.0), None),
        ORDER,
        0.5,
        NT,
        NTAU,
        5.0,
        HSTEP,
    );
    let make =
        |name: &str, s: f64| lattice_approx(&ring_lattice(u_quench(s), None), name, NT, HSTEP);
    check_own_base(
        "2",
        &make,
        &run.ctx(),
        &|| run.greens(),
        &["hf", "2b", "gw", "tpp", "tph"],
    );
    let make = |name: &str, s: f64| {
        lattice_approx(
            &ring_lattice(u_quench(s), Some(quench(0.2 * s, 0.4 * s))),
            name,
            NT,
            HSTEP,
        )
    };
    check_own_base("2", &make, &run.ctx(), &|| run.greens(), &["hf", "gw"]);
}

/// Case B1.3: Migdal on the Holstein lattice (the quench `g: 0.2 -> 0.4`)
/// and the Hubbard-Holstein combination of S7.
#[test]
fn b1_own_base_phonons() {
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let run = LatticeRun::with_grid(&lattice, ORDER, 0.5, NT, NTAU, 5.0, HSTEP);
    let make = |_: &str, s: f64| {
        let model = holstein(&lattice, vec![quench(0.2 * s, 0.4 * s); 4], vec![1.0; 4]);
        Box::new(KPointMigdal::new(&model, NT, HSTEP)) as Box<dyn SelfEnergy>
    };
    check_own_base("3", &make, &run.ctx(), &|| run.greens(), &["migdal"]);
    let run = LatticeRun::with_grid(
        &ring(4, -1.0, Coupling::constant(0.0), 1.0),
        ORDER,
        0.5,
        NT,
        NTAU,
        5.0,
        HSTEP,
    );
    let make = |_: &str, s: f64| {
        let lattice = ring(4, -1.0, Coupling::constant(0.5 * s), 1.0);
        let model = holstein(&lattice, vec![quench(0.2 * s, 0.4 * s); 4], vec![1.0; 4]);
        Box::new(KPointHubbardHolstein::new(&model, NT, HSTEP)) as Box<dyn SelfEnergy>
    };
    check_own_base("3", &make, &run.ctx(), &|| run.greens(), &["hh"]);
}

/// The distances of case B2 at the scales `1`, `1 / 2` and `1 / 4` of
/// `lambda`: of the output and of the two-time self-energy of the one-shot
/// second Born on the Hartree-Fock base point from the self-consistent
/// second Born; `hf` and `born` build the two approximations at the scale.
fn hf_base(
    ctx: &SolverContext,
    greens: &impl Fn() -> GreenSet,
    hf: &impl Fn(f64) -> Box<dyn SelfEnergy>,
    born: &impl Fn(f64) -> Box<dyn SelfEnergy>,
) -> Distances {
    let mut output = [0.0; 3];
    let mut sigma = [0.0; 3];
    for (i, s) in [1.0, 0.5, 0.25].into_iter().enumerate() {
        let mut base = hf(s * LAMBDA);
        let (mut g_hf, mut sigma_hf) = (greens(), greens());
        solve_with_sigma(base.as_mut(), ctx, &mut g_hf, &mut sigma_hf, &mut |_| {}).unwrap();
        let mut sc = born(s * LAMBDA);
        let (mut g_sc, mut sigma_sc) = (greens(), greens());
        solve_with_sigma(sc.as_mut(), ctx, &mut g_sc, &mut sigma_sc, &mut |_| {}).unwrap();
        let mut os = born(s * LAMBDA);
        let (mut g, mut sigma_os) = (greens(), greens());
        evaluate_one_shot(os.as_mut(), ctx, &g_hf, &mut g, &mut sigma_os, &mut |_| {}).unwrap();
        output[i] = set_distance(&g, &g_sc);
        sigma[i] = set_distance(&sigma_os, &sigma_sc);
    }
    Distances {
        zero: 0.0,
        output,
        sigma,
    }
}

/// Reports case B2: the distances and their local exponents (the plan
/// asks for the report alone); the distances decrease with the couplings.
fn report_hf_base(name: &str, d: &Distances) {
    let exponent = |x: [f64; 3]| ((x[1] / x[2]).log2(), (x[0] / x[1]).log2());
    let (ge, gw) = exponent(d.output);
    let (se, sw) = exponent(d.sigma);
    eprintln!(
        "B2 {name}: |G - G_sc| {:.3e} / {:.3e} / {:.3e}, exponent {ge:.3} (the wide pair {gw:.3}); |Sigma - Sigma_sc| {:.3e} / {:.3e} / {:.3e}, exponent {se:.3} (the wide pair {sw:.3})",
        d.output[0], d.output[1], d.output[2], d.sigma[0], d.sigma[1], d.sigma[2]
    );
    assert!(
        d.output[2] < d.output[1] && d.output[1] < d.output[0],
        "B2 {name}: the distances of G do not decrease: {:?}",
        d.output
    );
    assert!(
        d.sigma[2] < d.sigma[1] && d.sigma[1] < d.sigma[0],
        "B2 {name}: the distances of Sigma do not decrease: {:?}",
        d.sigma
    );
}

/// Case B2 (V7 of the v4 plan, reported alone): the one-shot second Born
/// on the self-consistent Hartree-Fock trajectory against the
/// self-consistent second Born, on the ring of `N = 4` as a cluster and in
/// momentum space. The Hartree field of the base point is self-consistent,
/// so the first difference of `G` leaves the order `U^2` of the free base
/// point (S1).
#[test]
fn b2_hartree_fock_base_of_the_second_born() {
    let run = Run::with_grid(
        &ring_bonds(Coupling::constant(0.0), vec![]),
        ORDER,
        0.5,
        NT,
        NTAU,
        5.0,
        HSTEP,
    );
    let hf = |s: f64| cluster_approx(&ring_bonds(u_quench(s), vec![]), "hf", NT, HSTEP);
    let born = |s: f64| cluster_approx(&ring_bonds(u_quench(s), vec![]), "2b", NT, HSTEP);
    report_hf_base(
        "cluster",
        &hf_base(&run.ctx(), &|| run.greens(), &hf, &born),
    );
    let run = LatticeRun::with_grid(
        &ring_lattice(Coupling::constant(0.0), None),
        ORDER,
        0.5,
        NT,
        NTAU,
        5.0,
        HSTEP,
    );
    let hf = |s: f64| lattice_approx(&ring_lattice(u_quench(s), None), "hf", NT, HSTEP);
    let born = |s: f64| lattice_approx(&ring_lattice(u_quench(s), None), "2b", NT, HSTEP);
    report_hf_base(
        "lattice",
        &hf_base(&run.ctx(), &|| run.greens(), &hf, &born),
    );
}

/// The golden run: the ring of `N = 4` k points at `mu = 1`, the quench
/// `U: 0.5 -> 1`, the one-shot second Born, the solver order 4 on the
/// grid of the active test profile.
fn golden_run() -> (Lattice, GreenSet) {
    let lattice = ring(4, -1.0, u_quench(1.0), 1.0);
    let run = LatticeRun::new(&lattice, 4, 0.5);
    let mut approx = KPointSecondBorn::new(&lattice, run.contour.nt, HSTEP);
    let (_, g, _) = one_shot(&mut approx, &run.ctx(), || run.greens());
    (lattice, g)
}

/// The golden rows: `t`, `N (t)`, `Re G^R (t, 0)` and `Im G^< (t, t)` of
/// the first k point and spin per step.
fn golden_rows(lattice: &Lattice, g: &GreenSet) -> Vec<Vec<f64>> {
    let gb = g.get(KPointIdx(0), 0);
    (0..=grid().nt)
        .map(|t| {
            let gret = gb.ret.block(gb.ret.idx(t, 0))[0].re;
            let gless = gb.less.block(gb.less.idx(t, t))[0].im;
            vec![
                t as f64 * HSTEP,
                cell_particle_number(t, lattice, g),
                gret,
                gless,
            ]
        })
        .collect()
}

/// Case S8: the golden standard of the one-shot second Born of the active
/// test profile is reproduced.
#[test]
fn s8_golden_oneshot_2b_ring_quench() {
    let (lattice, g) = golden_run();
    let rows = golden_rows(&lattice, &g);
    let text = fs::read_to_string(golden_path("p13-oneshot-2b-ring-quench"))
        .expect("the golden standard is missing: run write_golden_oneshot_2b_ring_quench");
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
    eprintln!("S8: golden standard reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the active test profile (ignored; the file is
/// updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_oneshot_2b_ring_quench() {
    let (lattice, g) = golden_run();
    let path = golden_path("p13-oneshot-2b-ring-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "re_gret_t0", "im_gless_tt"],
        &golden_rows(&lattice, &g),
    )
    .unwrap();
}
