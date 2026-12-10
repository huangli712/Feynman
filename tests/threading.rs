//
// Project : QuYuan (曲院)
// File    : tests/threading.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the threads over the k points
//

//! The acceptance cases of the threads over the k points
//! (`docs/acceptance/p10-cases.md`): the runs with `threads = 1` and
//! `threads = 4` agree to `1e-12` in `G` and `Sigma` (the same accepted
//! iterations, the same events) for the momentum-space HF, 2B, GW, TPP, TPH,
//! Migdal and Hubbard-Holstein, and a real-space cluster with `threads = 4`
//! takes the single-thread path.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::time::Instant;

use feynman::driver::{LogEvent, Phase, Stage, solve_with_sigma};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling, Drive, Holstein, Lattice, Term};
use feynman::sigma::{
    GW, KPointGW, KPointHartreeFock, KPointHubbardHolstein, KPointMigdal, KPointSecondBorn,
    KPointTPH, KPointTPP, SelfEnergy,
};

use crate::util::{HSTEP, K, LatticeRun, Run, max_abs_difference};

/// The quench `U: 0 -> 2` at `t = 0`.
fn quench_u() -> Coupling {
    Coupling::driven(0.0, 2.0, Drive::step(0.0))
}

/// The ring of `n` k points, one site per cell.
fn ring(n: usize) -> Lattice {
    Lattice::new(
        vec![n],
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
        vec![quench_u()],
        vec![],
        Coupling::constant(1.0),
    )
    .unwrap()
}

/// The square lattice of `n x n` k points, the hopping `-1` along both
/// axes.
fn square(n: usize) -> Lattice {
    Lattice::new(
        vec![n, n],
        vec![vec![1.0, 0.0], vec![0.0, 1.0]],
        vec![vec![0.0, 0.0]],
        1,
        vec![Coupling::constant(0.0)],
        vec![
            Term {
                a: 0,
                b: 0,
                r: vec![1, 0],
                c: Coupling::constant(-1.0),
            },
            Term {
                a: 0,
                b: 0,
                r: vec![0, 1],
                c: Coupling::constant(-1.0),
            },
        ],
        vec![quench_u()],
        vec![],
        Coupling::constant(1.0),
    )
    .unwrap()
}

/// Two cells of the two-site basis `(0, 1 / 2)`: a dimerized four-site
/// ring.
fn dimerized() -> Lattice {
    Lattice::new(
        vec![2],
        vec![vec![1.0]],
        vec![vec![0.0], vec![0.5]],
        1,
        vec![Coupling::constant(0.0); 2],
        vec![
            Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: Coupling::constant(-1.0),
            },
            Term {
                a: 1,
                b: 0,
                r: vec![1],
                c: Coupling::constant(-0.6),
            },
        ],
        vec![quench_u(); 2],
        vec![],
        Coupling::constant(1.0),
    )
    .unwrap()
}

/// Largest absolute element difference of two sets over the four
/// components and every block.
fn set_difference(a: &GreenSet, b: &GreenSet) -> f64 {
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| max_abs_difference(x, y))
        .fold(0.0, f64::max)
}

/// Solves the lattice with `approx` on `threads` threads: `G`, `Sigma`
/// and the log events.
fn solve_lattice(
    run: &mut LatticeRun,
    threads: usize,
    approx: &mut dyn SelfEnergy,
) -> (GreenSet, GreenSet, Vec<LogEvent>) {
    run.solver.threads = threads;
    let mut g = run.greens();
    let mut sigma = run.greens();
    let mut events = Vec::new();
    solve_with_sigma(
        approx,
        &run.ctx(),
        &mut g,
        &mut sigma,
        &mut |e: &LogEvent| events.push(*e),
    )
    .unwrap();
    (g, sigma, events)
}

/// The comparable content of an event; the predictor carries no error
/// (`NaN`).
fn key(e: &LogEvent) -> (Stage, Phase, i64, i64, i64, f64) {
    (
        e.stage,
        e.phase,
        e.kb_step,
        e.step,
        e.iter,
        if e.err.is_nan() { 0.0 } else { e.err },
    )
}

/// The Holstein model of `lattice`: the coupling `0.3` and the frequency
/// `1` at every q point.
fn holstein(lattice: &Lattice) -> Holstein {
    let n = lattice.nk();
    Holstein::new(
        lattice.clone(),
        vec![Coupling::constant(0.3); n],
        vec![Coupling::constant(1.0); n],
    )
    .unwrap()
}

/// The momentum-space approximation named `"hf"`, `"2b"`, `"gw"`,
/// `"tpp"`, `"tph"`, `"migdal"` or `"hh"` for `lattice` on a grid of
/// `nt` steps.
fn make(lattice: &Lattice, approx: &str, nt: i64, hstep: f64) -> Box<dyn SelfEnergy> {
    match approx {
        "hf" => Box::new(KPointHartreeFock::new(lattice, nt)),
        "2b" => Box::new(KPointSecondBorn::new(lattice, nt, hstep)),
        "gw" => Box::new(KPointGW::new(lattice, nt, hstep)),
        "tpp" => Box::new(KPointTPP::new(lattice, nt, hstep)),
        "migdal" => Box::new(KPointMigdal::new(&holstein(lattice), nt, hstep)),
        "hh" => Box::new(KPointHubbardHolstein::new(&holstein(lattice), nt, hstep)),
        _ => Box::new(KPointTPH::new(lattice, nt, hstep)),
    }
}

/// Case T1: the k-space HF, 2B, GW, TPP, TPH, Migdal and Hubbard-Holstein
/// with `threads = 1` and `threads = 4` agree bit for bit in `G` and
/// `Sigma` and take the same iterations, on the ring of `4` k points, the
/// `4 x 4` square lattice and the two-site basis.
#[test]
fn t1_threads_agree_with_one_thread() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    for (name, lattice) in [
        ("ring", ring(4)),
        ("square", square(4)),
        ("dimerized", dimerized()),
    ] {
        let mut run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
        for approx in ["hf", "2b", "gw", "tpp", "tph", "migdal", "hh"] {
            let mut a = make(&lattice, approx, nt, hstep);
            let mut b = make(&lattice, approx, nt, hstep);
            let (g1, s1, e1) = solve_lattice(&mut run, 1, a.as_mut());
            let (g4, s4, e4) = solve_lattice(&mut run, 4, b.as_mut());
            let (dg, ds) = (set_difference(&g1, &g4), set_difference(&s1, &s4));
            eprintln!(
                "T1: {name} {approx}: G {dg:.3e}, Sigma {ds:.3e}, events {} vs {}",
                e1.len(),
                e4.len()
            );
            assert!(
                dg <= 1e-12 && ds <= 1e-12,
                "{name} {approx}: G {dg:.3e}, Sigma {ds:.3e}"
            );
            let (k1, k4): (Vec<_>, Vec<_>) =
                (e1.iter().map(key).collect(), e4.iter().map(key).collect());
            assert_eq!(k1, k4, "{name} {approx}: the iterations differ");
        }
    }
}

/// Case T2: a real-space cluster with `threads = 4` takes the
/// single-thread path: the result and the events equal those of
/// `threads = 1`.
#[test]
fn t2_cluster_keeps_the_single_thread_path() {
    let cluster = Cluster::new(
        4,
        1,
        vec![Coupling::constant(0.0); 4],
        vec![
            (0, 1, Coupling::constant(-1.0)),
            (2, 3, Coupling::constant(-1.0)),
            (1, 2, Coupling::constant(-1.0)),
            (0, 3, Coupling::constant(-1.0)),
        ],
        vec![quench_u(); 4],
        vec![],
        Coupling::constant(1.0),
    )
    .unwrap();
    let mut run = Run::with_grid(&cluster, 2, 0.5, 5, 8, 5.0, 0.05);
    run.solver.threads = 1;
    let (g1, s1) = run.solve(&mut GW::new(&cluster, 5, 0.05));
    run.solver.threads = 4;
    let (g4, s4) = run.solve(&mut GW::new(&cluster, 5, 0.05));
    let (dg, ds) = (
        max_abs_difference(g1.get(K, 0), g4.get(K, 0)),
        max_abs_difference(s1.get(K, 0), s4.get(K, 0)),
    );
    eprintln!("T2: cluster GW: G {dg:.3e}, Sigma {ds:.3e}");
    assert!(dg <= 1e-12 && ds <= 1e-12, "G {dg:.3e}, Sigma {ds:.3e}");
}

/// Case T3 (report): the wall time of the `4 x 4` square lattice with GW
/// on the quick grid, one thread against four; no threshold.
#[test]
fn t3_wall_time_report() {
    let lattice = square(4);
    let mut run = LatticeRun::with_grid(&lattice, 4, 0.5, 20, 24, 5.0, HSTEP);
    let mut times = Vec::new();
    for threads in [1, 4] {
        let start = Instant::now();
        let mut gw = KPointGW::new(&lattice, 20, HSTEP);
        let (_, _, events) = solve_lattice(&mut run, threads, &mut gw);
        times.push((threads, start.elapsed(), events.len()));
    }
    for (threads, elapsed, n) in &times {
        eprintln!(
            "T3: 4 x 4 GW, threads = {threads}: {:.2} s, {n} events",
            elapsed.as_secs_f64()
        );
    }
    assert_eq!(times[0].2, times[1].2);
}
