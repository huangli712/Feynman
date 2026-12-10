//
// Project : QuYuan (曲院)
// File    : scripts/lattice-bench/src/main.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : development script: the wall time and peak memory of a
//           momentum-space run (PLAN.md 6.4)
//

//! Development script: solves the square lattice of `n x n` k points
//! (one site per cell, the hopping `-1` along both axes, the on-site `U`
//! of `1`, `mu = 0`) with a momentum-space approximation on the grid
//! `nt x ntau` of the solver order `order`, and prints the wall time of
//! the solve, after the estimate of the peak memory of the binary
//! (`memory.*`, V18 of the v5 plan); the peak resident memory is read
//! from `/usr/bin/time -v`.
//! The measurement case of PLAN.md 6.4 is `16 400 400 4 gw`; the memory
//! scales linearly with the number of k points. The phonon cases
//! `migdal` and `hh` take the Holstein model of the constant coupling
//! `0.3` and the frequency `1` at every q point.
//!
//! Usage: `cargo run --release -- <n> <nt> <ntau> <order> <hf|2b|gw|tpp|tph|migdal|hh> [threads]`

// the shared helpers of `util` are used in full by the other scripts
#![allow(dead_code, unused_imports)]

// the helpers of the integration tests, shared by the five scripts
#[path = "../../../tests/util/mod.rs"]
mod util;

use std::time::Instant;

use feynman::config::{Model, Overrides, Preset, parse, resolve};
use feynman::driver::{LogEvent, Phase, Stage, solve_with_sigma};
use feynman::greens::GreenSet;
use feynman::model::{Coupling, Holstein, Lattice, Term};
use feynman::run::memory::{self, MemoryEstimate};
use feynman::sigma::{
    KPointGW, KPointHartreeFock, KPointHubbardHolstein, KPointMigdal, KPointSecondBorn, KPointTPH,
    KPointTPP, SelfEnergy,
};

use util::LatticeRun;

/// Solves with the log of the driver: the time of the first predictor
/// event (the end of the Matsubara and start stages) and the number of
/// the iterations of the stages.
fn solve(run: &LatticeRun, approx: &mut dyn SelfEnergy) -> GreenSet {
    let start = Instant::now();
    let mut g = run.greens();
    let mut sigma = run.greens();
    let (mut first, mut counts) = (None, [0usize; 3]);
    solve_with_sigma(
        approx,
        &run.ctx(),
        &mut g,
        &mut sigma,
        &mut |e: &LogEvent| {
            if e.phase == Phase::Iteration {
                counts[match e.stage {
                    Stage::Matsubara => 0,
                    Stage::Start => 1,
                    Stage::Propagate => 2,
                }] += 1;
            }
            if e.stage == Stage::Propagate && first.is_none() {
                first = Some(start.elapsed());
            }
        },
    )
    .unwrap();
    let total = start.elapsed();
    println!(
        "stages: Matsubara + start {:.1} s ({} + {} iterations), propagation {:.1} s ({} corrector iterations)",
        first.unwrap_or(total).as_secs_f64(),
        counts[0],
        counts[1],
        (total - first.unwrap_or_default()).as_secs_f64(),
        counts[2]
    );
    g
}

/// The estimate of the peak memory of the run: the configuration of the
/// model of the script, resolved from its text and handed to the
/// estimator of the binary (V18 of the v5 plan); `None` when the text is
/// not admitted.
fn estimate(
    n: usize,
    nt: i64,
    ntau: i64,
    order: i64,
    approx: &str,
    threads: usize,
) -> Option<MemoryEstimate> {
    let hopping =
        "[{ oi = 0, oj = 0, r = [1, 0], t = -1.0 }, { oi = 0, oj = 0, r = [0, 1], t = -1.0 }]";
    let geometry = format!("nk = [{n}, {n}]\nhopping = {hopping}\n");
    // every other name solves GW, as the solve below does
    let name = match approx {
        "hf" | "2b" | "tpp" | "tph" => approx,
        _ => "gw",
    };
    let (model, table) = match approx {
        "migdal" => (
            Model::Holstein,
            format!("[holstein]\n{geometry}mu = 0.0\ng = 0.3\nomega = 1.0\n"),
        ),
        "hh" => (
            Model::HubbardHolstein,
            format!(
                "[hubbard-holstein]\napproximation = \"2b+migdal\"\n{geometry}u = [1.0]\n\
                 mu = 0.0\ng = 0.3\nomega = 1.0\n"
            ),
        ),
        _ => (
            Model::Lattice,
            format!("[lattice]\napproximation = \"{name}\"\n{geometry}u = [1.0]\nmu = 0.0\n"),
        ),
    };
    let text = format!(
        "{table}[solver]\nnt = {nt}\nntau = {ntau}\ntmax = {}\nbeta = 5.0\norder = {order}\n\
         threads = {threads}\n[output]\ndir = \"out/lattice-bench\"\n",
        0.05 * nt as f64
    );
    let config = resolve(
        &parse(&text).ok()?,
        model,
        Preset::Default,
        &Overrides::default(),
    )
    .ok()?;
    memory::estimate(&config)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    assert!(
        (5..=6).contains(&args.len()),
        "usage: lattice-bench <n> <nt> <ntau> <order> <hf|2b|gw|tpp|tph|migdal|hh> [threads]"
    );
    let n: usize = args[0].parse().unwrap();
    let (nt, ntau, order): (i64, i64, i64) = (
        args[1].parse().unwrap(),
        args[2].parse().unwrap(),
        args[3].parse().unwrap(),
    );
    let approx = args[4].as_str();
    let threads: usize = args.get(5).map(|t| t.parse().unwrap()).unwrap_or(1);
    let (beta, h) = (5.0, 0.05);
    let lattice = Lattice::new(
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
        vec![Coupling::constant(1.0)],
        vec![],
        Coupling::constant(0.0),
    )
    .unwrap();
    let mut run = LatticeRun::with_grid(&lattice, order, 0.5, nt, ntau, beta, h);
    run.solver.threads = threads;
    // the corrector loop of a 400-step grid sits at the rounding floor
    // 1e-12 of the change of the row: a tolerance above it
    run.solver.step_tol = 1e-10;
    println!(
        "n = {n} x {n} ({} k points), nt = {nt}, ntau = {ntau}, order = {order}, {approx}, threads = {threads}",
        lattice.nk()
    );
    // the estimate of the peak memory of the binary: the three `memory.`
    // lines of its summary, in GB
    if let Some(memory) = estimate(n, nt, ntau, order, approx, threads) {
        print!("{}", memory.summary(None));
    }
    let start = Instant::now();
    let holstein = || {
        let n = lattice.nk();
        Holstein::new(
            lattice.clone(),
            vec![Coupling::constant(0.3); n],
            vec![Coupling::constant(1.0); n],
        )
        .unwrap()
    };
    let g = match approx {
        "hf" => solve(&run, &mut KPointHartreeFock::new(&lattice, nt)),
        "2b" => solve(&run, &mut KPointSecondBorn::new(&lattice, nt, h)),
        "tpp" => solve(&run, &mut KPointTPP::new(&lattice, nt, h)),
        "tph" => solve(&run, &mut KPointTPH::new(&lattice, nt, h)),
        "migdal" => solve(&run, &mut KPointMigdal::new(&holstein(), nt, h)),
        "hh" => solve(&run, &mut KPointHubbardHolstein::new(&holstein(), nt, h)),
        _ => solve(&run, &mut KPointGW::new(&lattice, nt, h)),
    };
    let elapsed = start.elapsed();
    let n = feynman::observables::cell_particle_number(nt, &lattice, &g);
    println!(
        "solve: {:.3} s ({} Matsubara grid points), N(t_max) = {n:.12}",
        elapsed.as_secs_f64(),
        ntau
    );
}
