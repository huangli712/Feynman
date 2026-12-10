//
// Project : QuYuan (曲院)
// File    : scripts/lattice-gw-vs-kb/src/main.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : development script: the k-space GW against the gw example of
//           KadanoffBaym
//

//! Development script (report only): runs the `gw` example of
//! KadanoffBaym (a ring of `Nk` k points under a Peierls pulse) and the
//! momentum-space GW of Feynman on the same ring, grid and pulse, and
//! reports the largest deviation of the density, the energies and the two
//! currents over all time steps (`docs/acceptance/p9-cases.md`, case S).
//! At `U = V = 0` both codes propagate the free Green's function under
//! the pulse and must agree to the precision of the solver; the
//! interacting cases differ in the vertex convention (the example has no
//! spin structure) and are reported only. With `--check` the deviations
//! of the free case stand against the tolerance [`TOLERANCE`] and the
//! script exits with the code 1 when one exceeds it (the recorded
//! deviations of the free case are at most `5.0e-14`;
//! `docs/acceptance/kb-comparison.md`).
//!
//! *Remarks* : *Conventions*
//!
//! The observables of the example are per spin channel; the ones of
//! Feynman are summed over the spins and divided by two here. The k grid
//! of the example is Gamma-centered, the one of Feynman starts at Gamma;
//! the observables summed over the grid do not depend on the order.
//!
//! *Remarks* : *Inputs*
//!
//! The inputs of the example are archived under `inputs/`, one file per
//! couplings and test parameter set of Feynman (`gw-u0-v0-quick.toml`,
//! `gw-u0-v0-release.toml`, `gw-u1-v0.25-quick.toml`, ...); the script
//! takes the set from the command line (`quick`, the default, or
//! `release`), runs the example with the archived file and Feynman on the
//! same grid. The output of the example goes to `inputs/out/`
//! (KadanoffBaym resolves `dir` relative to the input file).

// the shared helpers of `util` are used in full by the other scripts
#![allow(dead_code, unused_imports)]

// the helpers of the integration tests, shared by the five scripts
#[path = "../../../tests/util/mod.rs"]
mod util;

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use kadanoffbaym::linalg::DenseMat;

use feynman::greens::SPIN;
use feynman::model::{Coupling, Lattice, Pulse, Term};
use feynman::observables::{
    cell_particle_number, current_peierls, current_plain, potential_energy, total_kinetic_energy,
};
use feynman::sigma::{KPointGW, KPointHartreeFock};

use util::LatticeRun;

/// The directory of the script.
const HERE: &str = env!("CARGO_MANIFEST_DIR");

/// The KadanoffBaym repository.
const KB: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../KadanoffBaym");

/// The k points, the time step, the inverse temperature, the solver order
/// and the bare chemical potential of the comparison.
const NK: usize = 4;
const H: f64 = 0.05;
const BETA: f64 = 5.0;
const ORDER: i64 = 4;
const MU: f64 = 0.0;

/// The tolerance of `--check`: far above the round-off of the recorded
/// deviations, far below the change of an equation, of the
/// discretization or of an observable.
const TOLERANCE: f64 = 1.0e-9;

/// The test parameter set of the comparison (`quick`, the default, or
/// `release`) and the `--check` flag from the command line: the name of
/// the set, the grid of Feynman and the flag.
fn arguments() -> (&'static str, i64, i64, bool) {
    let (mut profile, mut check) = (None, false);
    for arg in env::args().skip(1) {
        match arg.as_str() {
            "quick" => profile = Some("quick"),
            "release" => profile = Some("release"),
            "--check" => check = true,
            other => {
                panic!("usage: cargo run --release -- [quick|release] [--check], got {other}")
            }
        }
    }
    match profile {
        None | Some("quick") => ("quick", 20, 24, check),
        Some("release") => ("release", 40, 64, check),
        _ => unreachable!(),
    }
}

/// The pulse of both codes.
const PULSE: Pulse = Pulse {
    e0: 1.0,
    omega: 6.0,
    t0: 0.5,
    width: 0.25,
    axis: Vec::new(),
    table: None,
};

fn main() {
    let (profile, nt, ntau, check) = arguments();
    println!("parameter set {profile}: nt = {nt}, ntau = {ntau}");
    // the free case: the exact check of the pulse, the grid and the observables
    let free = compare(0.0, 0.0, "hf", profile, nt, ntau);
    // the interacting cases: report only
    compare(1.0, 0.25, "gw", profile, nt, ntau);
    compare(2.0, 0.25, "gw", profile, nt, ntau);
    if check {
        let passed = free.iter().all(|&x| x <= TOLERANCE);
        println!(
            "check of the free case against the tolerance {TOLERANCE:.0e}: {}",
            if passed { "pass" } else { "FAIL" }
        );
        if !passed {
            std::process::exit(1);
        }
    }
}

/// Runs both codes at the on-site `u` and the nearest-neighbour `v` on
/// the grid of the parameter set and reports the deviations: the five of
/// the density, the kinetic and the interaction energies and the two
/// currents; `approx` is the approximation of Feynman (`hf` or `gw`).
fn compare(u: f64, v: f64, approx: &str, profile: &str, nt: i64, ntau: i64) -> [f64; 5] {
    // the archived input of the example; its output goes to `inputs/out/`
    let config = Path::new(HERE)
        .join("inputs")
        .join(format!("gw-u{u}-v{v}-{profile}.toml"));
    let out = config.parent().unwrap().join("out");
    let status = Command::new("cargo")
        .args(["run", "--release", "--example", "gw", "--"])
        .arg(&config)
        .current_dir(KB)
        .status()
        .expect("KadanoffBaym");
    assert!(
        status.success(),
        "the gw example failed at U = {u}, V = {v}"
    );
    let rows = read_table(&out.join("gw_observables.dat"));

    // Feynman: the ring with the hopping -1, the on-site u and the
    // nearest-neighbour v, under the same pulse
    let lattice = Lattice::new(
        vec![NK],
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
        vec![Coupling::constant(u)],
        vec![Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: Coupling::constant(v),
        }],
        Coupling::constant(MU),
    )
    .unwrap()
    .with_pulse(PULSE);
    let run = LatticeRun::with_grid(&lattice, ORDER, 0.5, nt, ntau, BETA, H);
    let (nk, dt) = (lattice.nk(), H);
    // the observables per spin channel on the library steps 0..=nt
    let (mut n, mut ekin, mut epot, mut j_plain, mut j_peierls) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    {
        let mut hf = KPointHartreeFock::new(&lattice, nt);
        let mut gw = KPointGW::new(&lattice, nt, dt);
        let (g, sigma) = if approx == "hf" {
            run.solve(&mut hf)
        } else {
            run.solve(&mut gw)
        };
        let sigma_of: &dyn Fn(i64, usize, usize) -> DenseMat = if approx == "hf" {
            &|tstp, k, spin| hf.sigma_at(tstp, k, spin).clone()
        } else {
            &|tstp, k, spin| gw.sigma_at(tstp, k, spin).clone()
        };
        for tstp in 0..=nt {
            let blocks: Vec<DenseMat> = (0..nk)
                .flat_map(|k| (0..SPIN).map(move |spin| sigma_of(tstp, k, spin)))
                .collect();
            n.push(cell_particle_number(tstp, &lattice, &g) / 2.0);
            ekin.push(total_kinetic_energy(tstp, &lattice, &g, &run.a_field, dt) / 2.0);
            epot.push(
                potential_energy(tstp, &lattice, &g, &sigma, &blocks, &run.integ, BETA, dt) / 2.0,
            );
            j_plain.push(current_plain(tstp, &lattice, &g, dt) / 2.0);
            j_peierls.push(current_peierls(tstp, &lattice, &g, &run.a_field, dt) / 2.0);
        }
    }
    // the first row of the example is the Matsubara slot; its KB steps
    // 1..=nt + 1 are the library steps 0..=nt of Feynman
    let steps = (nt + 1) as usize;
    assert_eq!(
        rows.len(),
        steps + 1,
        "the example writes {} rows",
        rows.len()
    );
    let worst = |x: &[f64], col: usize| -> f64 {
        x.iter()
            .zip(rows.iter().skip(1))
            .map(|(a, row)| (a - row[col]).abs())
            .fold(0.0f64, f64::max)
    };
    let deviations = [
        worst(&n, 7),
        worst(&ekin, 4),
        worst(&epot, 5),
        worst(&j_plain, 8),
        worst(&j_peierls, 9),
    ];
    println!("U = {u}, V = {v} ({approx}): steps compared {steps}");
    println!(
        "  largest deviation of the density (per spin):        {:.3e}",
        deviations[0]
    );
    println!(
        "  largest deviation of the kinetic energy (per spin): {:.3e}",
        deviations[1]
    );
    println!(
        "  largest deviation of the interaction energy:        {:.3e}",
        deviations[2]
    );
    println!(
        "  largest deviation of the plain current:             {:.3e}",
        deviations[3]
    );
    println!(
        "  largest deviation of the Peierls-corrected current:  {:.3e}",
        deviations[4]
    );
    deviations
}

/// The numeric rows of the table of the example (`# ...` header).
fn read_table(path: &PathBuf) -> Vec<Vec<f64>> {
    fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect()
}
