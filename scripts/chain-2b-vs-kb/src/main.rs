//
// Project : QuYuan (曲院)
// File    : scripts/chain-2b-vs-kb/src/main.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : development script: the second Born approximation against the
//           chain_2b example of KadanoffBaym
//

//! Development script (report only): runs the `chain_2b` example of
//! KadanoffBaym on a two-site chain and the second Born approximation of
//! Feynman on the same chain, the same grid and the same equations, and
//! reports the largest deviation of the site densities and of the
//! energies over all time steps (`docs/acceptance/p3-cases.md`, case K).
//! With `--check` the two deviations stand against the tolerance
//! [`TOLERANCE`] and the script exits with the code 1 when one exceeds
//! it (the recorded deviations are `2.3e-15` and `2.4e-14` on the quick
//! set, `4.3e-15` and `1.6e-14` on the release set;
//! `docs/acceptance/kb-comparison.md`).
//!
//! *Remarks* : *Alignment*
//!
//! The chain example keeps one spin-symmetric component per site and
//! shifts the chemical potential by `U n_bar`, `n_bar` the free density
//! per site and spin at the bare `MuChem`; the Hartree term `U rho_ii`
//! is added separately. The equations are those of Feynman with
//! `mu = MuChem + U n_bar`, a hopping of `-HoppingT` and a cluster with
//! no `V_ij` bond. The energies of the example are per spin.
//!
//! *Remarks* : *Inputs*
//!
//! The inputs of the example are archived under `inputs/`, one file per
//! coupling and test parameter set of Feynman (`chain_2b-quick.toml`,
//! `chain_2b-release.toml`); the script takes the set from the command
//! line (`quick`, the default, or `release`), runs the example with the
//! archived file and Feynman on the same grid. The output of the example
//! goes to `inputs/out/` (KadanoffBaym resolves `dir` relative to the
//! input file).

// the shared helpers of `util` are used in full by the other scripts
#![allow(dead_code, unused_imports)]

// the helpers of the integration tests, shared by the five scripts
#[path = "../../../tests/util/mod.rs"]
mod util;

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use kadanoffbaym::observables::density_matrix;

use feynman::model::{Cluster, Coupling};
use feynman::sigma::SecondBorn;
use util::ZeroSelfEnergy;

use kadanoffbaym::types::MATSUBARA;
use util::{Run, Solved};

/// The directory of the script.
const HERE: &str = env!("CARGO_MANIFEST_DIR");

/// The KadanoffBaym repository.
const KB: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../KadanoffBaym");

/// The time step, the inverse temperature, the solver order, the coupling
/// and the bare chemical potential of the comparison.
const H: f64 = 0.05;
const BETA: f64 = 5.0;
const ORDER: i64 = 4;
const U: f64 = 2.0;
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

fn main() {
    let (profile, nt, ntau, check) = arguments();
    println!("parameter set {profile}: nt = {nt}, ntau = {ntau}");
    // the archived input of the example; its output goes to `inputs/out/`
    let config = Path::new(HERE)
        .join("inputs")
        .join(format!("chain_2b-{profile}.toml"));
    let out = config.parent().unwrap().join("out");
    let status = Command::new("cargo")
        .args(["run", "--release", "--example", "hubbard", "--", "chain_2b"])
        .arg(&config)
        .args(["--profile", "quick"])
        .current_dir(KB)
        .status()
        .expect("KadanoffBaym");
    assert!(status.success(), "the chain_2b example failed");
    let occupation = read_table(&out.join("chain_2b_occupation.dat"));
    let energies = read_table(&out.join("chain_2b_energy.dat"));

    // Feynman: the free density per site and spin at the bare mu fixes
    // the chemical potential of the aligned equations
    let free = cluster(0.0, MU);
    let run = Run::with_grid(&free, ORDER, 1.0, nt, ntau, BETA, H);
    let mut zero = ZeroSelfEnergy;
    let (g_free, _) = run.solve(&mut zero);
    let n_free = density_matrix(g_free.get(util::K, 0), MATSUBARA).trace().re / 4.0;
    let mu = MU + U * n_free;
    println!("n_bar = {n_free:.12}, mu of Feynman = {mu:.12}");
    let cluster = cluster(U, mu);
    let run = Run::with_grid(&cluster, ORDER, 0.5, nt, ntau, BETA, H);
    let mut born = SecondBorn::new(&cluster, nt, H);
    let (g, sigma) = run.solve(&mut born);
    let s = Solved::new(&run, &g, &sigma, &|tstp| {
        born.sigma_hartree_at(tstp).clone()
    });

    let mut worst_n = 0.0f64;
    let mut worst_e = 0.0f64;
    for (k, row) in occupation.iter().enumerate() {
        let tstp = k as i64;
        let rho = density_matrix(g.get(util::K, 0), tstp);
        for i in 0..2 {
            let n = rho.get(2 * i, 2 * i).re;
            worst_n = worst_n.max((n - row[1 + i]).abs());
        }
        let e = &energies[k];
        // the energies of the example are per spin
        worst_e = worst_e.max((s.ekin[k] - 2.0 * e[1]).abs());
        worst_e = worst_e.max((s.epot[k] - 2.0 * e[2]).abs());
        worst_e = worst_e.max((s.etot[k] - 2.0 * e[3]).abs());
    }
    println!("steps compared: {}", occupation.len());
    println!("largest deviation of the site densities (per spin): {worst_n:.3e}");
    println!("largest deviation of the energies (both spins):    {worst_e:.3e}");
    if check {
        let passed = worst_n <= TOLERANCE && worst_e <= TOLERANCE;
        println!(
            "check against the tolerance {TOLERANCE:.0e}: {}",
            if passed { "pass" } else { "FAIL" }
        );
        if !passed {
            std::process::exit(1);
        }
    }
}

/// The two-site chain of the example: hopping `-t`, the on-site `u` on
/// both sites, `mu`.
fn cluster(u: f64, mu: f64) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(-1.0))],
        vec![Coupling::constant(u); 2],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// The numeric rows of a table of the examples (`# name ...` header).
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
