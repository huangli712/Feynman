//
// Project : QuYuan (曲院)
// File    : scripts/chain-tpp-vs-kb/src/main.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : development script: the particle-particle T-matrix against the
//           chain_tpp example of KadanoffBaym
//

//! Development script (report only): runs the `chain_tpp` example of
//! KadanoffBaym on a two-site chain and the T-matrix approximation of
//! Feynman in the particle-particle channel on the same chain, the same
//! grid and the same equations, and reports the largest deviation of the
//! site densities and of the energies over all time steps
//! (`docs/acceptance/p6-cases.md`, case K).
//!
//! *Remarks* : *Alignment*
//!
//! The chain example keeps one spin-symmetric component per site, where
//! `Phi = -i G_ij G_ij` is the pair bubble of `docs/theory/tpp.md`; the
//! ladder `(1 + Phi U) T = Phi` and the self-energy `i [U T U]_ij G_ji`
//! are the same equations. The alignment of the chemical potential, the
//! hopping and the Hartree term is that of `chain-2b-vs-kb`; the energies
//! of the example are per spin.
//!
//! *Remarks* : *Inputs*
//!
//! The inputs of the example are archived under `inputs/`, one file per
//! coupling and test parameter set of Feynman (`chain_tpp-u1-quick.toml`,
//! `chain_tpp-u1-release.toml`, `chain_tpp-u2-quick.toml`,
//! `chain_tpp-u2-release.toml`); the script takes the set from the command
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
use feynman::sigma::TMatrixPP;

use kadanoffbaym::types::MATSUBARA;

use util::{Run, Solved, ZeroSelfEnergy};

/// The directory of the script.
const HERE: &str = env!("CARGO_MANIFEST_DIR");

/// The KadanoffBaym repository.
const KB: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../KadanoffBaym");

/// The time step, the inverse temperature, the solver order and the bare
/// chemical potential of the comparison.
const H: f64 = 0.05;
const BETA: f64 = 5.0;
const ORDER: i64 = 4;
const MU: f64 = 0.0;

/// The test parameter set of the comparison from the command line
/// (`quick`, the default, or `release`): its name and the grid of Feynman.
fn profile() -> (&'static str, i64, i64) {
    match env::args().nth(1).as_deref() {
        None | Some("quick") => ("quick", 20, 24),
        Some("release") => ("release", 40, 64),
        Some(other) => panic!("usage: cargo run --release -- [quick|release], got {other}"),
    }
}

fn main() {
    let (profile, nt, ntau) = profile();
    println!("parameter set {profile}: nt = {nt}, ntau = {ntau}");
    for u in [1.0, 2.0] {
        compare(u, profile, nt, ntau);
    }
}

/// Runs both codes at the coupling `u` on the grid of the parameter set
/// and reports the deviations.
fn compare(u: f64, profile: &str, nt: i64, ntau: i64) {
    // the archived input of the example; its output goes to `inputs/out/`
    let config = Path::new(HERE)
        .join("inputs")
        .join(format!("chain_tpp-u{u}-{profile}.toml"));
    let out = config.parent().unwrap().join("out");
    let status = Command::new("cargo")
        .args([
            "run",
            "--release",
            "--example",
            "hubbard",
            "--",
            "chain_tpp",
        ])
        .arg(&config)
        .args(["--profile", "quick"])
        .current_dir(KB)
        .status()
        .expect("KadanoffBaym");
    assert!(status.success(), "the chain_tpp example failed at U = {u}");
    let occupation = read_table(&out.join("chain_tpp_occupation.dat"));
    let energies = read_table(&out.join("chain_tpp_energy.dat"));

    // Feynman: the free density per site and spin at the bare mu fixes
    // the chemical potential of the aligned equations
    let free = cluster(0.0, MU);
    let run = Run::with_grid(&free, ORDER, 1.0, nt, ntau, BETA, H);
    let mut zero = ZeroSelfEnergy;
    let (g_free, _) = run.solve(&mut zero);
    let n_free = density_matrix(g_free.get(util::K, 0), MATSUBARA).trace().re / 4.0;
    let mu = MU + u * n_free;
    let cluster = cluster(u, mu);
    let run = Run::with_grid(&cluster, ORDER, 0.5, nt, ntau, BETA, H);
    let mut tpp = TMatrixPP::new(&cluster, nt, H);
    let (g, sigma) = run.solve(&mut tpp);
    let s = Solved::new(&run, &g, &sigma, &|tstp| tpp.sigma_hartree_at(tstp).clone());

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
    println!(
        "U = {u}: n_bar = {n_free:.12}, mu of Feynman = {mu:.12}, steps compared: {}",
        occupation.len()
    );
    println!("  largest deviation of the site densities (per spin): {worst_n:.3e}");
    println!("  largest deviation of the energies (both spins):    {worst_e:.3e}");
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
