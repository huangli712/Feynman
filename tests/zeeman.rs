//
// Project : QuYuan (曲院)
// File    : tests/zeeman.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the Zeeman field
//

//! The acceptance cases of the Zeeman field (V9 of the v4 plan,
//! `docs/theory/hf.md`, section 1): the field `h_i (t)` shifts the
//! on-site energy of spin 0 by `- h_i` and of spin 1 by `+ h_i`, so a
//! positive field polarizes spin 0. The Hartree-Fock atom in the field is
//! the fixed point of the Hartree-Fock equations (Z1); the free lattice in
//! the field carries the Fermi functions of the spin-split band (Z2); at
//! zero coupling every approximation of a Zeeman atom and dimer is the
//! free propagation (Z3), and after the interaction quench the particle
//! number and the energy are conserved (Z4); the weak-coupling errors of
//! the site-spin densities against the exact diagonalization on the
//! asymmetric dimer in a field start at the expected order (Z5, with the
//! table of the total double occupancy); the two-orbital Kanamori dimer
//! with `U' = J = 0` in a field is the Hubbard dimer (Z6);
//! `spin_density.txt` and `momentum_density.txt` are non-trivial and sum
//! to the density (Z7); the momentum-space GW of a lattice in a field does
//! not depend on the number of threads (Z8); the polarization of Migdal
//! in a field is the bubble of the solved `G` summed over the spins (Z9);
//! the exact diagonalization carries the field (Z10); the rows of
//! `quasiparticle.txt` on a cluster and of `self_energy.txt` on a lattice
//! carry the two spins apart and follow the spin flip (Z11).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::f64::consts::PI;
use std::fs;
use std::path::Path;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, MATSUBARA, Sign};

use kadanoffbaym::io::fmt_g17;
use kadanoffbaym::observables::density_matrix;

use feynman::config::{Diag, Model, Overrides, Preset};
use feynman::ed::{HubbardModel, KanamoriModel, RealTimeEvolution, ThermalState};
use feynman::greens::{GreenSet, KPointIdx, QPointIdx, SPIN};
use feynman::kernels::{Pair, bubble1_step};
use feynman::model::{Cluster, Coupling, Drive};
use feynman::sigma::{
    Flex, GW, HartreeFock, KPointGW, KPointMigdal, KanamoriGW, KanamoriHartreeFock,
    KanamoriSecondBorn, KanamoriTPH, KanamoriTPP, SecondBorn, SelfEnergy, TMatrixPH, TMatrixPP,
    Toa,
};

use feynman::config::{Config, parse, resolve};

use feynman::run::execute;

use util::{LatticeRun, Run, Solved, ZeroSelfEnergy};

use util::{
    HSTEP, K, fixed, holstein, max_abs_difference, read_table, ring, scratch, site_density,
    total_double_occupancy,
};

/// The Hubbard atom of the on-site energy `eps`, the coupling `u`, `mu`,
/// in the field `h`.
fn atom(eps: f64, u: Coupling, mu: Coupling, h: f64) -> Cluster {
    Cluster::new(
        1,
        1,
        vec![Coupling::constant(eps)],
        vec![],
        vec![u],
        vec![],
        mu,
    )
    .unwrap()
    .with_zeeman(vec![Coupling::constant(h)])
    .unwrap()
}

/// The Hubbard dimer of the hopping `t`, the couplings `u` on both sites,
/// `mu`, in the field `h` on both sites.
fn dimer(t: f64, u: Coupling, mu: Coupling, h: f64) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(t))],
        vec![u; 2],
        vec![],
        mu,
    )
    .unwrap()
    .with_zeeman(vec![Coupling::constant(h); 2])
    .unwrap()
}

/// The occupation `n_{k sigma}` of the k point `k` at the step `tstp`.
fn k_occupation(g: &GreenSet, k: usize, spin: usize, tstp: i64) -> f64 {
    density_matrix(g.get(KPointIdx(k), spin), tstp).get(0, 0).re
}

/// The Fermi function at the inverse temperature `beta`.
fn fermi(x: f64, beta: f64) -> f64 {
    1.0 / (1.0 + (beta * x).exp())
}

/// An approximation of the tables.
#[derive(Clone, Copy)]
enum Approx {
    /// The second Born approximation.
    Born,

    /// GW.
    Gw,

    /// The T-matrix of the particle-particle channel.
    Tpp,

    /// The T-matrix of the particle-hole channel.
    Tph,

    /// FLEX.
    Flex,

    /// The third-order approximation.
    Toa,
}

impl Approx {
    /// The name in the tables.
    fn name(self) -> &'static str {
        match self {
            Approx::Born => "2b",
            Approx::Gw => "gw",
            Approx::Tpp => "tpp",
            Approx::Tph => "tph",
            Approx::Flex => "flex",
            Approx::Toa => "toa",
        }
    }
}

/// The approximations of the tables, in the order of their order.
const APPROXIMATIONS: [Approx; 6] = [
    Approx::Born,
    Approx::Gw,
    Approx::Tpp,
    Approx::Tph,
    Approx::Flex,
    Approx::Toa,
];

/// Solves `cluster` with the approximation that `new` builds on `run`:
/// `G`, the two-time self-energy and the observables, with the
/// instantaneous block `hartree` of the approximation.
fn run_with_hartree<A: SelfEnergy + 'static>(
    run: &Run,
    cluster: &Cluster,
    new: impl FnOnce(&Cluster, i64, f64) -> A,
    hartree: fn(&A, i64) -> &DenseMat,
) -> (GreenSet, GreenSet, Solved) {
    let mut approx = new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut approx);
    let s = Solved::new(run, &g, &sigma, &|tstp| hartree(&approx, tstp).clone());
    (g, sigma, s)
}

/// Solves `cluster` with `approx` on `run`: `G`, the two-time self-energy
/// and the observables.
fn solve(run: &Run, cluster: &Cluster, approx: Approx) -> (GreenSet, GreenSet, Solved) {
    match approx {
        Approx::Born => {
            run_with_hartree(run, cluster, SecondBorn::new, |a, t| a.sigma_hartree_at(t))
        }
        Approx::Gw => run_with_hartree(run, cluster, GW::new, |a, t| a.sigma_hartree_at(t)),
        Approx::Tpp => run_with_hartree(run, cluster, TMatrixPP::new, |a, t| a.sigma_hartree_at(t)),
        Approx::Tph => run_with_hartree(run, cluster, TMatrixPH::new, |a, t| a.sigma_hartree_at(t)),
        Approx::Flex => run_with_hartree(run, cluster, Flex::new, |a, t| a.sigma_hartree_at(t)),
        Approx::Toa => run_with_hartree(run, cluster, Toa::new, |a, t| a.sigma_hartree_at(t)),
    }
}

/// Resolves `text` as the model `model` with the output directory `dir`.
fn config(text: &str, dir: &Path, model: Model) -> Result<Config, Vec<Diag>> {
    resolve(
        &parse(text).unwrap(),
        model,
        Preset::Default,
        &Overrides {
            threads: None,
            output_dir: Some(dir.display().to_string()),
        },
    )
}

/// Case Z1: the Hubbard atom in the field `h` under Hartree-Fock: the
/// spin densities are the fixed point of the Hartree-Fock equations,
/// `n_sigma = f (eps_sigma + U n_-sigma - mu)` with `eps_0 = eps - h` and
/// `eps_1 = eps + h`: the Matsubara densities to `1e-10` and the
/// real-time ones up to the truncation error of the propagation. A
/// positive field polarizes spin 0.
#[test]
fn z1_hartree_fock_atom_is_the_fixed_point() {
    let (eps, u, mu, h) = (0.3, 1.5, 0.6, 0.4);
    let cluster = atom(eps, Coupling::constant(u), Coupling::constant(mu), h);
    let run = Run::new(&cluster, 2, 0.5);
    let (g, _) = run.solve(&mut HartreeFock::new(&cluster, run.contour.nt));
    let beta = run.contour.beta;
    let (mut n0, mut n1) = (0.5, 0.5);
    for _ in 0..1000 {
        let next = (
            fermi(eps - h + u * n1 - mu, beta),
            fermi(eps + h + u * n0 - mu, beta),
        );
        let done = (next.0 - n0).abs() < 1e-16 && (next.1 - n1).abs() < 1e-16;
        (n0, n1) = next;
        if done {
            break;
        }
    }
    let (mut worst_m, mut worst_t) = (0.0f64, 0.0f64);
    for tstp in MATSUBARA..=run.contour.nt {
        let d = (site_density(&g, tstp, 0, 0) - n0)
            .abs()
            .max((site_density(&g, tstp, 0, 1) - n1).abs());
        if tstp == MATSUBARA {
            worst_m = d;
        } else {
            worst_t = worst_t.max(d);
        }
    }
    eprintln!(
        "Z1: the fixed point n_0 {n0:.9}, n_1 {n1:.9}; the run: Matsubara {worst_m:.3e}, real time {worst_t:.3e}"
    );
    assert!(
        n0 - n1 > 0.2,
        "the field does not polarize spin 0: {n0} {n1}"
    );
    assert!(worst_m <= 1e-10, "the Matsubara densities: {worst_m:.3e}");
    assert!(worst_t <= 2e-3, "the real-time densities: {worst_t:.3e}");
}

/// Case Z2: the free ring of `N = 4` in the field `h` carries the Fermi
/// functions of the spin-split band,
/// `n_{k sigma} = f (eps_k + (2 sigma - 1) h - mu)` with
/// `eps_k = 2 t cos k` (spin 0 at `eps_k - h`): on the Matsubara axis to
/// `1e-10`, in real time up to the quadrature and the propagation error
/// of the grid (S2-2 without the field), with a split between the spins.
#[test]
fn z2_free_lattice_occupations_are_the_fermi_functions() {
    let (n, t, h, mu) = (4usize, -1.0, 0.4, 0.3);
    let lattice = ring(n, t, Coupling::constant(0.0), mu)
        .with_zeeman(vec![Coupling::constant(h)])
        .unwrap();
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, 20, 128, 5.0, HSTEP);
    let (g, _) = run.solve(&mut ZeroSelfEnergy);
    let beta = run.contour.beta;
    let (mut worst_m, mut worst_t, mut split) = (0.0f64, 0.0f64, f64::NEG_INFINITY);
    for k in 0..n {
        let eps = 2.0 * t * (2.0 * PI * k as f64 / n as f64).cos();
        for spin in 0..SPIN {
            let exact = fermi(eps + (2.0 * spin as f64 - 1.0) * h - mu, beta);
            for tstp in MATSUBARA..=run.contour.nt {
                let d = (k_occupation(&g, k, spin, tstp) - exact).abs();
                if tstp == MATSUBARA {
                    worst_m = worst_m.max(d);
                } else {
                    worst_t = worst_t.max(d);
                }
            }
        }
        split = split.max(k_occupation(&g, k, 0, MATSUBARA) - k_occupation(&g, k, 1, MATSUBARA));
    }
    eprintln!(
        "Z2: |n (k, sigma) - f|: Matsubara {worst_m:.3e}, real time {worst_t:.3e}; the largest split {split:.6}"
    );
    assert!(worst_m <= 1e-10, "the Matsubara occupations: {worst_m:.3e}");
    assert!(worst_t <= 1e-4, "the real-time occupations: {worst_t:.3e}");
    assert!(split > 0.1, "the field does not split the spins: {split}");
}

/// Case Z3: at `U = 0` every approximation of the Zeeman atom and of the
/// Zeeman dimer is the free propagation: `G` within `1e-13`, the two-time
/// self-energy zero.
#[test]
fn z3_zero_coupling_is_the_free_solution() {
    let atom = atom(0.3, Coupling::constant(0.0), Coupling::constant(0.6), 0.4);
    let dimer = dimer(1.0, Coupling::constant(0.0), Coupling::constant(0.8), -0.3);
    for (name, cluster) in [("atom", &atom), ("dimer", &dimer)] {
        let run = Run::new(cluster, 2, 0.5);
        let (g0, _) = run.solve(&mut ZeroSelfEnergy);
        let zeros = run.greens();
        for approx in APPROXIMATIONS {
            let (g, sigma, _) = solve(&run, cluster, approx);
            let dg = max_abs_difference(g.get(K, 0), g0.get(K, 0));
            let ds = max_abs_difference(sigma.get(K, 0), zeros.get(K, 0));
            eprintln!("Z3: {name}, {}: G {dg:.3e}, Sigma {ds:.3e}", approx.name());
            assert!(
                dg <= 1e-13 && ds <= 1e-15,
                "{name}, {}: G {dg:.3e}, Sigma {ds:.3e}",
                approx.name()
            );
        }
    }
}

/// Case Z4: after the interaction quench `U: 0 -> 1.5` at `t = 0` of the
/// Zeeman dimer (`mu = 1`, `h = 0.4`) and of the Zeeman atom
/// (`mu = 0.5`, `h = - 0.3`) the particle number and the total energy per
/// particle stay at their values after the drive, within the truncation
/// error of the solver, under every approximation of the tables.
#[test]
fn z4_conservation_after_the_quench() {
    let quench = Coupling::driven(0.0, 1.5, Drive::step(0.0));
    let dimer = dimer(1.0, quench.clone(), Coupling::constant(1.0), 0.4);
    let atom = atom(0.0, quench, Coupling::constant(0.5), -0.3);
    for (name, cluster) in [("dimer", &dimer), ("atom", &atom)] {
        let run = Run::new(cluster, 2, 0.5);
        for approx in APPROXIMATIONS {
            let (_, _, s) = solve(&run, cluster, approx);
            let (dn, de) = s.conservation(run.contour.dt(), 0.0);
            eprintln!(
                "Z4: {name}, {}: |dN|/N {dn:.3e}, |dE|/N {de:.3e}",
                approx.name()
            );
            assert!(
                dn <= 5e-3 && de <= 5e-3,
                "{name}, {}: |dN|/N {dn:.3e}, |dE|/N {de:.3e}",
                approx.name()
            );
        }
    }
}

/// The directory of the approximation-error tables.
const ERROR_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/v4/zeeman"
);

/// The asymmetric dimer of the common input (the on-site energies
/// `- 0.4` and `0.6`, the hopping `1`, `mu = 0.1`) in the field
/// `(h0, h1)`, after the quench `U: 0 -> u` at `t = 0`.
fn asymmetric(u: f64, h0: f64, h1: f64) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(-0.4), Coupling::constant(0.6)],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![Coupling::driven(0.0, u, Drive::step(0.0)); 2],
        vec![],
        Coupling::constant(0.1),
    )
    .unwrap()
    .with_zeeman(vec![Coupling::constant(h0), Coupling::constant(h1)])
    .unwrap()
}

/// The exact-diagonalization models of the asymmetric dimer in the field
/// `(h0, h1)`: the initial state and the quenched Hamiltonian.
fn ed_models(u: f64, h0: f64, h1: f64) -> (HubbardModel, HubbardModel) {
    let (sites, hopping, field) = (vec![-0.4, 0.6], vec![(0, 1, 1.0)], vec![h0, h1]);
    (
        HubbardModel::new(2, sites.clone(), hopping.clone(), vec![0.0; 2], 0.1)
            .with_zeeman(field.clone()),
        HubbardModel::new(2, sites, hopping, vec![u; 2], 0.1).with_zeeman(field),
    )
}

/// Case Z5: the weak-coupling errors of the site-spin densities on the
/// asymmetric dimer in the field `(0.3, - 0.2)` after the quench
/// `U: 0 -> u`, against the exact diagonalization, at
/// `u = 0.5, 0.25, 0.125`: the exponent `log2 (e (u) / e (u / 2))` is
/// close to `3` for the second Born, GW and the two T-matrices (correct
/// through `U^2`) and close to `4` for FLEX and TOA (through `U^3`), the
/// limits of the case E2 of the approximation suites without the field.
/// The total double occupancy, a two-body observable, is recorded for the
/// second Born, FLEX and TOA; the table is written to the report
/// directory.
#[test]
fn z5_weak_coupling_errors_against_ed() {
    fs::create_dir_all(ERROR_DIR).unwrap();
    let couplings = [0.5, 0.25, 0.125];
    let (h0, h1) = (0.3, -0.2);
    let mut text = String::from("# case U approximation error\n");
    // [approximation][coupling], and the double occupancy of the second
    // Born, FLEX and TOA
    let mut error = [[0.0f64; 3]; 6];
    let mut double = [[0.0f64; 3]; 3];
    for (a, approx) in APPROXIMATIONS.into_iter().enumerate() {
        for (k, u) in couplings.into_iter().enumerate() {
            let cluster = asymmetric(u, h0, h1);
            // the grid of the case E2 of the approximation suites: the
            // solver order 4, whose truncation error lies below the
            // smallest coupling of the table
            let run = Run::with_grid(&cluster, 4, 0.5, 20, 24, 5.0, HSTEP);
            let (g, _, s) = solve(&run, &cluster, approx);
            let (model0, model1) = ed_models(u, h0, h1);
            let evolution = RealTimeEvolution::new(&model0, &model1, run.contour.beta);
            let mut worst = 0.0f64;
            for tstp in 0..=run.contour.nt {
                let t = tstp as f64 * run.contour.dt();
                for i in 0..2 {
                    for sigma in 0..2 {
                        let found = site_density(&g, tstp, i, sigma);
                        let exact = evolution.density(&model1, i, sigma, t);
                        worst = worst.max((found - exact).abs());
                    }
                }
            }
            error[a][k] = worst;
            text.push_str(&format!(
                "asymmetric-dimer-spin-density {} {} {}\n",
                fmt_g17(u),
                approx.name(),
                fmt_g17(worst)
            ));
            let recorded = match approx {
                Approx::Born => Some(0),
                Approx::Flex => Some(1),
                Approx::Toa => Some(2),
                _ => None,
            };
            if let Some(d) = recorded {
                let mut worst = 0.0f64;
                for tstp in 0..=run.contour.nt {
                    let t = tstp as f64 * run.contour.dt();
                    let exact: f64 = (0..2)
                        .map(|i| evolution.double_occupancy(&model1, i, t))
                        .sum();
                    let found = total_double_occupancy(&cluster, &run, &s, tstp);
                    worst = worst.max(found.map_or(0.0, |x| (x - exact).abs()));
                }
                double[d][k] = worst;
                text.push_str(&format!(
                    "asymmetric-dimer-double {} {} {}\n",
                    fmt_g17(u),
                    approx.name(),
                    fmt_g17(worst)
                ));
            }
        }
    }
    let exponent = |e: [f64; 3], k: usize| (e[k - 1] / e[k]).log2();
    text.push_str("# case U approximation exponent: log2 (error (U) / error (U / 2))\n");
    for (a, approx) in APPROXIMATIONS.into_iter().enumerate() {
        for (k, &u) in couplings.iter().enumerate() {
            eprintln!(
                "Z5: U = {u}: {} spin-density error {:.6e}, double occupancy {:.6e}",
                approx.name(),
                error[a][k],
                [Some(0), None, None, None, Some(1), Some(2)][a].map_or(f64::NAN, |d| double[d][k])
            );
        }
        for (k, &u) in couplings.iter().enumerate().skip(1) {
            let x = exponent(error[a], k);
            text.push_str(&format!(
                "asymmetric-dimer-spin-density-exponent {} {} {}\n",
                fmt_g17(u),
                approx.name(),
                fmt_g17(x)
            ));
            eprintln!("Z5: U = {u}: {} exponent {x:.4}", approx.name());
        }
    }
    for (d, name) in ["2b", "flex", "toa"].into_iter().enumerate() {
        for (k, &u) in couplings.iter().enumerate().skip(1) {
            text.push_str(&format!(
                "asymmetric-dimer-double-exponent {} {} {}\n",
                fmt_g17(u),
                name,
                fmt_g17(exponent(double[d], k))
            ));
        }
    }
    fs::write(Path::new(ERROR_DIR).join("weak-coupling.txt"), text).unwrap();

    for (a, approx) in APPROXIMATIONS.into_iter().enumerate() {
        for (k, &u) in couplings.iter().enumerate().skip(1) {
            let x = exponent(error[a], k);
            let limit = if a >= 4 { 3.5..=5.0 } else { 2.7..=3.6 };
            assert!(
                limit.contains(&x),
                "U = {u}, {}: exponent {x:.4}",
                approx.name()
            );
        }
    }
}

/// The site-orbitals of the two-orbital dimer that belong to one orbital
/// of the Hubbard dimer, on the dense spin-orbital index `2 m + sigma`.
const ORBITALS: [[usize; 4]; 2] = [[0, 1, 4, 5], [2, 3, 6, 7]];

/// The largest violation of the decoupled orbitals in two blocks of the
/// same component and step: the `8 x 8` block `kb` of the two-orbital
/// dimer, restricted to an orbital, against the `4 x 4` block `hb` of the
/// single-orbital dimer, and the elements between the two orbitals of
/// `kb` against zero.
fn orbital_block_difference(kb: &[Complex], hb: &[Complex]) -> f64 {
    let mut worst = 0.0f64;
    for map in &ORBITALS {
        for (a, &i) in map.iter().enumerate() {
            for (b, &j) in map.iter().enumerate() {
                worst = worst.max((kb[i * 8 + j] - hb[a * 4 + b]).abs());
            }
        }
    }
    for i in 0..8 {
        for j in 0..8 {
            let coupled = ORBITALS.iter().any(|m| m.contains(&i) && m.contains(&j));
            if !coupled {
                worst = worst.max(kb[i * 8 + j].abs());
            }
        }
    }
    worst
}

/// The largest violation of the decoupled orbitals in two Green's
/// functions at every component and step, as `orbital_block_difference`.
fn orbital_components_difference(run: &Run, gk: &GreenSet, gh: &GreenSet) -> f64 {
    let (nt, ntau) = (run.contour.nt, run.contour.ntau);
    let mut worst = 0.0f64;
    for (k, h) in gk.iter().zip(gh.iter()) {
        for r in 0..=ntau {
            worst = worst.max(orbital_block_difference(
                k.mat.block(r as usize),
                h.mat.block(r as usize),
            ));
        }
        for t in 0..=nt {
            for j in 0..=t {
                worst = worst.max(orbital_block_difference(
                    k.ret.block(k.ret.idx(t, j)),
                    h.ret.block(h.ret.idx(t, j)),
                ));
                worst = worst.max(orbital_block_difference(
                    k.less.block(k.less.idx(j, t)),
                    h.less.block(h.less.idx(j, t)),
                ));
            }
            for r in 0..=ntau {
                worst = worst.max(orbital_block_difference(
                    k.lmix.block(k.lmix.idx(t, r)),
                    h.lmix.block(h.lmix.idx(t, r)),
                ));
            }
        }
    }
    worst
}

/// Case Z6 (K2 with the field): the two-orbital dimer with `U' = J = 0`
/// in the field `h` on every site-orbital is the Hubbard dimer in the
/// field `h`: on the quench `U: 0 -> 2` at `mu = 1` on a short grid every
/// component of `G` agrees orbital by orbital, under Hartree-Fock, the
/// second Born, GW and the two T-matrices of the Kanamori vertex and of
/// the on-site `U`.
#[test]
fn z6_kanamori_at_zero_up_and_j_is_hubbard() {
    let (t, h, mu, nt) = (1.0, 0.4, 1.0, 5);
    let u = Coupling::driven(0.0, 2.0, Drive::step(0.0));
    let zero = || Coupling::constant(0.0);
    let field = || Coupling::constant(h);
    let kanamori = Cluster::new(
        2,
        2,
        vec![zero(); 4],
        vec![(0, 2, Coupling::constant(t)), (1, 3, Coupling::constant(t))],
        vec![u.clone(); 4],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
    .with_kanamori(vec![zero(); 4], vec![zero(); 4])
    .unwrap()
    .with_zeeman(vec![field(); 4])
    .unwrap();
    let hubbard = Cluster::new(
        2,
        1,
        vec![zero(); 2],
        vec![(0, 1, Coupling::constant(t))],
        vec![u; 2],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
    .with_zeeman(vec![field(); 2])
    .unwrap();
    let run_k = Run::with_grid(&kanamori, 2, 0.5, nt, 24, 5.0, HSTEP);
    let run_h = Run::with_grid(&hubbard, 2, 0.5, nt, 24, 5.0, HSTEP);
    let (dt, worst) = (run_k.contour.dt(), f64::max);

    let (gk, _) = run_k.solve(&mut KanamoriHartreeFock::new(&kanamori, nt, dt));
    let (gh, _) = run_h.solve(&mut HartreeFock::new(&hubbard, nt));
    let diff_hf = orbital_components_difference(&run_k, &gk, &gh);

    let (gk, _) = run_k.solve(&mut KanamoriSecondBorn::new(&kanamori, nt, dt));
    let (gh, _) = run_h.solve(&mut SecondBorn::new(&hubbard, nt, dt));
    let diff_2b = orbital_components_difference(&run_k, &gk, &gh);

    let (gk, _) = run_k.solve(&mut KanamoriGW::new(&kanamori, nt, dt));
    let (gh, _) = run_h.solve(&mut GW::new(&hubbard, nt, dt));
    let diff_gw = orbital_components_difference(&run_k, &gk, &gh);

    let (gk, _) = run_k.solve(&mut KanamoriTPP::new(&kanamori, nt, dt));
    let (gh, _) = run_h.solve(&mut TMatrixPP::new(&hubbard, nt, dt));
    let diff_tpp = orbital_components_difference(&run_k, &gk, &gh);

    let (gk, _) = run_k.solve(&mut KanamoriTPH::new(&kanamori, nt, dt));
    let (gh, _) = run_h.solve(&mut TMatrixPH::new(&hubbard, nt, dt));
    let diff_tph = orbital_components_difference(&run_k, &gk, &gh);

    // the field acts on both models alike: the Kanamori densities split
    let (n0, n1) = (
        site_density(&gk, MATSUBARA, 0, 0),
        site_density(&gk, MATSUBARA, 0, 1),
    );
    eprintln!(
        "Z6: against the Hubbard dimer in the field: HF {diff_hf:.3e}, 2B {diff_2b:.3e}, GW {diff_gw:.3e}, TPP {diff_tpp:.3e}, TPH {diff_tph:.3e}; n_0 - n_1 at site 0 {:+.6}",
        n0 - n1
    );
    assert!(
        worst(
            diff_hf,
            worst(diff_2b, worst(diff_gw, worst(diff_tpp, diff_tph)))
        ) <= 1e-10,
        "the decoupled orbitals in the field are not the Hubbard chains"
    );
    assert!((n0 - n1).abs() > 0.05, "the field does not act: {n0} {n1}");
}

/// Case Z7: `spin_density.txt` of the dimer in the field `(0.4, - 0.2)`
/// under the second Born is `# t site orb spin n`: the two spins apart,
/// their sum the site-orbital density of `density.txt`. On the free ring
/// of four cells in the field `0.4`, `momentum_density.txt`
/// (`# t k spin n`) sums over the k points to the cell density per spin
/// of `spin_density.txt` (`# t spin n`), and every occupation is the
/// Fermi function of the spin-split band.
#[test]
fn z7_spin_and_momentum_density_files() {
    let dir = scratch("zeeman-cluster");
    let text = "[cluster]\nsites = 2\norbitals = 1\nonsite = [0.0, 0.0]\n\
                hopping = [{ i = 0, j = 1, t = 1.0 }]\nu = [1.0, 1.0]\nmu = 1.0\n\
                zeeman = [0.4, -0.2]\napproximation = \"2b\"\n[solver]\nnt = 10\n\
                ntau = 64\ntmax = 0.5\nbeta = 5.0\norder = 2\nthreads = 2\n\
                [observables]\nlist = [\"spin_density\"]\n";
    execute(&config(text, &dir, Model::Cluster).unwrap(), &mut |_| {}).unwrap();
    let density = read_table(&dir.join("density.txt"));
    let spin = read_table(&dir.join("spin_density.txt"));
    assert_eq!(density.len(), 11);
    assert_eq!(spin.len(), 11 * 2 * 2);
    let mut split = f64::INFINITY;
    for i in 0..11 {
        for site in 0..2 {
            let (a, b) = (&spin[4 * i + 2 * site], &spin[4 * i + 2 * site + 1]);
            assert_eq!((a[1], a[2], a[3]), (site as f64, 0.0, 0.0));
            assert!(
                (a[4] + b[4] - density[i][1 + site]).abs() <= 1e-12,
                "step {i}, site {site}: {} + {} vs {}",
                a[4],
                b[4],
                density[i][1 + site]
            );
            split = split.min((a[4] - b[4]).abs());
        }
    }
    eprintln!("Z7: the cluster: the smallest spin split {split:.6}");
    assert!(split > 0.02, "the field does not split the spins: {split}");
    let _ = fs::remove_dir_all(&dir);

    let (n, nk, h, mu) = (11usize, 4usize, 0.4, 0.3);
    let dir = scratch("zeeman-lattice");
    let text = "[lattice]\nnk = [4]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                u = [0.0]\nmu = 0.3\nzeeman = 0.4\n[solver]\nnt = 10\nntau = 128\n\
                tmax = 0.5\nbeta = 5.0\norder = 4\nthreads = 2\n[observables]\n\
                list = [\"spin_density\", \"momentum_density\"]\n";
    execute(&config(text, &dir, Model::Lattice).unwrap(), &mut |_| {}).unwrap();
    let cell_spin = read_table(&dir.join("spin_density.txt"));
    let momentum = read_table(&dir.join("momentum_density.txt"));
    assert_eq!(cell_spin.len(), n * 2);
    assert_eq!(momentum.len(), n * nk * 2);
    let (mut worst, mut split) = (0.0f64, 0.0f64);
    for i in 0..n {
        for sigma in 0..2 {
            let of_step = &momentum[i * nk * 2..(i + 1) * nk * 2];
            let k_sum: f64 = of_step
                .iter()
                .filter(|r| r[2] == sigma as f64)
                .map(|r| r[3])
                .sum::<f64>()
                / nk as f64;
            assert!(
                (k_sum - cell_spin[2 * i + sigma][2]).abs() <= 1e-12,
                "step {i}, spin {sigma}: {k_sum} vs {}",
                cell_spin[2 * i + sigma][2]
            );
            for r in of_step.iter().filter(|r| r[2] == sigma as f64) {
                let eps = -2.0 * (2.0 * PI * r[1] / nk as f64).cos();
                worst =
                    worst.max((r[3] - fermi(eps + (2.0 * sigma as f64 - 1.0) * h - mu, 5.0)).abs());
            }
        }
        split = split.max(cell_spin[2 * i][2] - cell_spin[2 * i + 1][2]);
    }
    eprintln!("Z7: the lattice: |n (k, sigma) - f| {worst:.3e}, the split of the cell {split:.6}");
    assert!(
        worst <= 1e-4,
        "the occupations against the Fermi functions: {worst:.3e}"
    );
    assert!(split > 0.05, "the field does not split the cell: {split}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case Z8: the momentum-space GW of the ring of four cells in the field
/// `h = 0.4` (`U = 2`, the quench `U: 0 -> 2` at `mu = 1`) with one and
/// with two threads: the same `G` and the same `Sigma`, k point by k
/// point and spin by spin.
#[test]
fn z8_lattice_gw_threads_are_equivalent() {
    let nt = 10;
    let lattice = ring(4, -1.0, Coupling::driven(0.0, 2.0, Drive::step(0.0)), 1.0)
        .with_zeeman(vec![Coupling::constant(0.4)])
        .unwrap();
    let mut run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, 64, 5.0, HSTEP);
    let mut results = Vec::new();
    for threads in [1usize, 2] {
        run.solver.threads = threads;
        results.push(run.solve(&mut KPointGW::new(&lattice, nt, HSTEP)));
    }
    let mut worst = 0.0f64;
    for k in 0..lattice.nk() {
        for spin in 0..SPIN {
            let index = KPointIdx(k);
            worst = worst.max(max_abs_difference(
                results[0].0.get(index, spin),
                results[1].0.get(index, spin),
            ));
            worst = worst.max(max_abs_difference(
                results[0].1.get(index, spin),
                results[1].1.get(index, spin),
            ));
        }
    }
    eprintln!("Z8: one against two threads: {worst:.3e}");
    assert!(worst <= 1e-13, "the threads differ: {worst:.3e}");
}

/// Scales every element of the bosonic function `x` by the vertex
/// product `g (first) g (second)` of the two time arguments of its
/// block; `g` takes the library step, `- 1` the Matsubara component.
fn scale(x: &mut ContourGreen, nt: i64, ntau: i64, g: impl Fn(i64) -> f64) {
    for r in 0..=ntau {
        let s = Complex::new(g(MATSUBARA) * g(MATSUBARA), 0.0);
        for z in x.mat.block_mut(r as usize) {
            *z *= s;
        }
    }
    for t in 0..=nt {
        for j in 0..=t {
            let s = Complex::new(g(t) * g(j), 0.0);
            for z in x.ret.block_mut(x.ret.idx(t, j)) {
                *z *= s;
            }
            for z in x.less.block_mut(x.less.idx(j, t)) {
                *z *= s;
            }
        }
        for r in 0..=ntau {
            let s = Complex::new(g(t) * g(MATSUBARA), 0.0);
            for z in x.lmix.block_mut(x.lmix.idx(t, r)) {
                *z *= s;
            }
        }
    }
}

/// Case Z9: Migdal on the Holstein ring of four cells in the field
/// `h = 0.4` (`g = 0.3`, `omega = 1`, `mu = 1`): the polarization
/// `Pi_q = g_q g_q' sum_sigma P_{q sigma}` the approximation keeps is
/// the bubble of the solved `G` summed over the two spins, at every
/// component and step; the solved state is spin-split.
#[test]
fn z9_migdal_polarization_sums_the_spins() {
    let (nt, ntau) = (6, 64);
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0)
        .with_zeeman(vec![Coupling::constant(0.4)])
        .unwrap();
    let model = holstein(&lattice, vec![Coupling::constant(0.3); 4], vec![1.0; 4]);
    let run = LatticeRun::with_grid(model.lattice(), 2, 0.5, nt, ntau, 5.0, HSTEP);
    let mut migdal = KPointMigdal::new(&model, nt, HSTEP);
    let (g, _) = run.solve(&mut migdal);
    // the blocks of the approximation belong to the evaluation on the
    // iterate before the last solve of a step: evaluate it once more on
    // the final `G`
    let _ = fixed(&run.ctx(), &mut migdal, &g);
    let mut split = f64::NEG_INFINITY;
    for k in 0..lattice.nk() {
        split = split.max(k_occupation(&g, k, 0, MATSUBARA) - k_occupation(&g, k, 1, MATSUBARA));
    }
    let pairs = [Pair {
        c1: 0,
        c2: 0,
        a1: 0,
        a2: 0,
        b1: 0,
        b2: 0,
    }];
    // a bosonic `1 x 1` function on the grid of the run
    let contour = Contour::new(
        run.contour.nt,
        run.contour.ntau,
        1,
        1,
        run.contour.tmax(),
        run.contour.beta,
    );
    let (nk, weight) = (lattice.nk(), lattice.weight());
    let mut worst = 0.0f64;
    for q in 0..nk {
        let mut want = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        for tstp in MATSUBARA..=nt {
            for k in 0..nk {
                let kq = lattice.grid().difference(KPointIdx(k), QPointIdx(q)).raw();
                for spin in 0..SPIN {
                    let a = g.get(KPointIdx(kq), spin);
                    let b = g.get(KPointIdx(k), spin);
                    bubble1_step(
                        tstp,
                        &mut want,
                        a,
                        a,
                        b,
                        b,
                        &pairs,
                        Complex::new(-weight, 0.0),
                    );
                }
            }
        }
        scale(&mut want, nt, ntau, |_| model.g_initial(q));
        worst = worst.max(max_abs_difference(&want, migdal.polarization_at(q)));
    }
    eprintln!(
        "Z9: the polarization against the spin-summed bubble {worst:.3e}; the largest spin split {split:.6}"
    );
    assert!(
        worst <= 1e-12,
        "the polarization is not the spin sum: {worst:.3e}"
    );
    assert!(split > 0.02, "the field does not split the spins: {split}");
}

/// Case Z10: the exact diagonalization carries the field: the thermal
/// state of the Hubbard atom at `(U, mu, h)` has the magnetization of the
/// four-state problem, `(e^{- beta E_up} - e^{- beta E_down}) / Z` with
/// `E_0 = 0`, `E_up = - h - mu`, `E_down = h - mu` and
/// `E_updown = U - 2 mu`, kept by the real-time evolution of the static
/// problem; the two-orbital Kanamori atom with `U' = J = 0` in the same
/// field on both orbitals carries it twice.
#[test]
fn z10_exact_diagonalization_carries_the_field() {
    let (u, mu, h, beta) = (1.2, 0.4, 0.5, 5.0);
    let model = HubbardModel::new(1, vec![0.0], vec![], vec![u], mu).with_zeeman(vec![h]);
    let state = ThermalState::new(&model, beta);
    let (n_up, n_down) = (state.density(&model, 0, 0), state.density(&model, 0, 1));
    let boltzmann = |e: f64| (-beta * e).exp();
    let partition =
        boltzmann(0.0) + boltzmann(-h - mu) + boltzmann(h - mu) + boltzmann(u - 2.0 * mu);
    let exact = (boltzmann(-h - mu) - boltzmann(h - mu)) / partition;
    let evolution = RealTimeEvolution::new(&model, &model, beta);
    let kept = evolution.density(&model, 0, 0, 0.3) - evolution.density(&model, 0, 1, 0.3);
    let kanamori = KanamoriModel::new(
        1,
        2,
        vec![0.0; 2],
        vec![],
        vec![u; 2],
        vec![0.0; 2],
        vec![0.0; 2],
        mu,
    )
    .with_zeeman(vec![h; 2]);
    let rho = ThermalState::new(&kanamori, beta).density_matrix(&kanamori);
    // the magnetization of the two orbitals, `a = 2 m + sigma`
    let twice = rho[0] + rho[10] - rho[5] - rho[15];
    eprintln!(
        "Z10: n_up - n_down {:+.9}, the four states {exact:+.9}, kept in time {kept:+.9}; the Kanamori atom {twice:+.9}",
        n_up - n_down
    );
    assert!((n_up - n_down - exact).abs() <= 1e-12);
    assert!((kept - exact).abs() <= 1e-12);
    assert!((twice - 2.0 * exact).abs() <= 1e-12);
}

/// Case Z11 (V9h, the decision D10): `quasiparticle.txt` of a cluster
/// (`# t site spin eps height Z ReSigma ImSigma`) and `self_energy.txt`
/// of a lattice (`# t k orb spin omega ReSigma ImSigma`) carry the two
/// spins apart, one row per spin. The Hubbard model is invariant under
/// the flip of every spin, which turns the field `h` into `- h`: the row
/// of the spin `sigma` at `h` is the row of the spin `1 - sigma` at
/// `- h`, to rounding, while the two spins of one run differ.
#[test]
fn z11_spin_flip_of_the_per_spin_rows() {
    let (h, solver) = (
        0.4,
        "[solver]\nnt = 20\nntau = 128\ntmax = 1.0\nbeta = 5.0\norder = 4\nthreads = 2\n",
    );

    // the asymmetric dimer under the second Born, the field on both sites
    let cluster = |h: f64, name: &str| {
        let dir = scratch(name);
        let text = format!(
            "[cluster]\nsites = 2\norbitals = 1\nonsite = [0.3, -0.2]\n\
             hopping = [{{ i = 0, j = 1, t = 1.0 }}]\nu = [1.0, 0.8]\nmu = 0.6\n\
             zeeman = [{h}, {h}]\napproximation = \"2b\"\n{solver}\
             [observables]\nlist = [\"quasiparticle\"]\n\
             [observables.quasiparticle]\nt = [10]\nwindow = 8\nnfft = 128\n"
        );
        execute(&config(&text, &dir, Model::Cluster).unwrap(), &mut |_| {}).unwrap();
        dir
    };
    let plus = cluster(h, "zeeman-rows-plus");
    let minus = cluster(-h, "zeeman-rows-minus");
    let text = fs::read_to_string(plus.join("quasiparticle.txt")).unwrap();
    assert_eq!(
        text.lines().next(),
        Some("# t site spin eps height Z ReSigma ImSigma")
    );
    let (a, b) = (
        read_table(&plus.join("quasiparticle.txt")),
        read_table(&minus.join("quasiparticle.txt")),
    );
    // a row: the site-orbital, then the spin
    assert_eq!((a.len(), a[0].len()), (4, 8));
    let (mut worst, mut split) = (0.0f64, 0.0f64);
    for site in 0..2 {
        for spin in 0..2 {
            let (n, m) = (2 * site + spin, 2 * site + 1 - spin);
            assert_eq!((a[n][1], a[n][2]), (site as f64, spin as f64));
            // the spin `spin` at `h` is the spin `1 - spin` at `- h`
            for c in 3..8 {
                worst = worst.max((a[n][c] - b[m][c]).abs());
                split = split.max((a[n][c] - a[m][c]).abs());
            }
        }
    }
    eprintln!(
        "Z11: the cluster rows under the spin flip {worst:.3e}, the split of the spins {split:.6}"
    );
    assert!(worst <= 1e-9, "the spin flip: {worst:.3e}");
    assert!(split > 1e-3, "the field does not split the spins: {split}");
    let _ = fs::remove_dir_all(&plus);
    let _ = fs::remove_dir_all(&minus);

    // the ring of four cells under the second Born, the field on every site
    let lattice = |h: f64, name: &str| {
        let dir = scratch(name);
        let text = format!(
            "[lattice]\nnk = [4]\nhopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\n\
             u = [1.0]\nmu = 0.5\nzeeman = {h}\napproximation = \"2b\"\n{solver}\
             [observables]\nlist = [\"self_energy\"]\n\
             [observables.self_energy]\nt = [10]\nwindow = 8\nnfft = 128\n"
        );
        execute(&config(&text, &dir, Model::Lattice).unwrap(), &mut |_| {}).unwrap();
        dir
    };
    let plus = lattice(h, "zeeman-sigma-plus");
    let minus = lattice(-h, "zeeman-sigma-minus");
    let text = fs::read_to_string(plus.join("self_energy.txt")).unwrap();
    assert_eq!(
        text.lines().next(),
        Some("# t k orb spin omega ReSigma ImSigma")
    );
    let (a, b) = (
        read_table(&plus.join("self_energy.txt")),
        read_table(&minus.join("self_energy.txt")),
    );
    // a row: the k point, then the spin, then the frequency
    let nfft = 128;
    assert_eq!((a.len(), a[0].len()), (4 * 2 * nfft, 7));
    let (mut worst, mut split) = (0.0f64, 0.0f64);
    for k in 0..4 {
        for spin in 0..2 {
            for p in 0..nfft {
                let n = k * 2 * nfft + spin * nfft + p;
                let other = k * 2 * nfft + (1 - spin) * nfft + p;
                assert_eq!((a[n][1], a[n][3]), (k as f64, spin as f64));
                // the spin `spin` at `h` is the spin `1 - spin` at `- h`
                for c in 5..7 {
                    worst = worst.max((a[n][c] - b[other][c]).abs());
                    split = split.max((a[n][c] - a[other][c]).abs());
                }
            }
        }
    }
    eprintln!(
        "Z11: the lattice rows under the spin flip {worst:.3e}, the split of the spins {split:.6}"
    );
    assert!(worst <= 1e-9, "the spin flip: {worst:.3e}");
    assert!(split > 1e-3, "the field does not split the spins: {split}");
    let _ = fs::remove_dir_all(&plus);
    let _ = fs::remove_dir_all(&minus);
}
