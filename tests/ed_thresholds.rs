//
// Project : QuYuan (曲院)
// File    : tests/ed_thresholds.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the finite-coupling thresholds against the exact diagonalization
//

//! The finite-coupling thresholds of the approximations against the exact
//! diagonalization (W5 of `.omo/plans/feynman-v3-capabilities.md`;
//! `docs/acceptance/v3-ed-thresholds.md`). The report tables of the v2
//! stages compare the site density and the double occupancy, which a
//! uniform quench pins (the particle number and the translation symmetry
//! fix the density of every site of a ring); the criteria here are the
//! quantities that do evolve: the occupations `n_k (t)` of the k points
//! and the double occupancy `d (t)` of the ring, and the interaction
//! energy and the bonding-antibonding occupations of the Kanamori atom
//! with an inter-orbital hopping.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::f64::consts::PI;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use feynman::ed::{HubbardModel, KanamoriModel, RealTimeEvolution, SectorModel, ThermalState};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling, Drive};
use feynman::sigma::{
    KPointFlex, KPointGW, KPointHartreeFock, KPointSecondBorn, KPointTPH, KPointTPP, KPointToa,
    KanamoriGW, KanamoriTPH, KanamoriTPP, SelfEnergy,
};

use kadanoffbaym::observables::density_matrix;

use feynman::observables::occupation;

use crate::util::energy_series;

use crate::util::K;

use crate::util::LatticeRun;

use crate::util::{Run, Solved};

use crate::util::{grid, is_release, ring};

/// The exact diagonalization of a ring of `n` sites: the hopping `t` on
/// the bonds `(i, i + 1)` and the wrap bond, the on-site `u` per site and
/// `mu` (`tests/lattice.rs`).
fn ed_ring(n: usize, t: f64, u: f64, mu: f64) -> HubbardModel {
    let mut hopping = Vec::new();
    if n == 2 {
        hopping.push((0, 1, 2.0 * t));
    } else {
        for i in 0..n - 1 {
            hopping.push((i, i + 1, t));
        }
        hopping.push((0, n - 1, t));
    }
    HubbardModel::new(n, vec![0.0; n], hopping, vec![u; n], mu)
}

/// The solver order and the grid of the profile.
fn profile_order() -> i64 {
    if is_release() { 4 } else { 2 }
}

/// The exact reference of the ring quench on the steps of the run: the
/// occupation `n_k (t)` of every k point, summed over the spins, from the
/// real-time density matrices by the Fourier transform of the k-space
/// run, `n_k = ( 1 / N ) sum_{ij} e^{ - i k (R_i - R_j) } rho_{ij}`, and
/// the double occupancy per site `d (t)`.
struct RingReference {
    /// `n_k (t)`, in the order of the steps and of the k points.
    nk: Vec<Vec<f64>>,

    /// `d (t)`.
    d: Vec<f64>,
}

/// The reference of the quench `model0 -> model1` on the ring of `n`
/// sites (one orbital per cell, the lattice constant `1`) at `beta`.
fn ring_reference(
    n: usize,
    model0: &HubbardModel,
    model1: &HubbardModel,
    nt: i64,
    dt: f64,
    beta: f64,
) -> RingReference {
    let times: Vec<f64> = (0..=nt).map(|t| t as f64 * dt).collect();
    let evolution = RealTimeEvolution::new(model0, model1, beta);
    let rho = evolution.density_matrix_values(model1, &times);
    let size = 2 * n;
    let nk = rho
        .iter()
        .map(|r| {
            (0..n)
                .map(|k| {
                    let kap = 2.0 * PI * k as f64 / n as f64;
                    (0..2)
                        .map(|sigma| {
                            (0..n)
                                .flat_map(|a| (0..n).map(move |b| (a, b)))
                                .map(|(a, b)| {
                                    let theta = kap * (a as f64 - b as f64);
                                    let phase = Complex::new(theta.cos(), -theta.sin());
                                    (phase * r[(2 * a + sigma) * size + 2 * b + sigma]).re
                                })
                                .sum::<f64>()
                        })
                        .sum::<f64>()
                        / n as f64
                })
                .collect()
        })
        .collect();
    let d = times
        .iter()
        .map(|&t| {
            (0..n)
                .map(|i| evolution.double_occupancy(model1, i, t))
                .sum::<f64>()
                / n as f64
        })
        .collect();
    RingReference { nk, d }
}

/// The largest deviations of a run from the reference over the steps:
/// the occupations of the k points other than `k = 0` (the cell density,
/// pinned) and the double occupancy per site, `E_pot (t) / u (t)`.
fn ring_gap(
    run: &LatticeRun,
    g: &GreenSet,
    epot: &[f64],
    u: f64,
    reference: &RingReference,
) -> (f64, f64) {
    let (nt, nk) = (run.contour.nt, run.lattice.nk());
    let (mut worst_k, mut worst_d) = (0.0f64, 0.0f64);
    for tstp in 0..=nt {
        for k in 1..nk {
            let n: f64 = (0..2).map(|spin| occupation(tstp, g, k, spin)).sum();
            worst_k = worst_k.max((n - reference.nk[tstp as usize][k]).abs());
        }
        worst_d = worst_d.max((epot[tstp as usize] / u - reference.d[tstp as usize]).abs());
    }
    (worst_k, worst_d)
}

/// Solves the lattice with the approximation built by `make` and returns
/// its deviations from the reference; `sigma` gives the recorded
/// Hartree-Fock block of the step.
fn measure<A, C, S>(
    run: &LatticeRun,
    make: C,
    sigma: S,
    u: f64,
    reference: &RingReference,
) -> (f64, f64)
where
    A: SelfEnergy,
    C: FnOnce() -> A,
    S: Fn(&A, i64, usize, usize) -> DenseMat,
{
    let mut approx = make();
    let (g, two_time) = run.solve(&mut approx);
    let series = energy_series(run, &g, &two_time, &|t, k, spin| sigma(&approx, t, k, spin));
    ring_gap(run, &g, &series.epot, u, reference)
}

/// The thresholds of case E1 (three times the measured deviations of
/// `docs/acceptance/v3-ed-thresholds.md`): the quick profile first, the
/// release profile second; `(n_k, d)` per approximation in the order of
/// the case.
const E1_THRESHOLDS: [[(f64, f64); 7]; 2] = [
    [
        (1.5e-1, 8.0e-2),
        (3.5e-2, 1.6e-2),
        (4.2e-2, 2.0e-2),
        (4.1e-2, 2.1e-2),
        (1.0e-1, 4.6e-2),
        (1.2e-2, 8.5e-3),
        (4.3e-2, 2.0e-2),
    ],
    [
        (1.5e-1, 8.2e-2),
        (3.5e-2, 1.8e-2),
        (4.2e-2, 2.1e-2),
        (4.4e-2, 2.4e-2),
        (1.1e-1, 5.0e-2),
        (1.4e-2, 8.8e-3),
        (1.1e-1, 6.2e-2),
    ],
];

/// Case E1: the ring of `N = 4` at `mu = 1` on the quench `U: 0 -> 1`
/// (away from the poles of the ladders), HF, 2B, GW, TPP, TPH, TOA and
/// FLEX on the grid of the profile: the largest deviations of `n_k (t)`
/// and of `d (t)` from the exact evolution stay below the thresholds.
#[test]
fn e1_ring_quench_against_the_exact_evolution() {
    let u1 = 1.0;
    let lattice = ring(4, -1.0, Coupling::driven(0.0, u1, Drive::step(0.0)), 1.0);
    let run = LatticeRun::new(&lattice, profile_order(), 0.5);
    let (nt, dt) = (run.contour.nt, run.contour.tmax() / run.contour.nt as f64);
    let reference = ring_reference(
        4,
        &ed_ring(4, -1.0, 0.0, 1.0),
        &ed_ring(4, -1.0, u1, 1.0),
        nt,
        dt,
        run.contour.beta,
    );
    let results = [
        (
            "hf",
            measure(
                &run,
                || KPointHartreeFock::new(&lattice, nt),
                |a: &KPointHartreeFock, tstp, k, spin| a.sigma_at(tstp, k, spin).clone(),
                u1,
                &reference,
            ),
        ),
        (
            "2b",
            measure(
                &run,
                || KPointSecondBorn::new(&lattice, nt, dt),
                |a: &KPointSecondBorn, tstp, k, spin| a.sigma_at(tstp, k, spin).clone(),
                u1,
                &reference,
            ),
        ),
        (
            "gw",
            measure(
                &run,
                || KPointGW::new(&lattice, nt, dt),
                |a: &KPointGW, tstp, k, spin| a.sigma_at(tstp, k, spin).clone(),
                u1,
                &reference,
            ),
        ),
        (
            "tpp",
            measure(
                &run,
                || KPointTPP::new(&lattice, nt, dt),
                |a: &KPointTPP, tstp, k, spin| a.sigma_at(tstp, k, spin).clone(),
                u1,
                &reference,
            ),
        ),
        (
            "tph",
            measure(
                &run,
                || KPointTPH::new(&lattice, nt, dt),
                |a: &KPointTPH, tstp, k, spin| a.sigma_at(tstp, k, spin).clone(),
                u1,
                &reference,
            ),
        ),
        (
            "toa",
            measure(
                &run,
                || KPointToa::new(&lattice, nt, dt),
                |a: &KPointToa, tstp, k, spin| a.sigma_at(tstp, k, spin).clone(),
                u1,
                &reference,
            ),
        ),
        (
            "flex",
            measure(
                &run,
                || KPointFlex::new(&lattice, nt, dt),
                |a: &KPointFlex, tstp, k, spin| a.sigma_at(tstp, k, spin).clone(),
                u1,
                &reference,
            ),
        ),
    ];
    let profile = usize::from(is_release());
    for (n, (name, (worst_k, worst_d))) in results.iter().enumerate() {
        let (tol_k, tol_d) = E1_THRESHOLDS[profile][n];
        eprintln!(
            "E1 {}: max |n_k - ED| {worst_k:.3e} (threshold {tol_k:.1e}), max |d - ED| {worst_d:.3e} (threshold {tol_d:.1e})",
            name.to_uppercase()
        );
        assert!(*worst_k <= tol_k, "{name}: |n_k - ED| {worst_k:.3e}");
        assert!(*worst_d <= tol_d, "{name}: |d - ED| {worst_d:.3e}");
    }
}

/// One site with two orbitals, the hopping `t` between the orbitals and
/// the Kanamori couplings `U` (driven), `U'` and `J`: the atom of
/// `tests/kanamori_ladder.rs` with the quench of `U` alone.
fn hopping_atom(t: f64, u: Coupling, up: f64, j: f64, mu: f64) -> Cluster {
    Cluster::new(
        1,
        2,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(t))],
        vec![u; 2],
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

/// The exact-diagonalization model of the atom.
fn ed_atom(t: f64, u: f64, up: f64, j: f64, mu: f64) -> KanamoriModel {
    KanamoriModel::new(
        1,
        2,
        vec![0.0; 2],
        vec![(0, 1, t)],
        vec![u; 2],
        vec![up; 2],
        vec![j; 2],
        mu,
    )
}

/// The chemical potential at which the thermal state of the atom has
/// `target` electrons at `beta`, by bisection on the exact particle number.
fn mu_for_particles(t: f64, u: f64, up: f64, j: f64, target: f64, beta: f64) -> f64 {
    let particles = |mu: f64| -> f64 {
        let model = ed_atom(t, u, up, j, mu);
        let n = model.n_spin_orbitals();
        let rho = ThermalState::new(&model, beta).density_matrix(&model);
        (0..n).map(|a| rho[a * n + a]).sum()
    };
    let (mut lo, mut hi) = (-10.0, 10.0);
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

/// The exact reference of the atom on the steps of the run: the
/// interaction energy `E_int (t)`, the double occupancies
/// `d_{m up m' down} (t)` of the four pairs of a spin-up and a spin-down
/// orbital, and the occupations `n_+ (t)`, `n_- (t)` of the bonding and
/// the antibonding orbital, summed over the spins.
struct AtomReference {
    /// `E_int (t)`.
    e_int: Vec<f64>,

    /// `d (t)` per pair `(m up, m' down)`, `m' ` running fastest.
    d: Vec<[f64; 4]>,

    /// `n_+ (t)`, `n_- (t)`.
    n_pm: Vec<[f64; 2]>,
}

/// The occupations of the bonding and the antibonding orbital of a
/// one-body density matrix with the site-orbital `m` at `2 m + sigma`:
/// the eigenvalues of the `2 x 2` orbital block per spin, summed over the
/// spins; the larger one first.
fn bonding_antibonding(rho: &[Complex]) -> [f64; 2] {
    let mut n = [0.0f64; 2];
    for sigma in 0..2 {
        let (a, b) = (sigma, 2 + sigma);
        let (ra, rb) = (rho[4 * a + a].re, rho[4 * b + b].re);
        let off = rho[4 * a + b];
        let splitting = (0.25 * (ra - rb).powi(2) + off.abs_sqr()).sqrt();
        n[0] += 0.5 * (ra + rb) + splitting;
        n[1] += 0.5 * (ra + rb) - splitting;
    }
    n
}

/// The reference of the quench `model0 -> model1` at `beta` on the times.
fn atom_reference(
    model0: &KanamoriModel,
    model1: &KanamoriModel,
    times: &[f64],
    beta: f64,
) -> AtomReference {
    let evolution = RealTimeEvolution::new(model0, model1, beta);
    let pairs = [[0usize, 1], [2, 3], [0, 3], [2, 1]];
    let mut out = AtomReference {
        e_int: Vec::new(),
        d: Vec::new(),
        n_pm: Vec::new(),
    };
    for &t in times {
        let e_int: f64 = (0..=model1.n_spin_orbitals())
            .map(|p| {
                let sector = &model1.sectors()[p];
                evolution.expectation(p, &model1.interaction_matrix(sector), t)
            })
            .sum();
        let d = pairs.map(|[a, b]| {
            (0..=model1.n_spin_orbitals())
                .map(|p| {
                    let sector = &model1.sectors()[p];
                    evolution.expectation(p, &model1.projector(sector, &[a, b]), t)
                })
                .sum()
        });
        let n_pm = bonding_antibonding(&evolution.density_matrix(model1, t));
        out.e_int.push(e_int);
        out.d.push(d);
        out.n_pm.push(n_pm);
    }
    out
}

/// The largest deviations of a solved run from the reference over the
/// steps: the interaction energy and the bonding-antibonding occupations.
fn atom_gap(run: &Run, g: &GreenSet, epot: &[f64], reference: &AtomReference) -> (f64, f64) {
    let (nt, mut worst_e, mut worst_n) = (run.contour.nt, 0.0f64, 0.0f64);
    let gb = g.get(K, 0);
    for tstp in 0..=nt {
        worst_e = worst_e.max((epot[tstp as usize] - reference.e_int[tstp as usize]).abs());
        let n_pm = bonding_antibonding(density_matrix(gb, tstp).raw());
        for (a, &value) in n_pm.iter().enumerate() {
            worst_n = worst_n.max((value - reference.n_pm[tstp as usize][a]).abs());
        }
    }
    (worst_e, worst_n)
}

/// The thresholds of case E2: `(E_int, n_+-)` per channel, the quick
/// profile first.
const E2_THRESHOLDS: [[(f64, f64); 3]; 2] = [
    [(2.6e-1, 1.6e-1), (5.6e-1, 3.4e-1), (7.0e-1, 3.6e-1)],
    [(7.6e-1, 6.6e-1), (6.0e-1, 3.8e-1), (1.14, 8.0e-1)],
];

/// Case E2: the Kanamori atom with the inter-orbital hopping `- 0.5`,
/// `U' = 0.2`, `J = 0.1`, away from half filling (`1.4` electrons before
/// the quench), on the quench `U: 1 -> 2` (the symmetric atom without a
/// hopping would not evolve under a quench of the couplings): the exact
/// double occupancies and the exact interaction energy do evolve; the
/// Kanamori ladders GW, TPP and TPH stay within the thresholds of the
/// interaction energy and of the bonding-antibonding occupations.
#[test]
fn e2_kanamori_atom_quench_against_the_exact_evolution() {
    let (t, up, j, u0, u1) = (-0.5, 0.2, 0.1, 1.0, 2.0);
    let beta = grid().beta;
    let mu = mu_for_particles(t, u0, up, j, 1.4, beta);
    let cluster = hopping_atom(t, Coupling::driven(u0, u1, Drive::step(0.0)), up, j, mu);
    let run = Run::new(&cluster, profile_order(), 0.5);
    let (nt, dt) = (run.contour.nt, run.contour.tmax() / run.contour.nt as f64);
    let (model0, model1) = (ed_atom(t, u0, up, j, mu), ed_atom(t, u1, up, j, mu));
    let times: Vec<f64> = (0..=nt).map(|p| p as f64 * dt).collect();
    let reference = atom_reference(&model0, &model1, &times, beta);
    // the exact observables evolve: the interaction energy and at least
    // one double occupancy change along the quench
    let span = |v: &Vec<f64>| {
        v.iter()
            .cloned()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            })
    };
    let (e_lo, e_hi) = span(&reference.e_int);
    let d_span = (0..4)
        .map(|p| {
            reference
                .d
                .iter()
                .map(|d| d[p])
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                    (lo.min(x), hi.max(x))
                })
        })
        .map(|(lo, hi)| hi - lo)
        .fold(0.0, f64::max);
    eprintln!(
        "E2: mu {mu:.6}; the exact E_int moves {e_lo:.6} -> {e_hi:.6}; the largest change of an exact double occupancy {d_span:.3e}"
    );
    assert!(
        (e_hi - e_lo).abs() > 1e-3,
        "the exact interaction energy is stationary"
    );
    assert!(d_span > 1e-3, "the exact double occupancies are stationary");

    let solve = |channel: usize| -> (GreenSet, Solved) {
        match channel {
            0 => {
                let mut gw = KanamoriGW::new(&cluster, nt, dt);
                let (g, sigma) = run.solve(&mut gw);
                let s = Solved::new(&run, &g, &sigma, &|tstp| gw.sigma_hartree_at(tstp).clone());
                (g, s)
            }
            1 => {
                let mut tpp = KanamoriTPP::new(&cluster, nt, dt);
                let (g, sigma) = run.solve(&mut tpp);
                let s = Solved::new(&run, &g, &sigma, &|tstp| tpp.sigma_hartree_at(tstp).clone());
                (g, s)
            }
            _ => {
                let mut tph = KanamoriTPH::new(&cluster, nt, dt);
                let (g, sigma) = run.solve(&mut tph);
                let s = Solved::new(&run, &g, &sigma, &|tstp| tph.sigma_hartree_at(tstp).clone());
                (g, s)
            }
        }
    };
    let profile = usize::from(is_release());
    for (channel, name) in ["gw", "tpp", "tph"].iter().enumerate() {
        let (g, s) = solve(channel);
        let (worst_e, worst_n) = atom_gap(&run, &g, &s.epot, &reference);
        let (tol_e, tol_n) = E2_THRESHOLDS[profile][channel];
        eprintln!(
            "E2 {name}: max |E_int - ED| {worst_e:.3e} (threshold {tol_e:.1e}), max |n_+- - ED| {worst_n:.3e} (threshold {tol_n:.1e})"
        );
        assert!(worst_e <= tol_e, "{name}: |E_int - ED| {worst_e:.3e}");
        assert!(worst_n <= tol_n, "{name}: |n_+- - ED| {worst_n:.3e}");
    }
}
