//
// Project : QuYuan (曲院)
// File    : tests/kanamori.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : acceptance cases of the Kanamori interaction (P8)
//

//! The acceptance cases of PLAN.md stage P8 (`docs/acceptance/p8-cases.md`):
//! the Hartree-Fock and second Born approximations of the antisymmetrized
//! bare vertex of the Kanamori interaction (`docs/theory/kanamori.md`).
//! Cases K1-K4 are the special cases that pin the framework down: the
//! vanishing vertex is the free solution, `U' = J = 0` leaves two
//! independent Hubbard chains, the weak-coupling coefficients agree with
//! the exact diagonalization coupling by coupling, and the particle-hole
//! symmetry of the interaction is kept. Case R1 reproduces the golden
//! standard of P3 through the tuple list; case R2 compares the trajectory
//! at `J = 0` with the density-density approximations on a cluster whose
//! `V_ij` bond carries `U'`; cases S and C check the stationarity of an
//! undriven Kanamori cluster and the conservation after quenches of `J`
//! and `U'`; case W checks the weak-coupling scaling; case E reports the
//! approximation error curves against the exact diagonalization; case G
//! is the golden standard of a quench of `J`,
//! `tests/golden/p8-kanamori-atom-quench.txt` (and `-release.txt`), written by
//! `write_golden_kanamori_atom_quench` (ignored). Cases K3b, C2 and J1
//! (V21 of the v5 plan) concern the pair-hopping coupling `J'` apart
//! from the spin-flip `J`: `J'` equal to `J` is the default, with
//! `J' = 0` the second Born stays correct to the second order and the
//! Hartree-Fock block is the Hartree field, and quenches of `J'` alone
//! and of `J` at `J' = 0` conserve `N` and `E`.
//!
//! *Remarks* : *Matsubara Loop*
//!
//! The runs use the Anderson acceleration of the harness (`anderson = 5`)
//! at `mix = 0.5`. The linear mixing alone cannot solve the atom: its
//! spin-symmetric Hartree-Fock solution is a saddle of the self-consistency
//! map (the spin-asymmetric mode has the gain `2.7`, and the iteration
//! leaves the saddle at `1 - mix + mix * gain` per step), and every run
//! would pay the `1 - mix` tail of the mixing, about 50 iterations at
//! `mix = 0.5`.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;
use std::time::Instant;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use feynman::ed::{KanamoriModel, SectorModel, ThermalState};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling, Drive};
use feynman::sigma::{HartreeFock, KanamoriHartreeFock, KanamoriSecondBorn, SecondBorn};

use feynman::output::write_table;

use util::{Run, Solved, ZeroSelfEnergy};

use util::{HSTEP, K, golden_path, is_release, kanamori_atom};

/// The spin-orbitals of the two orbitals in the block of the two-orbital
/// dimer, `(site * 2 + orbital) * 2 + spin`.
const ORBITALS: [[usize; 4]; 2] = [[0, 1, 4, 5], [2, 3, 6, 7]];

/// A Hubbard dimer with hopping `t = 1`, the on-site `u` on both sites and
/// `mu`.
fn hubbard_dimer(u: Coupling, mu: f64) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![u; 2],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// Two sites with two orbitals each, the hopping `t` between equal
/// orbitals of the two sites, and the Kanamori couplings on every
/// site-orbital.
fn kanamori_dimer(t: f64, u: Coupling, up: Coupling, j: Coupling, mu: f64) -> Cluster {
    Cluster::new(
        2,
        2,
        vec![Coupling::constant(0.0); 4],
        vec![(0, 2, Coupling::constant(t)), (1, 3, Coupling::constant(t))],
        vec![u; 4],
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
    .with_kanamori(vec![j; 4], vec![up; 4])
    .unwrap()
}

/// The density-density image of a Kanamori atom at `J = 0`: the `V_ij`
/// bond between the two orbitals carries `U'`.
fn bonded_atom(u: f64, v: f64, mu: f64) -> Cluster {
    Cluster::new(
        1,
        2,
        vec![Coupling::constant(0.0); 2],
        vec![],
        vec![Coupling::constant(u); 2],
        vec![(0, 1, Coupling::constant(v))],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// The density-density image of a Kanamori dimer at `J = 0`: the bond
/// `v` between the two orbitals of every site.
fn bonded_dimer(t: f64, u: f64, v: f64, mu: f64) -> Cluster {
    Cluster::new(
        2,
        2,
        vec![Coupling::constant(0.0); 4],
        vec![(0, 2, Coupling::constant(t)), (1, 3, Coupling::constant(t))],
        vec![Coupling::constant(u); 4],
        vec![(0, 1, Coupling::constant(v)), (2, 3, Coupling::constant(v))],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// The golden case G: the Kanamori atom, `U = 2`, `U' = 1.2`, `mu = 1.5`,
/// with `J: 0.1 -> 0.5` at `t = 0`.
fn atom_quench() -> Cluster {
    kanamori_atom(
        Coupling::constant(2.0),
        Coupling::constant(1.2),
        Coupling::driven(0.1, 0.5, Drive::step(0.0)),
        1.5,
    )
}

/// A run of the solver order `order` for `cluster` on the grid of the
/// profile, with `mix = 0.5`.
fn kanamori_run(cluster: &Cluster, order: i64) -> Run {
    Run::new(cluster, order, 0.5)
}

/// A short run on the Matsubara grid of the quick profile (`ntau = 24`,
/// `beta = 5`): `nt` steps of `HSTEP`, for the cases that rest on an
/// identity at every step; the equilibrium alone needs `nt = 3` (the
/// Matsubara component, the start-up block and one propagated step).
fn short_run(cluster: &Cluster, order: i64, mix: f64, nt: i64) -> Run {
    Run::with_grid(cluster, order, mix, nt, 24, 5.0, HSTEP)
}

/// Solves `cluster` with the second Born of the Kanamori vertex on `run`.
fn solve_k2b(run: &Run, cluster: &Cluster) -> (GreenSet, GreenSet, KanamoriSecondBorn) {
    let mut born = KanamoriSecondBorn::new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut born);
    (g, sigma, born)
}

/// The observables of a Kanamori second Born run.
fn series_k2b(run: &Run, g: &GreenSet, sigma: &GreenSet, born: &KanamoriSecondBorn) -> Solved {
    Solved::new(run, g, sigma, &|tstp| born.sigma_hartree_at(tstp).clone())
}

/// Solves `cluster` with the second Born on `run`.
fn solve_2b(run: &Run, cluster: &Cluster) -> (GreenSet, GreenSet, SecondBorn) {
    let mut born = SecondBorn::new(cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut born);
    (g, sigma, born)
}

/// The observables of a second Born run.
fn series_2b(run: &Run, g: &GreenSet, sigma: &GreenSet, born: &SecondBorn) -> Solved {
    Solved::new(run, g, sigma, &|tstp| born.sigma_hartree_at(tstp).clone())
}

/// Solves `cluster` with the Hartree-Fock of the Kanamori vertex: `G`,
/// the observables and the approximation (for its instantaneous
/// blocks).
fn run_khf(run: &Run, cluster: &Cluster) -> (GreenSet, Solved, KanamoriHartreeFock) {
    let mut hf = KanamoriHartreeFock::new(cluster, run.contour.nt, run.contour.dt());
    let (g, _) = run.solve(&mut hf);
    let sigma = run.greens();
    let s = Solved::new(run, &g, &sigma, &|tstp| hf.sigma_hartree_at(tstp).clone());
    (g, s, hf)
}

/// Solves `cluster` with the Hartree-Fock of the Kanamori vertex: `G`
/// and the observables.
fn solve_khf(run: &Run, cluster: &Cluster) -> (GreenSet, Solved) {
    let (g, s, _) = run_khf(run, cluster);
    (g, s)
}

/// Solves `cluster` with Hartree-Fock: `G` and the observables.
fn solve_hf(run: &Run, cluster: &Cluster) -> (GreenSet, Solved) {
    let mut hf = HartreeFock::new(cluster, run.contour.nt);
    let (g, _) = run.solve(&mut hf);
    let sigma = run.greens();
    let s = Solved::new(run, &g, &sigma, &|tstp| hf.sigma_at(tstp).clone());
    (g, s)
}

/// The largest absolute element of a `d x d` matrix.
fn largest(matrix: &DenseMat, d: usize) -> f64 {
    (0..d)
        .flat_map(|a| (0..d).map(move |b| (a, b)))
        .map(|(a, b)| matrix.get(a, b).abs())
        .fold(0.0, f64::max)
}

/// The largest absolute elementwise difference of two Green's functions
/// with the same block: the Matsubara blocks and, at every step, the
/// retarded and lesser triangles and the mixed components.
fn components_difference(run: &Run, ga: &GreenSet, gb: &GreenSet) -> f64 {
    let (nt, ntau) = (run.contour.nt, run.contour.ntau);
    let mut worst = 0.0f64;
    let mut blocks = |x: &[Complex], y: &[Complex]| {
        for (p, q) in x.iter().zip(y) {
            worst = worst.max((*p - *q).abs());
        }
    };
    for (a, b) in ga.iter().zip(gb.iter()) {
        for r in 0..=ntau {
            blocks(a.mat.block(r as usize), b.mat.block(r as usize));
        }
        for t in 0..=nt {
            for j in 0..=t {
                blocks(a.ret.block(a.ret.idx(t, j)), b.ret.block(b.ret.idx(t, j)));
                blocks(
                    a.less.block(a.less.idx(j, t)),
                    b.less.block(b.less.idx(j, t)),
                );
            }
            for r in 0..=ntau {
                blocks(
                    a.lmix.block(a.lmix.idx(t, r)),
                    b.lmix.block(b.lmix.idx(t, r)),
                );
            }
        }
    }
    worst
}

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

/// The largest difference of the observables of the two-orbital dimer,
/// per orbital, against the single-orbital dimer.
fn orbital_series_difference(sk: &Solved, sh: &Solved) -> f64 {
    let mut worst = (sk.n_m / 2.0 - sh.n_m).abs();
    for k in 0..sk.n.len() {
        for (x, y) in [
            (&sk.n, &sh.n),
            (&sk.ekin, &sh.ekin),
            (&sk.epot, &sh.epot),
            (&sk.etot, &sh.etot),
        ] {
            worst = worst.max((x[k] / 2.0 - y[k]).abs());
        }
    }
    worst
}

/// The Hartree field of the densities `rho` of the undriven two-orbital
/// dimer on every site-orbital `(site, orb, spin)`: `U n_{-sigma}` of the
/// same orbital and `(U' - J) n_{sigma}` and `U' n_{-sigma}` of the other
/// orbital, the Fock term vanishing for the dimer (no same-site
/// off-diagonal density).
fn hartree_field(u: f64, up: f64, j: f64, rho: &DenseMat) -> [f64; 8] {
    let n = |site: usize, orb: usize, spin: usize| {
        let a = (site * 2 + orb) * 2 + spin;
        rho.get(a, a).re
    };
    let mut field = [0.0; 8];
    for site in 0..2 {
        for orb in 0..2 {
            for spin in 0..2 {
                let other = 1 - orb;
                field[(site * 2 + orb) * 2 + spin] = u * n(site, orb, 1 - spin)
                    + (up - j) * n(site, other, spin)
                    + up * n(site, other, 1 - spin);
            }
        }
    }
    field
}

/// The largest deviation of a Hartree-Fock block from the Hartree field
/// `field`: the diagonal against the field and the rest against zero.
fn hartree_check(block: &DenseMat, field: &[f64; 8]) -> f64 {
    let mut worst = 0.0f64;
    for (a, fa) in field.iter().enumerate() {
        for b in 0..8 {
            let want = if a == b {
                Complex::new(*fa, 0.0)
            } else {
                Complex::ZERO
            };
            worst = worst.max((block.get(a, b) - want).abs());
        }
    }
    worst
}

/// The frozen threshold of the stationarity drifts of case S, per solver
/// order and test profile (the largest measured drift: `2.4e-3` at the
/// order 2 and `4.8e-4` at the order 4, the latter limited by the Matsubara
/// grid `ntau = 24` of the quick profile).
fn stationarity_tolerance(order: i64) -> f64 {
    match (order, is_release()) {
        (2, false) => 5e-3,
        (2, true) => 1e-2,
        (_, false) => 2e-3,
        (_, _) => 5e-4,
    }
}

/// The frozen threshold of the conservation drifts of case C, per solver
/// order and test profile, as `stationarity_tolerance`.
fn conservation_tolerance(order: i64) -> f64 {
    stationarity_tolerance(order)
}

/// The stationarity of an undriven run: the largest drift of `N(t)` away
/// from `N^M` and of `E_tot(t)` away from its first value, per particle,
/// and of every spin-orbital density away from its Matsubara value.
fn stationarity(run: &Run, g: &GreenSet, s: &Solved) -> (f64, f64, f64) {
    let gb = g.get(K, 0);
    let d = run.h.block_size();
    let rho_m = density_matrix(gb, MATSUBARA);
    let (mut n_drift, mut e_drift, mut rho_drift) = (0.0f64, 0.0f64, 0.0f64);
    for tstp in 0..=run.contour.nt {
        let k = tstp as usize;
        n_drift = n_drift.max((s.n[k] - s.n_m).abs() / s.n_m);
        e_drift = e_drift.max((s.etot[k] - s.etot[0]).abs() / s.n_m);
        let rho = density_matrix(gb, tstp);
        for a in 0..d {
            rho_drift = rho_drift.max((rho.get(a, a) - rho_m.get(a, a)).abs());
        }
    }
    (n_drift, e_drift, rho_drift)
}

/// The largest absolute difference of two trajectories: `N` and `E_tot`
/// at every step and the density matrix at every step.
fn trajectory_difference(run: &Run, ga: &GreenSet, sa: &Solved, gb: &GreenSet, sb: &Solved) -> f64 {
    let (ra, rb) = (ga.get(K, 0), gb.get(K, 0));
    let d = run.h.block_size();
    let mut worst = 0.0f64;
    for tstp in 0..=run.contour.nt {
        let k = tstp as usize;
        worst = worst
            .max((sa.n[k] - sb.n[k]).abs())
            .max((sa.etot[k] - sb.etot[k]).abs());
        let (xa, xb) = (density_matrix(ra, tstp), density_matrix(rb, tstp));
        for a in 0..d {
            for b in 0..d {
                worst = worst.max((xa.get(a, b) - xb.get(a, b)).abs());
            }
        }
    }
    worst
}

/// The observables of case E from the Matsubara component of a run: the
/// densities `n_{0 up}` and `n_{1 up}` of the first site, the interaction
/// energy per site and `G^M_{00}(beta / 2)`.
fn green_observables(run: &Run, g: &GreenSet, s: &Solved) -> (f64, f64, f64, f64) {
    let gb = g.get(K, 0);
    let rho = density_matrix(gb, MATSUBARA);
    let sites = (run.h.block_size() / 4) as f64;
    let g_tau = gb.mat.block((run.contour.ntau / 2) as usize)[0].re;
    (rho.get(0, 0).re, rho.get(2, 2).re, s.epot[0] / sites, g_tau)
}

/// The exact-diagonalization model of `sites` sites with two orbitals
/// each and constant couplings; two sites are coupled by the hopping `t`
/// between equal orbitals.
fn ed_model(sites: usize, t: f64, u: f64, up: f64, j: f64, mu: f64) -> KanamoriModel {
    let hopping = if sites == 2 {
        vec![(0, 2, t), (1, 3, t)]
    } else {
        vec![]
    };
    KanamoriModel::new(
        sites,
        2,
        vec![0.0; 2 * sites],
        hopping,
        vec![u; 2 * sites],
        vec![up; 2 * sites],
        vec![j; 2 * sites],
        mu,
    )
}

/// `N` and the interaction energy per site of the exact model of the
/// dimer at `beta`.
fn ed_dimer_of(model: &KanamoriModel, beta: f64) -> (f64, f64) {
    let state = ThermalState::new(model, beta);
    let e_int: f64 = (0..=model.n_spin_orbitals())
        .map(|p| {
            let sector = &model.sectors()[p];
            state.expectation(p, &model.interaction_matrix(sector))
        })
        .sum();
    let n = model.n_spin_orbitals();
    let rho = state.density_matrix(model);
    ((0..n).map(|a| rho[a * n + a]).sum(), e_int / 2.0)
}

/// `N` and the interaction energy per site of the exact dimer at `beta`.
fn ed_dimer(u: f64, up: f64, j: f64, mu: f64, beta: f64) -> (f64, f64) {
    ed_dimer_of(&ed_model(2, 1.0, u, up, j, mu), beta)
}

/// The second-order coefficients of case K3 of the dimer `cluster` at the
/// coupling scale `x`, against the exact model `ed` at `beta`: the
/// corrections of `N` and of the interaction energy per site beyond
/// Hartree-Fock, divided by `x^2`, of the second Born and of the exact
/// state, and the violation of the Hartree field of the couplings
/// `(u, up, j)` on the Hartree-Fock block.
fn second_order_coefficients(
    x: f64,
    cluster: &Cluster,
    ed: &KanamoriModel,
    couplings: (f64, f64, f64),
    beta: f64,
) -> (f64, f64, f64, f64, f64) {
    let (u, up, j) = couplings;
    let run = short_run(cluster, 2, 0.5, 3);
    let (g_hf, s_hf, hf) = run_khf(&run, cluster);
    let field = hartree_field(u, up, j, &density_matrix(g_hf.get(K, 0), MATSUBARA));
    let field_diff = hartree_check(hf.sigma_hartree_at(MATSUBARA), &field);
    let (g, sigma, born) = solve_k2b(&run, cluster);
    let s_2b = series_k2b(&run, &g, &sigma, &born);
    let (n_ed, e_ed) = ed_dimer_of(ed, beta);
    let (e_hf, e_2b) = (s_hf.epot[0] / 2.0, s_2b.epot[0] / 2.0);
    (
        (s_2b.n_m - s_hf.n_m) / (x * x),
        (n_ed - s_hf.n_m) / (x * x),
        (e_2b - e_hf) / (x * x),
        (e_ed - e_hf) / (x * x),
        field_diff,
    )
}

/// The coefficients of `second_order_coefficients` under the thresholds
/// of case K3: the Hartree field holds and the second Born agrees with the
/// exact second order (both are correct to second order, the difference
/// is of higher order).
fn assert_second_order(name: &str, c: (f64, f64, f64, f64, f64)) {
    let (dn_2b, dn_ed, de_2b, de_ed, field_diff) = c;
    assert!(
        field_diff <= 1e-12,
        "{name}: the Hartree-Fock block is not the Hartree field: {field_diff:.3e}"
    );
    assert!(
        (dn_2b - dn_ed).abs() <= 0.1 * dn_ed.abs() + 1e-3
            && (de_2b - de_ed).abs() <= 0.1 * de_ed.abs() + 1e-3,
        "{name}: dN/x^2 differs by {:.5} (ED {dn_ed:+.5}), dE_int/x^2 by {:.5} (ED {de_ed:+.5})",
        (dn_2b - dn_ed).abs(),
        (de_2b - de_ed).abs()
    );
}

/// The observables of case E from the exact thermal state, as
/// `green_observables`.
fn ed_observables(model: &KanamoriModel, state: &ThermalState, beta: f64) -> (f64, f64, f64, f64) {
    let e_int: f64 = (0..=model.n_spin_orbitals())
        .map(|p| {
            let sector = &model.sectors()[p];
            state.expectation(p, &model.interaction_matrix(sector))
        })
        .sum();
    let n = model.n_spin_orbitals();
    let rho = state.density_matrix(model);
    (
        rho[0],
        rho[2 * n + 2],
        e_int / model.n_sites as f64,
        state.green(model, 0, 0, beta / 2.0),
    )
}

/// The chemical potential of half filling of the model at `beta`, by
/// bisection on the exact particle number.
fn half_filling_mu(sites: usize, t: f64, u: f64, up: f64, j: f64, beta: f64) -> f64 {
    let particles = |mu: f64| -> f64 {
        let model = ed_model(sites, t, u, up, j, mu);
        let n = model.n_spin_orbitals();
        let rho = ThermalState::new(&model, beta).density_matrix(&model);
        (0..n).map(|a| rho[a * n + a]).sum()
    };
    let target = (2 * sites) as f64;
    let (mut lo, mut hi) = (-10.0, 10.0);
    // 60 halvings of the bracket: the chemical potential to 1e-16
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

/// The golden rows of a run on the grid of the quick profile: `t`, `N`,
/// `E_kin`, `E_pot`, `E_tot`, `Re G^R_00(t, 0)` and `Im G^<_00(t, t)`.
fn golden_rows(run: &Run, g: &GreenSet, s: &Solved) -> Vec<Vec<f64>> {
    let gb = g.get(K, 0);
    let mut rows = Vec::new();
    for tstp in 0..=run.contour.nt {
        let gret = gb.ret.block(gb.ret.idx(tstp, 0))[0].re;
        let gless = gb.less.block(gb.less.idx(tstp, tstp))[0].im;
        let k = tstp as usize;
        rows.push(vec![
            tstp as f64 * run.contour.dt(),
            s.n[k],
            s.ekin[k],
            s.epot[k],
            s.etot[k],
            gret,
            gless,
        ]);
    }
    rows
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

/// Case K1: with `U = U' = J = 0` the Kanamori Hartree-Fock and second
/// Born are the free propagation: `G` equals the run of the vanishing
/// self-energy component by component on a short grid, and the
/// instantaneous and the two-time self-energies vanish.
#[test]
fn k1_zero_vertex_is_the_free_solution() {
    let cluster = kanamori_dimer(
        1.0,
        Coupling::constant(0.0),
        Coupling::constant(0.0),
        Coupling::constant(0.0),
        1.0,
    );
    let run = short_run(&cluster, 2, 0.5, 5);
    let (g0, _) = run.solve(&mut ZeroSelfEnergy);
    let zeros = run.greens();
    let d = run.h.block_size();
    let steps = 0..=run.contour.nt;

    let mut hf = KanamoriHartreeFock::new(&cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut hf);
    let diff_hf = components_difference(&run, &g, &g0);
    let sigma_h_hf = steps
        .clone()
        .map(|t| largest(hf.sigma_hartree_at(t), d))
        .fold(0.0, f64::max);
    let sigma_hf = components_difference(&run, &sigma, &zeros);

    let mut born = KanamoriSecondBorn::new(&cluster, run.contour.nt, run.contour.dt());
    let (g, sigma) = run.solve(&mut born);
    let diff_2b = components_difference(&run, &g, &g0);
    let sigma_h_2b = steps
        .map(|t| largest(born.sigma_hartree_at(t), d))
        .fold(0.0, f64::max);
    let sigma_2b = components_difference(&run, &sigma, &zeros);

    eprintln!(
        "K1: G against the free propagation: HF {diff_hf:.3e}, 2B {diff_2b:.3e}; self-energies: HF {sigma_h_hf:.3e} {sigma_hf:.3e}, 2B {sigma_h_2b:.3e} {sigma_2b:.3e}"
    );
    assert!(
        diff_hf <= 1e-13
            && diff_2b <= 1e-13
            && sigma_h_hf <= 1e-15
            && sigma_hf <= 1e-15
            && sigma_h_2b <= 1e-15
            && sigma_2b <= 1e-15,
        "the vanishing vertex is not the free solution"
    );
}

/// Case K2: with `U' = J = 0` the two orbitals are independent Hubbard
/// chains: on the quench `U: 0 -> 2` of the golden case of P3, on a
/// short grid, the two-orbital dimer equals the single-orbital dimer
/// orbital by orbital (`N`, `E_kin`, `E_pot` and `E_tot` per orbital, and
/// every component of `G`), and the elements between the two orbitals
/// vanish, under Hartree-Fock and second Born.
#[test]
fn k2_decoupled_orbitals_are_independent_hubbard_chains() {
    let k = kanamori_dimer(
        1.0,
        Coupling::driven(0.0, 2.0, Drive::step(0.0)),
        Coupling::constant(0.0),
        Coupling::constant(0.0),
        1.0,
    );
    let h = hubbard_dimer(Coupling::driven(0.0, 2.0, Drive::step(0.0)), 1.0);
    let run_k = short_run(&k, 2, 0.5, 5);
    let run_h = short_run(&h, 2, 0.5, 5);

    let (gk, sk) = solve_khf(&run_k, &k);
    let (gh, sh) = solve_hf(&run_h, &h);
    let diff_hf = orbital_components_difference(&run_k, &gk, &gh);
    let series_hf = orbital_series_difference(&sk, &sh);

    let (gk, sigma, born) = solve_k2b(&run_k, &k);
    let sk = series_k2b(&run_k, &gk, &sigma, &born);
    let (gh, sigma, born) = solve_2b(&run_h, &h);
    let sh = series_2b(&run_h, &gh, &sigma, &born);
    let diff_2b = orbital_components_difference(&run_k, &gk, &gh);
    let series_2b = orbital_series_difference(&sk, &sh);

    eprintln!(
        "K2: against the Hubbard dimer: HF G {diff_hf:.3e}, observables {series_hf:.3e}; 2B G {diff_2b:.3e}, observables {series_2b:.3e}"
    );
    assert!(
        diff_hf <= 1e-12 && series_hf <= 1e-12 && diff_2b <= 1e-12 && series_2b <= 1e-12,
        "the decoupled orbitals are not the Hubbard chains"
    );
}

/// Case K3: the second-order coefficients of the second Born against the
/// exact diagonalization on the dimer at `mu = 1`: for the on-site `U`
/// alone, the inter-orbital `U'` alone, `J` alone (the density-density
/// same-spin term `- J` included) and the three together, the corrections
/// of `N` and of the interaction energy per site beyond Hartree-Fock,
/// divided by the squared coupling, agree with the exact ones (both are
/// correct to second order; the difference is of higher order). The
/// Hartree-Fock block of the undriven dimer is the Hartree field of the
/// densities at every coupling.
#[test]
fn k3_weak_coupling_coefficients_against_the_exact_diagonalization() {
    let (beta, mu) = (5.0, 1.0);
    let sets = [
        ("U", (1.0, 0.0, 0.0)),
        ("U'", (0.0, 1.0, 0.0)),
        ("J", (0.0, 0.0, 1.0)),
        ("all", (2.0, 1.2, 0.3)),
    ];
    let mut smallest = Vec::new();
    for (name, scale) in sets {
        for x in [0.05, 0.025] {
            let (u, up, j) = (scale.0 * x, scale.1 * x, scale.2 * x);
            let cluster = kanamori_dimer(
                1.0,
                Coupling::constant(u),
                Coupling::constant(up),
                Coupling::constant(j),
                mu,
            );
            let ed = ed_model(2, 1.0, u, up, j, mu);
            let c = second_order_coefficients(x, &cluster, &ed, (u, up, j), beta);
            let (dn_2b, dn_ed, de_2b, de_ed, field_diff) = c;
            eprintln!(
                "K3: {name} at x = {x}: dN/x^2: 2B {dn_2b:+.5} ED {dn_ed:+.5} | dE_int/site/x^2: 2B {de_2b:+.5} ED {de_ed:+.5} | Hartree field {field_diff:.3e}"
            );
            if x == 0.025 {
                smallest.push((name, c));
            }
        }
    }
    for (name, c) in smallest {
        assert_second_order(name, c);
    }
}

/// Case K5 (V8 of the v4 plan): a listed pair of orbitals equal to the
/// average changes nothing, and zero couplings are the free solution. The
/// dimer with the pair of orbitals of every site listed at `(U', J)` and
/// the per-orbital lists at zero equals, under the second Born on a short
/// grid and in the exact thermal state, the dimer with the per-orbital
/// lists at `(U', J)`; with every coupling at zero and the pairs listed
/// the second Born is the free propagation.
#[test]
fn k5_listed_pairs_equal_the_lists_and_zero_is_free() {
    let (u, up, j, mu) = (2.0, 1.2, 0.3, 1.0);
    let zero = Coupling::constant(0.0);
    let pairs = |up: f64, j: f64| (vec![(0, 1, up), (2, 3, up)], vec![(0, 1, j), (2, 3, j)]);
    let reference = kanamori_dimer(
        1.0,
        Coupling::constant(u),
        Coupling::constant(up),
        Coupling::constant(j),
        mu,
    );
    let listed = kanamori_dimer(1.0, Coupling::constant(u), zero.clone(), zero.clone(), mu)
        .with_kanamori_pairs(pairs(up, j).0, pairs(up, j).1)
        .unwrap();
    let run = short_run(&reference, 2, 0.5, 5);
    let (ga, _, _) = solve_k2b(&run, &reference);
    let (gb, _, _) = solve_k2b(&run, &listed);
    let diff = components_difference(&run, &ga, &gb);
    let ed_listed = ed_model(2, 1.0, u, 0.0, 0.0, mu).with_pairs(pairs(up, j).0, pairs(up, j).1);
    let (ra, rb) = (ed_dimer(u, up, j, mu, 5.0), ed_dimer_of(&ed_listed, 5.0));
    let ed_diff = (ra.0 - rb.0).abs().max((ra.1 - rb.1).abs());
    let free = kanamori_dimer(1.0, zero.clone(), zero.clone(), zero.clone(), mu)
        .with_kanamori_pairs(pairs(0.0, 0.0).0, pairs(0.0, 0.0).1)
        .unwrap();
    assert!(free.has_kanamori());
    let run = short_run(&free, 2, 0.5, 5);
    let (g0, _) = run.solve(&mut ZeroSelfEnergy);
    let (g, _, _) = solve_k2b(&run, &free);
    let diff_free = components_difference(&run, &g, &g0);
    eprintln!(
        "K5: a listed pair against the per-orbital lists: G {diff:.3e}, exact state {ed_diff:.3e}; zero couplings against the free propagation: {diff_free:.3e}"
    );
    assert!(
        diff <= 1e-12 && ed_diff <= 1e-12 && diff_free <= 1e-13,
        "the listed pair is not the average of the lists"
    );
}

/// Case K6 (V8 of the v4 plan): the second-order coefficients with a
/// listed pair, as case K3 for the set `all` at the smaller scale: the
/// dimer with the pair of every site listed at `(U', J)` and the
/// per-orbital lists at zero, the exact reference built the same way,
/// passes the thresholds of case K3, and its coefficients equal those of
/// the per-orbital lists to the rounding.
#[test]
fn k6_weak_coupling_with_a_listed_pair() {
    let (beta, mu) = (5.0, 1.0);
    let (scale, x) = ((2.0, 1.2, 0.3), 0.025);
    let (u, up, j) = (scale.0 * x, scale.1 * x, scale.2 * x);
    let zero = Coupling::constant(0.0);
    let pairs = |up: f64, j: f64| (vec![(0, 1, up), (2, 3, up)], vec![(0, 1, j), (2, 3, j)]);
    let listed = kanamori_dimer(1.0, Coupling::constant(u), zero.clone(), zero.clone(), mu)
        .with_kanamori_pairs(pairs(up, j).0, pairs(up, j).1)
        .unwrap();
    let ed_listed = ed_model(2, 1.0, u, 0.0, 0.0, mu).with_pairs(pairs(up, j).0, pairs(up, j).1);
    let averaged = kanamori_dimer(
        1.0,
        Coupling::constant(u),
        Coupling::constant(up),
        Coupling::constant(j),
        mu,
    );
    let ed_averaged = ed_model(2, 1.0, u, up, j, mu);
    let a = second_order_coefficients(x, &listed, &ed_listed, (u, up, j), beta);
    let b = second_order_coefficients(x, &averaged, &ed_averaged, (u, up, j), beta);
    let (dn_2b, dn_ed, de_2b, de_ed, field_diff) = a;
    let worst = [a.0 - b.0, a.1 - b.1, a.2 - b.2, a.3 - b.3]
        .iter()
        .map(|d| d.abs())
        .fold(0.0f64, f64::max);
    eprintln!(
        "K6: listed pair at x = {x}: dN/x^2: 2B {dn_2b:+.5} ED {dn_ed:+.5} | dE_int/site/x^2: 2B {de_2b:+.5} ED {de_ed:+.5} | Hartree field {field_diff:.3e} | against the per-orbital lists {worst:.3e}"
    );
    assert_second_order("listed pair", a);
    assert!(
        worst <= 1e-9,
        "the listed pair is not the average of the lists: {worst:.3e}"
    );
}

/// Case K4: the Kanamori interaction is particle-hole symmetric about
/// `mu_ph = (U + 2 U' - J) / 2`, and so is the second Born: the densities
/// of the dimer at `mu_ph + delta` and `mu_ph - delta` add up to one
/// spin-orbital by spin-orbital, which pins the relative sign of the
/// spin flip and the pair hopping.
#[test]
fn k4_particle_hole_symmetry() {
    let (u, up, j) = (1.0, 0.75, 0.125);
    let mu_ph = 0.5 * (u + 2.0 * up - j);
    let densities = |mu: f64| -> Vec<f64> {
        let cluster = kanamori_dimer(
            1.0,
            Coupling::constant(u),
            Coupling::constant(up),
            Coupling::constant(j),
            mu,
        );
        let run = short_run(&cluster, 2, 0.5, 3);
        let (g, _, _) = solve_k2b(&run, &cluster);
        let rho = density_matrix(g.get(K, 0), MATSUBARA);
        (0..8).map(|a| rho.get(a, a).re).collect()
    };
    let mut worst = 0.0f64;
    for delta in [0.2, 0.4] {
        let plus = densities(mu_ph + delta);
        let minus = densities(mu_ph - delta);
        let d = plus
            .iter()
            .zip(&minus)
            .map(|(a, b)| (a + b - 1.0).abs())
            .fold(0.0f64, f64::max);
        eprintln!("K4: delta = {delta}: max |n(mu_ph + delta) + n(mu_ph - delta) - 1| = {d:.3e}");
        worst = worst.max(d);
    }
    assert!(worst <= 1e-11, "particle-hole symmetry: {worst:.3e}");
}

/// Case R1: the golden case of P3, the Hubbard dimer quench `U: 0 -> 2`
/// at `mu = 1`, is reproduced through the tuple list by the Kanamori
/// second Born.
#[test]
fn r1_hubbard_golden_through_kanamori() {
    let cluster = hubbard_dimer(Coupling::driven(0.0, 2.0, Drive::step(0.0)), 1.0);
    let run = kanamori_run(&cluster, 4);
    let (g, sigma, born) = solve_k2b(&run, &cluster);
    let s = series_k2b(&run, &g, &sigma, &born);
    let worst = golden_difference(
        &golden_path("p3-2b-chain-quench"),
        &golden_rows(&run, &g, &s),
    );
    eprintln!("R1: golden standard of P3 through the Kanamori tuples: {worst:.3e}");
    assert!(worst <= 1e-12, "P3 golden: {worst:.3e}");
}

/// Case R2: with `J = 0` the Kanamori vertex is the density-density one
/// with `U'` between the orbitals: the trajectories of the Kanamori and
/// the density-density Hartree-Fock and second Born agree on the atom and
/// on the dimer at every step of a short grid, `N`, `E_tot` and the
/// density matrix included.
#[test]
fn r2_j_zero_trajectory_matches_the_density_density_approximations() {
    let atom = kanamori_atom(
        Coupling::constant(1.0),
        Coupling::constant(0.6),
        Coupling::constant(0.0),
        1.5,
    );
    let atom_v = bonded_atom(1.0, 0.6, 1.5);
    let dimer = kanamori_dimer(
        1.0,
        Coupling::constant(1.0),
        Coupling::constant(0.6),
        Coupling::constant(0.0),
        1.5,
    );
    let dimer_v = bonded_dimer(1.0, 1.0, 0.6, 1.5);
    let mut worst = 0.0f64;
    for (k, v) in [(&atom, &atom_v), (&dimer, &dimer_v)] {
        let run = short_run(k, 2, 0.5, 5);
        let (ga, sigma, born) = solve_k2b(&run, k);
        let sa = series_k2b(&run, &ga, &sigma, &born);
        let (gb, sigma, born) = solve_2b(&run, v);
        let sb = series_2b(&run, &gb, &sigma, &born);
        let diff = trajectory_difference(&run, &ga, &sa, &gb, &sb);
        eprintln!("R2: second Born, {} site(s): {diff:.3e}", k.n_sites());
        worst = worst.max(diff);
        let (ga, sa) = solve_khf(&run, k);
        let (gb, sb) = solve_hf(&run, v);
        let diff = trajectory_difference(&run, &ga, &sa, &gb, &sb);
        eprintln!("R2: Hartree-Fock, {} site(s): {diff:.3e}", k.n_sites());
        worst = worst.max(diff);
    }
    assert!(
        worst <= 1e-12,
        "J = 0 against the density-density vertex: {worst:.3e}"
    );
}

/// Case S: the undriven Kanamori atom and dimer are stationary under the
/// Kanamori Hartree-Fock and second Born: `N(t)`, `E_tot(t)` and the
/// spin-orbital densities stay at their Matsubara values.
#[test]
fn s_undriven_kanamori_is_stationary() {
    let atom = kanamori_atom(
        Coupling::constant(2.0),
        Coupling::constant(1.2),
        Coupling::constant(0.3),
        1.5,
    );
    let dimer = kanamori_dimer(
        1.0,
        Coupling::constant(2.0),
        Coupling::constant(1.2),
        Coupling::constant(0.3),
        1.5,
    );
    for order in [2, 4] {
        let tol = stationarity_tolerance(order);
        for cluster in [&atom, &dimer] {
            let run = kanamori_run(cluster, order);
            let (g, s) = solve_khf(&run, cluster);
            let (dn, de, dr) = stationarity(&run, &g, &s);
            eprintln!(
                "S: HF order {order} sites {}: |dN|/N {dn:.3e} |dE|/N {de:.3e} |drho| {dr:.3e}",
                cluster.n_sites()
            );
            assert!(
                dn <= tol && de <= tol && dr <= tol,
                "HF order {order}, {} sites: {dn:.3e} {de:.3e} {dr:.3e}",
                cluster.n_sites()
            );
            let (g, sigma, born) = solve_k2b(&run, cluster);
            let s = series_k2b(&run, &g, &sigma, &born);
            let (dn, de, dr) = stationarity(&run, &g, &s);
            eprintln!(
                "S: 2B order {order} sites {}: |dN|/N {dn:.3e} |dE|/N {de:.3e} |drho| {dr:.3e}",
                cluster.n_sites()
            );
            assert!(
                dn <= tol && de <= tol && dr <= tol,
                "2B order {order}, {} sites: {dn:.3e} {de:.3e} {dr:.3e}",
                cluster.n_sites()
            );
        }
    }
}

/// Case C: after a quench of `J` or of `U'` at `t = 0` the particle number
/// and the total energy of the Kanamori dimer are conserved by the
/// Kanamori second Born.
#[test]
fn c_quenches_conserve() {
    let quench_j = kanamori_dimer(
        1.0,
        Coupling::constant(2.0),
        Coupling::constant(1.2),
        Coupling::driven(0.1, 0.5, Drive::step(0.0)),
        1.5,
    );
    let quench_up = kanamori_dimer(
        1.0,
        Coupling::constant(2.0),
        Coupling::driven(0.6, 1.2, Drive::step(0.0)),
        Coupling::constant(0.3),
        1.5,
    );
    for order in [2, 4] {
        let tol = conservation_tolerance(order);
        for (name, cluster) in [("J", &quench_j), ("U'", &quench_up)] {
            let run = kanamori_run(cluster, order);
            let (g, sigma, born) = solve_k2b(&run, cluster);
            let s = series_k2b(&run, &g, &sigma, &born);
            let (dn, de) = s.conservation(run.contour.dt(), 0.0);
            eprintln!("C: quench of {name} order {order}: |dN|/N {dn:.3e} |dE|/N {de:.3e}");
            assert!(
                dn <= tol && de <= tol,
                "quench of {name}, order {order}: {dn:.3e} {de:.3e}"
            );
        }
    }
}

/// Case J1 (V21 of the v5 plan): `J'` equal to `J` is the default. The
/// atom without `with_pair_hopping` and the atom with `J'` set to the
/// driven `J` explicitly have the same second Born trajectory, bit for
/// bit; `J'` quenched to another value changes it.
#[test]
fn j1_default_jp_is_j() {
    let implicit = atom_quench();
    let same = atom_quench()
        .with_pair_hopping(
            vec![Coupling::driven(0.1, 0.5, Drive::step(0.0)); 2],
            vec![],
        )
        .unwrap();
    let apart = atom_quench()
        .with_pair_hopping(
            vec![Coupling::driven(0.1, 0.2, Drive::step(0.0)); 2],
            vec![],
        )
        .unwrap();
    let run = short_run(&implicit, 4, 0.5, 10);
    let (g0, _, _) = solve_k2b(&run, &implicit);
    let (g1, _, _) = solve_k2b(&run, &same);
    let (g2, _, _) = solve_k2b(&run, &apart);
    let same = components_difference(&run, &g0, &g1);
    let apart = components_difference(&run, &g0, &g2);
    eprintln!("J1: J' = J explicit {same:.3e}, J' quenched to 0.2 {apart:.3e}");
    assert_eq!(same, 0.0);
    assert!(apart > 1e-6, "{apart:.3e}");
}

/// Case K3b (V21 of the v5 plan): with the pair hopping switched off
/// (`J' = 0`) at a non-zero spin-flip `J`, as in case K3, the second
/// Born is correct to the second order against the exact state and the
/// Hartree-Fock block of the undriven dimer is the Hartree field (the
/// Fock term vanishes for the dimer, so `J'` does not enter it).
#[test]
fn k3b_weak_coupling_with_the_pair_hopping_off() {
    let (beta, mu, t) = (5.0, 1.0, 1.0);
    let scale = (2.0, 1.2, 0.3);
    for x in [0.05, 0.025] {
        let (u, up, j) = (scale.0 * x, scale.1 * x, scale.2 * x);
        let cluster = kanamori_dimer(
            t,
            Coupling::constant(u),
            Coupling::constant(up),
            Coupling::constant(j),
            mu,
        )
        .with_pair_hopping(vec![Coupling::constant(0.0); 4], vec![])
        .unwrap();
        let ed = ed_model(2, t, u, up, j, mu).with_pair_hopping(vec![0.0; 4], vec![]);
        let c = second_order_coefficients(x, &cluster, &ed, (u, up, j), beta);
        let (dn_2b, dn_ed, de_2b, de_ed, field_diff) = c;
        eprintln!(
            "K3b: J' = 0 at x = {x}: dN/x^2: 2B {dn_2b:+.5} ED {dn_ed:+.5} | dE_int/site/x^2: 2B {de_2b:+.5} ED {de_ed:+.5} | Hartree field {field_diff:.3e}"
        );
        if x == 0.025 {
            assert_second_order("J' = 0", c);
        }
    }
}

/// Case C2 (V21 of the v5 plan): a quench of `J'` alone and a quench of
/// `J` at `J' = 0` conserve the particle number and the total energy of
/// the Kanamori dimer under the Kanamori second Born.
#[test]
fn c2_quench_of_jp_conserve() {
    let quench_jp = kanamori_dimer(
        1.0,
        Coupling::constant(2.0),
        Coupling::constant(1.2),
        Coupling::constant(0.3),
        1.5,
    )
    .with_pair_hopping(
        vec![Coupling::driven(0.3, 0.6, Drive::step(0.0)); 4],
        vec![],
    )
    .unwrap();
    let quench_j = kanamori_dimer(
        1.0,
        Coupling::constant(2.0),
        Coupling::constant(1.2),
        Coupling::driven(0.1, 0.5, Drive::step(0.0)),
        1.5,
    )
    .with_pair_hopping(vec![Coupling::constant(0.0); 4], vec![])
    .unwrap();
    for order in [2, 4] {
        let tol = conservation_tolerance(order);
        for (name, cluster) in [("J'", &quench_jp), ("J at J' = 0", &quench_j)] {
            let run = kanamori_run(cluster, order);
            let (g, sigma, born) = solve_k2b(&run, cluster);
            let s = series_k2b(&run, &g, &sigma, &born);
            let (dn, de) = s.conservation(run.contour.dt(), 0.0);
            eprintln!("C2: quench of {name} order {order}: |dN|/N {dn:.3e} |dE|/N {de:.3e}");
            assert!(
                dn <= tol && de <= tol,
                "quench of {name}, order {order}: {dn:.3e} {de:.3e}"
            );
        }
    }
}

/// Case W: at the particle-hole symmetric point
/// `mu_ph = (U + 2 U' - J) / 2` the atom holds `N = 2` at any coupling,
/// and the correlated energy correction `E_tot_2B - E_tot_HF` scales as
/// the square of the couplings scaled together (Hartree-Fock is exact to
/// first order at a fixed density).
#[test]
fn w_weak_coupling_scaling() {
    let mut correction = Vec::new();
    for s in [0.2, 0.1, 0.05] {
        let (u, up, j) = (2.0 * s, 1.2 * s, 0.3 * s);
        let mu = 0.5 * (u + 2.0 * up - j);
        let cluster = kanamori_atom(
            Coupling::constant(u),
            Coupling::constant(up),
            Coupling::constant(j),
            mu,
        );
        let run = kanamori_run(&cluster, 2);
        let (_, s_hf) = solve_khf(&run, &cluster);
        let (g, sigma, born) = solve_k2b(&run, &cluster);
        let s_2b = series_k2b(&run, &g, &sigma, &born);
        let diff = s_2b.etot[0] - s_hf.etot[0];
        eprintln!(
            "W: s = {s}: N_HF {:.9} N_2B {:.9} E_HF {:.9} E_2B {:.9} dE/s^2 {:+.6}",
            s_hf.n_m,
            s_2b.n_m,
            s_hf.etot[0],
            s_2b.etot[0],
            diff / (s * s)
        );
        correction.push(diff / (s * s));
    }
    let relative = (correction[1] - correction[2]).abs() / correction[2].abs().max(1e-12);
    assert!(relative <= 0.1, "relative difference {relative:.3}");
}

/// Case E: the densities, the interaction energy per site
/// and `G^M_{00}(beta / 2)` at half filling of the Kanamori atom and
/// dimer, `U' = U - 2 J`, `J = U / 8`, against the exact diagonalization,
/// on the equilibrium alone (a short grid), under `--nocapture`. The
/// interaction energy per site of the second Born at `U = 2` is asserted at
/// 1.5 times the documented values (`docs/acceptance/p8-cases.md`, section
/// 2.3).
#[test]
fn e_error_curves_against_the_exact_diagonalization() {
    let beta = 5.0;
    for sites in [1, 2] {
        eprintln!(
            "# E: {sites} site(s) with two orbitals, half filling, U' = U - 2J, J = U/8, beta = {beta}, order 2"
        );
        eprintln!(
            "# columns: U mu | n_(0 up): ED HF 2B | n_(1 up): ED HF 2B | E_int per site: ED HF 2B | G_00(beta/2): ED HF 2B"
        );
        for u in [0.5, 1.0, 2.0, 3.0] {
            let (j, up) = (u / 8.0, u - 2.0 * (u / 8.0));
            let mu = half_filling_mu(sites, 1.0, u, up, j, beta);
            let model = ed_model(sites, 1.0, u, up, j, mu);
            let state = ThermalState::new(&model, beta);
            let ed = ed_observables(&model, &state, beta);
            let couplings = (
                Coupling::constant(u),
                Coupling::constant(up),
                Coupling::constant(j),
            );
            let cluster = if sites == 1 {
                kanamori_atom(couplings.0, couplings.1, couplings.2, mu)
            } else {
                kanamori_dimer(1.0, couplings.0, couplings.1, couplings.2, mu)
            };
            let run = short_run(&cluster, 2, 0.5, 3);
            let (g, s) = solve_khf(&run, &cluster);
            let hf = green_observables(&run, &g, &s);
            let (g, sigma, born) = solve_k2b(&run, &cluster);
            let s = series_k2b(&run, &g, &sigma, &born);
            let two_b = green_observables(&run, &g, &s);
            // docs/acceptance/p8-cases.md, section 2.3: 1.476 against 1.288
            // on the atom and 1.761 against 1.858 on the dimer
            if u == 2.0 {
                let error = (two_b.2 - ed.2).abs();
                let limit = if sites == 1 { 1.5 * 0.188 } else { 1.5 * 0.097 };
                eprintln!("E: {sites} site(s): |E_int/site - ED| at U = 2 {error:.4e}");
                assert!(
                    error <= limit,
                    "{sites} site(s): interaction energy at U = 2: {error:.4e}"
                );
            }
            eprintln!(
                "{u} {mu:.6} | {:.6} {:.6} {:.6} | {:.6} {:.6} {:.6} | {:.6} {:.6} {:.6} | {:.6} {:.6} {:.6}",
                ed.0, hf.0, two_b.0, ed.1, hf.1, two_b.1, ed.2, hf.2, two_b.2, ed.3, hf.3, two_b.3
            );
        }
    }
}

/// Case G: the golden standard of the quench of `J` is reproduced.
#[test]
fn g_golden_kanamori_atom_quench() {
    let cluster = atom_quench();
    let run = kanamori_run(&cluster, 4);
    let (g, sigma, born) = solve_k2b(&run, &cluster);
    let s = series_k2b(&run, &g, &sigma, &born);
    let worst = golden_difference(
        &golden_path("p8-kanamori-atom-quench"),
        &golden_rows(&run, &g, &s),
    );
    eprintln!("G: golden standard of the Kanamori atom quench reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the active test profile (ignored; the file is
/// updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_kanamori_atom_quench() {
    let cluster = atom_quench();
    let run = kanamori_run(&cluster, 4);
    let (g, sigma, born) = solve_k2b(&run, &cluster);
    let s = series_k2b(&run, &g, &sigma, &born);
    let path = golden_path("p8-kanamori-atom-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_00", "gless_00"],
        &golden_rows(&run, &g, &s),
    )
    .unwrap();
}

/// Case P (PLAN.md 6.4): the undriven Kanamori dimer under the second
/// Born, order 4, on the grid of the release profile is the measured run
/// of the wall time and the peak resident memory, and it is stationary
/// within the frozen threshold of case S. The quick profile does not run
/// the case: the measured row is a release-grid row.
#[test]
fn p_kanamori_dimer_run() {
    if !is_release() {
        eprintln!("P: measured in the release profile only");
        return;
    }
    let dimer = kanamori_dimer(
        1.0,
        Coupling::constant(2.0),
        Coupling::constant(1.2),
        Coupling::constant(0.3),
        1.5,
    );
    let run = kanamori_run(&dimer, 4);
    let clock = Instant::now();
    let (g, sigma, born) = solve_k2b(&run, &dimer);
    eprintln!(
        "P: Kanamori 2B dimer, order 4, nt {} ntau {}: {:.2} s",
        run.contour.nt,
        run.contour.ntau,
        clock.elapsed().as_secs_f64()
    );
    let s = series_k2b(&run, &g, &sigma, &born);
    let (dn, de, dr) = stationarity(&run, &g, &s);
    let tol = stationarity_tolerance(4);
    assert!(
        dn <= tol && de <= tol && dr <= tol,
        "{dn:.3e} {de:.3e} {dr:.3e}"
    );
}
