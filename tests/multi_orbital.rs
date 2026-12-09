//
// Project : QuYuan (曲院)
// File    : tests/multi_orbital.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the multi-orbital FLEX and TOA
//

//! The acceptance cases of the multi-orbital form of FLEX and TOA (V10b
//! of the v4 plan, gap G30; `docs/theory/flex.md` and `docs/theory/toa.md`,
//! section 12): the approximations of a cluster whose sites carry several
//! orbitals with the intra-orbital `U` alone. M1 the isomorphism on the
//! cluster: one site with two orbitals is two single-orbital sites. M2 the
//! momentum-space FLEX and TOA against the cluster ones on the rings of
//! `N = 2, 3, 4` cells with two orbitals. M3 the conservation after a
//! quench. M4 the weak-coupling error against the exact diagonalization
//! scaling as the fourth power of the coupling. M5 the golden standard of
//! the active test profile `tests/golden/v4-multi-orbital-flex-quench.txt`
//! (and `-release.txt`), written by `write_golden_multi_orbital_flex_quench`
//! (ignored).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use feynman::ed::{KanamoriModel, ThermalState};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling, Drive, Lattice, Term};
use feynman::sigma::{Flex, KPointFlex, KPointToa, SecondBorn, Toa};

use feynman::output::write_table;

use util::{LatticeRun, Run, Solved};

use util::{
    HSTEP, K, cluster_run, dense_difference, fourier_to_cluster_orbitals, golden_path, is_release,
    max_abs_difference,
};

/// The inverse temperature of the runs of case M4.
const BETA: f64 = 10.0;

/// The number of Matsubara points of the runs of case M4.
const NTAU: i64 = 64;

/// The Matsubara elements `(a, b)` of the two-orbital atom that are
/// compared in case M4: the spin-orbitals `0 = (o 0, up)`,
/// `1 = (o 0, down)`, `2 = (o 1, up)` and `3 = (o 1, down)`.
const ELEMENTS: [(usize, usize); 4] = [(0, 0), (0, 1), (0, 2), (2, 3)];

/// The quench `U: u0 -> u1` at `t = 0`.
fn quench(u0: f64, u1: f64) -> Coupling {
    Coupling::driven(u0, u1, Drive::step(0.0))
}

/// The approximations of the cases.
#[derive(Clone, Copy)]
enum Approx {
    /// The second Born approximation, the contrast of case M4.
    Born,

    /// FLEX.
    Flex,

    /// TOA.
    Toa,
}

impl Approx {
    /// The name in the messages.
    fn name(self) -> &'static str {
        match self {
            Approx::Born => "2b",
            Approx::Flex => "FLEX",
            Approx::Toa => "TOA",
        }
    }

    /// Solves `cluster` on `run`: `G`, the two-time self-energy and the
    /// instantaneous block of the approximation per library step.
    fn solve(
        self,
        run: &Run,
        cluster: &Cluster,
    ) -> (GreenSet, GreenSet, Box<dyn Fn(i64) -> DenseMat>) {
        let (nt, dt) = (run.contour.nt, run.contour.dt());
        match self {
            Approx::Born => {
                let mut born = SecondBorn::new(cluster, nt, dt);
                let (g, sigma) = run.solve(&mut born);
                (
                    g,
                    sigma,
                    Box::new(move |tstp| born.sigma_hartree_at(tstp).clone()),
                )
            }
            Approx::Flex => {
                let mut flex = Flex::new(cluster, nt, dt);
                let (g, sigma) = run.solve(&mut flex);
                (
                    g,
                    sigma,
                    Box::new(move |tstp| flex.sigma_hartree_at(tstp).clone()),
                )
            }
            Approx::Toa => {
                let mut toa = Toa::new(cluster, nt, dt);
                let (g, sigma) = run.solve(&mut toa);
                (
                    g,
                    sigma,
                    Box::new(move |tstp| toa.sigma_hartree_at(tstp).clone()),
                )
            }
        }
    }

    /// Solves `cluster` on `run` with its observables.
    fn solved(self, run: &Run, cluster: &Cluster) -> (GreenSet, GreenSet, Solved) {
        let (g, sigma, hartree) = self.solve(run, cluster);
        let s = Solved::new(run, &g, &sigma, &hartree);
        (g, sigma, s)
    }
}

/// The two site-orbitals `0` and `1` joined by the hopping `t`, with the
/// on-site energies `eps`, the interactions `u` and `mu`: one site with
/// two orbitals (`one_site`), or two single-orbital sites.
fn two_site_orbitals(one_site: bool, eps: [f64; 2], t: f64, u: [Coupling; 2], mu: f64) -> Cluster {
    let (sites, orb) = if one_site { (1, 2) } else { (2, 1) };
    Cluster::new(
        sites,
        orb,
        eps.map(Coupling::constant).to_vec(),
        vec![(0, 1, Coupling::constant(t))],
        u.to_vec(),
        vec![],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// The dense block of a cluster run.
fn single(g: &GreenSet) -> &ContourGreen {
    g.get(K, 0)
}

/// Case M1: the isomorphism on the cluster. A site with two orbitals and
/// the intra-orbital `U` alone is two single-orbital sites
/// (`docs/theory/flex.md`, section 12): under FLEX and under TOA the two
/// layouts give the same `G` and `Sigma`, on the grid of the profile,
/// with a quench of `U` on one of the two and different on-site energies
/// (the site-orbitals are not equivalent).
#[test]
fn m1_one_site_with_two_orbitals_is_two_sites() {
    let order = if is_release() { 4 } else { 2 };
    let build = |one_site: bool| {
        two_site_orbitals(
            one_site,
            [0.0, 0.2],
            -0.7,
            [quench(0.5, 1.5), Coupling::constant(0.8)],
            0.6,
        )
    };
    let (a, b) = (build(true), build(false));
    for approx in [Approx::Flex, Approx::Toa] {
        let (ga, sa, _) = approx.solve(&Run::new(&a, order, 0.5), &a);
        let (gb, sb, _) = approx.solve(&Run::new(&b, order, 0.5), &b);
        let (dg, ds) = (
            max_abs_difference(ga.get(K, 0), gb.get(K, 0)),
            max_abs_difference(sa.get(K, 0), sb.get(K, 0)),
        );
        eprintln!("M1: {}: G {dg:.3e}, Sigma {ds:.3e}", approx.name());
        assert!(
            dg <= 1e-13 && ds <= 1e-13,
            "{}: G {dg:.3e}, Sigma {ds:.3e}",
            approx.name()
        );
    }
}

/// The ring of `n` cells with two orbitals per cell in momentum space and
/// its real-space cluster: the hoppings `t0` and `t1` between the
/// orbitals `0` and `1` of neighbouring cells, the hopping `t01` between
/// the two orbitals of a cell, the on-site energies `eps`, the
/// interactions `u` per site-orbital and `mu`. The cluster site-orbital is
/// `cell * 2 + orbital`; a ring of two cells carries the double hopping
/// between its two cells, the two directions of the ring being the same
/// bond.
fn orbital_ring(
    n: usize,
    t0: f64,
    t1: f64,
    t01: f64,
    eps: [f64; 2],
    u: [Coupling; 2],
    mu: f64,
) -> (Lattice, Cluster) {
    let c = Coupling::constant;
    let lattice = Lattice::new(
        vec![n],
        vec![vec![1.0]],
        vec![vec![0.0]],
        2,
        eps.map(c).to_vec(),
        vec![
            Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: c(t0),
            },
            Term {
                a: 1,
                b: 1,
                r: vec![1],
                c: c(t1),
            },
            Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: c(t01),
            },
        ],
        u.to_vec(),
        vec![],
        c(mu),
    )
    .unwrap();
    let (factor, bonds): (f64, Vec<usize>) = if n == 2 {
        (2.0, vec![0])
    } else {
        (1.0, (0..n).collect())
    };
    let mut hopping = Vec::new();
    for cell in bonds {
        let next = (cell + 1) % n;
        hopping.push((2 * cell, 2 * next, c(factor * t0)));
        hopping.push((2 * cell + 1, 2 * next + 1, c(factor * t1)));
    }
    for cell in 0..n {
        hopping.push((2 * cell, 2 * cell + 1, c(t01)));
    }
    let cluster = Cluster::new(
        n,
        2,
        (0..n).flat_map(|_| eps.map(c)).collect(),
        hopping,
        (0..n).flat_map(|_| u.iter().cloned()).collect(),
        vec![],
        c(mu),
    )
    .unwrap();
    (lattice, cluster)
}

/// Case M2: the rings `N = 2, 3, 4` of cells with two orbitals, the
/// quench `U: 0 -> 2` on the orbital `0` of every cell at `mu = 1`,
/// order 2, a short grid: `G` and `Sigma` of the momentum-space FLEX and
/// TOA against the cluster ones, component by component after the Fourier
/// transform of the `2 x 2` blocks (`docs/theory/flex.md`, section 12,
/// the check 3).
#[test]
fn m2_rings_match_the_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    for n in [2, 3, 4] {
        let (lattice, cluster) = orbital_ring(
            n,
            -1.0,
            -0.8,
            -0.3,
            [0.0, 0.1],
            [quench(0.0, 2.0), Coupling::constant(1.0)],
            1.0,
        );
        let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, &cluster, 0.5);
        for flex in [true, false] {
            let (name, (gk, sk), (gc, sc)) = if flex {
                (
                    "FLEX",
                    run.solve(&mut KPointFlex::new(&lattice, nt, hstep)),
                    crun.solve(&mut Flex::new(&cluster, nt, hstep)),
                )
            } else {
                (
                    "TOA",
                    run.solve(&mut KPointToa::new(&lattice, nt, hstep)),
                    crun.solve(&mut Toa::new(&cluster, nt, hstep)),
                )
            };
            let dg = dense_difference(&fourier_to_cluster_orbitals(&run, &gk), single(&gc));
            let ds = dense_difference(&fourier_to_cluster_orbitals(&run, &sk), single(&sc));
            eprintln!("M2: N = {n}, {name}: G {dg:.3e}, Sigma {ds:.3e}");
            assert!(
                dg <= 1e-10 && ds <= 1e-10,
                "N = {n}, {name}: G {dg:.3e}, Sigma {ds:.3e}"
            );
        }
    }
}

/// The cluster of cases M3 and M5: the ring of two cells with two
/// orbitals, the quench `U: 1 -> 2` on the orbital `0` of every cell at
/// `t = 0`, `mu = 1`.
fn quench_cluster() -> Cluster {
    orbital_ring(
        2,
        -1.0,
        -0.8,
        -0.3,
        [0.0, 0.1],
        [quench(1.0, 2.0), Coupling::constant(1.0)],
        1.0,
    )
    .1
}

/// Case M3: `N` and the total energy are conserved after a quench on the
/// multi-orbital cluster, on the grid of the profile; the drifts stay
/// below `5e-3` on the interval of the constant Hamiltonian, as the FLEX
/// of the single-orbital cluster (`tests/flex.rs`, case C).
#[test]
fn m3_conservation_after_the_quench() {
    let order = if is_release() { 4 } else { 2 };
    let cluster = quench_cluster();
    let run = Run::new(&cluster, order, 0.5);
    for approx in [Approx::Flex, Approx::Toa] {
        let (_, _, s) = approx.solved(&run, &cluster);
        let (dn, de) = s.conservation(run.contour.dt(), 0.0);
        eprintln!("M3: {}: |dN|/N {dn:.3e}, |dE|/N {de:.3e}", approx.name());
        assert!(
            dn <= 5e-3 && de <= 5e-3,
            "{}: |dN|/N {dn:.3e}, |dE|/N {de:.3e}",
            approx.name()
        );
    }
}

/// The two-orbital atom at the coupling `l`: the hopping `- 0.5` between
/// the orbitals, `U = l` on both, no `U'` or `J`, `mu = 0.5`.
fn atom(l: f64) -> Cluster {
    Cluster::new(
        1,
        2,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(-0.5))],
        vec![Coupling::constant(l); 2],
        vec![],
        Coupling::constant(0.5),
    )
    .unwrap()
}

/// The exact-diagonalization model of the atom.
fn ed_atom(l: f64) -> KanamoriModel {
    KanamoriModel::new(
        1,
        2,
        vec![0.0; 2],
        vec![(0, 1, -0.5)],
        vec![l; 2],
        vec![0.0; 2],
        vec![0.0; 2],
        0.5,
    )
}

/// The Matsubara elements `G^M_{a b} (tau_m)` of the exact thermal state
/// of the atom, at every Matsubara point.
fn exact(l: f64) -> Vec<f64> {
    let model = ed_atom(l);
    let state = ThermalState::new(&model, BETA);
    let mut out = Vec::new();
    for (a, b) in ELEMENTS {
        for m in 0..=NTAU {
            out.push(state.green(&model, a, b, m as f64 * BETA / NTAU as f64));
        }
    }
    out
}

/// The Matsubara elements of the self-consistent run of `approx` on the
/// atom, on a weak-coupling grid.
fn approximated(approx: Approx, l: f64) -> Vec<f64> {
    let cluster = atom(l);
    let run = Run::with_grid(&cluster, 4, 0.5, 4, NTAU, BETA, HSTEP);
    let (g, _, _) = approx.solve(&run, &cluster);
    let gb = single(&g);
    let mut out = Vec::new();
    for (a, b) in ELEMENTS {
        for m in 0..=NTAU {
            out.push(gb.mat.block(m as usize)[a * 4 + b].re);
        }
    }
    out
}

/// The largest absolute difference of two vectors.
fn distance(x: &[f64], y: &[f64]) -> f64 {
    x.iter()
        .zip(y)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max)
}

/// Case M4: the weak-coupling error against the exact thermal state
/// (`KanamoriModel` at `U' = J = 0`). FLEX and TOA are exact through the
/// third order on the multi-orbital cluster, so their distance `e` to
/// the exact Matsubara elements scales as the fourth power of the
/// coupling: the exponent `log2 (e (l) / e (l / 2))` between the two
/// smallest of the scales `1 / 4` to `1 / 32` is `4` within `0.5`, while
/// the second Born, which lacks the third order, gives `3`. The scales
/// must be that small: the higher orders of the error are large on this
/// atom, and the exponent between `1 / 2` and `1 / 4` measures them
/// (`1.43` for the second Born, `2.42` for FLEX and `2.85` for TOA).
/// The distance is the error of the approximation and not of the grid:
/// `64`, `128` and `256` Matsubara points give the same values to three
/// digits.
#[test]
fn m4_weak_coupling_error_scales_as_the_fourth_power() {
    for approx in [Approx::Born, Approx::Flex, Approx::Toa] {
        let mut e = Vec::new();
        for l in [0.25, 0.125, 0.0625, 0.03125] {
            e.push(distance(&approximated(approx, l), &exact(l)));
        }
        let (previous, exponent) = ((e[1] / e[2]).log2(), (e[2] / e[3]).log2());
        eprintln!(
            "M4: {}: e(1/4) {:.3e}, e(1/8) {:.3e}, e(1/16) {:.3e}, e(1/32) {:.3e}, exponents {previous:.3}, {exponent:.3}",
            approx.name(),
            e[0],
            e[1],
            e[2],
            e[3]
        );
        let (lo, hi) = if matches!(approx, Approx::Born) {
            (2.5, 3.5)
        } else {
            (3.5, 4.5)
        };
        assert!(
            lo <= exponent && exponent <= hi,
            "{}: exponent {exponent:.3}",
            approx.name()
        );
    }
}

/// The weights of the four-point formula for the third-order coefficient
/// of a function of the coupling tabulated at `l0, l0 / 2, l0 / 4,
/// l0 / 8`: they remove the first, second and fourth orders and keep
/// the constant term (`tests/toa.rs`, the case E1).
const WEIGHTS: [f64; 4] = [-8.0 / 3.0, 176.0 / 3.0, -832.0 / 3.0, 1024.0 / 3.0];

/// The third-order coefficient, at every element, of a function of the
/// coupling tabulated at `l0, l0 / 2, l0 / 4, l0 / 8`.
fn third_order(values: [Vec<f64>; 4]) -> Vec<f64> {
    let n = values[0].len();
    (0..n)
        .map(|i| {
            values
                .iter()
                .zip(WEIGHTS)
                .map(|(x, w)| w * x[i])
                .sum::<f64>()
        })
        .collect()
}

/// The elementwise difference of two vectors.
fn difference(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

/// The largest absolute value of a vector.
fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0.0f64, f64::max)
}

/// The bounds of case M6: the fractions of the exact pair that the
/// distances of TOA and of FLEX stay below, at the bases `l0 = 1/8` and
/// `l0 = 1/16` (three times the measured values).
const LIMITS: [[f64; 2]; 2] = [[0.9, 1.3], [0.42, 0.52]];

/// Case M6 (the decision D11 = B of the owner): the third order of the
/// multi-orbital FLEX and TOA is the exact one, in the literal form of
/// the plan. On the two-orbital atom of case M4 the Matsubara elements
/// of the exact thermal state, of the second Born, of FLEX and of TOA at
/// `l0`, `l0 / 2`, `l0 / 4` and `l0 / 8` go through the four-point
/// formula for the third-order coefficient (`tests/toa.rs`, the case
/// E1). The formula removes the first, second and fourth orders and
/// keeps the constant term, so the free value is subtracted from every
/// table first; the second Born carries a third-order term of its own
/// through its Hartree part, so the coefficients are compared as the
/// differences to the second Born: `FLEX - 2B` and `TOA - 2B` against
/// the exact pair `ED - 2B`. FLEX and TOA are exact through the third
/// order: each difference agrees with the pair up to the fifth order
/// left by the formula. The distance is a fraction of the pair, 0.29
/// and 0.42 at `l0 = 1/8` and 0.14 and 0.17 at `l0 = 1/16` (the bounds
/// are three times the measured values), and shrinks by more than
/// twenty when `l0` is halved (measured 27 and 32). A candidate without
/// any third order, the zero, sits at exactly the norm of the pair, which
/// the bounds reject.
#[test]
fn m6_third_order_against_ed() {
    let free = exact(0.0);
    let mut residual = [[0.0f64; 2]; 2];
    for (b, l0) in [0.125, 0.0625].into_iter().enumerate() {
        let couplings = [l0, l0 / 2.0, l0 / 4.0, l0 / 8.0];
        let coefficient =
            |x: fn(f64) -> Vec<f64>| third_order(couplings.map(|l| difference(&x(l), &free)));
        let pair_exact = coefficient(exact);
        let born = coefficient(|l| approximated(Approx::Born, l));
        let flex = coefficient(|l| approximated(Approx::Flex, l));
        let toa = coefficient(|l| approximated(Approx::Toa, l));
        let pair = difference(&pair_exact, &born);
        let size = norm(&pair);
        residual[b] = [
            distance(&pair, &difference(&toa, &born)),
            distance(&pair, &difference(&flex, &born)),
        ];
        let [limit_toa, limit_flex] = LIMITS[b];
        assert!(
            residual[b][0] <= limit_toa * size && residual[b][1] <= limit_flex * size,
            "l0 {l0}: |ED - TOA| {:.3e}, |ED - FLEX| {:.3e}, the pair {size:.3e}",
            residual[b][0],
            residual[b][1]
        );
        // the negative control: a candidate without any third order, the
        // zero, sits at exactly the norm of the pair, which the bounds
        // `LIMITS` reject
        let zero = vec![0.0; pair.len()];
        assert!(
            (distance(&zero, &pair) - size).abs() <= 1e-12 * size,
            "l0 {l0}: the zero candidate is at {:.3e} from the pair of norm {size:.3e}",
            distance(&zero, &pair)
        );
    }
    assert!(
        residual[1][0] <= residual[0][0] / 20.0 && residual[1][1] <= residual[0][1] / 20.0,
        "the residual does not shrink with the base halved: {}, {}",
        residual[1][0] / residual[0][0],
        residual[1][1] / residual[0][1]
    );
}

/// The golden rows of the quench of the cluster of the ring of two
/// cells with two orbitals under FLEX on the grid of the active profile
/// (the run of case M3): `t`, `N`, `E_kin`, `E_pot`, `E_tot`,
/// `Re G^R_00 (t, 0)` and `Im G^<_00 (t, t)` of the dense block.
fn golden_rows() -> Vec<Vec<f64>> {
    let order = if is_release() { 4 } else { 2 };
    let cluster = quench_cluster();
    let run = Run::new(&cluster, order, 0.5);
    let (g, _, s) = Approx::Flex.solved(&run, &cluster);
    let gb = single(&g);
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

/// Case M5: the golden standard of the active test profile, the quench of
/// the cluster of the ring of two cells with two orbitals under FLEX,
/// is reproduced.
#[test]
fn m5_golden_multi_orbital_flex_quench() {
    let worst = golden_difference(&golden_path("v4-multi-orbital-flex-quench"), &golden_rows());
    eprintln!("M5: golden standard reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the active test profile (ignored; the
/// file is updated only with the consent of the user): `cargo test --test
/// multi_orbital write_golden_multi_orbital_flex_quench -- --ignored`.
#[test]
#[ignore]
fn write_golden_multi_orbital_flex_quench() {
    let path = golden_path("v4-multi-orbital-flex-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_00", "gless_00"],
        &golden_rows(),
    )
    .unwrap();
}
