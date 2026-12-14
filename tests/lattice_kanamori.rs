//
// Project : QuYuan (曲院)
// File    : tests/lattice_kanamori.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the Kanamori interaction in momentum space
//

//! The acceptance cases of the Kanamori lists of the lattice (V24 of the
//! v5 plan; `docs/theory/kpoint-kanamori.md`): the approximations `hf`,
//! `2b`, `gw`, `tpp` and `tph` of a lattice whose sites carry two orbitals
//! with `U`, `U'`, `J` and `J'`. K1 to K4 each approximation against its
//! Kanamori cluster one on the rings of one to three cells, K5 the lists
//! at `J = J' = 0` against the inter-orbital bond `v`, K6 the second Born
//! against the exact diagonalization of the atom, K7 (a unit test of
//! `kpoint_pairs.rs`) the rung of `tpp`, K8 a quench, K9 the threads and
//! K10 the binary, K11 and K12 the cells of three and four orbitals and
//! of two sites (V27), K13 to K15 the folded particle-hole ladder of a
//! run symmetric in the spins (V30).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::process::Command;

use std::env;
use std::fs;
use std::process::id;

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use feynman::ed::{KanamoriModel, SectorModel, ThermalState};
use feynman::greens::GreenSet;
use feynman::model::{Cluster, Coupling, Drive, Lattice, Term};
use feynman::observables::cell_spin;
use feynman::sigma::{
    KPointGW, KPointHartreeFock, KPointSecondBorn, KPointTPH, KPointTPP, KanamoriGW,
    KanamoriHartreeFock, KanamoriSecondBorn, KanamoriTPH, KanamoriTPP, SelfEnergy,
};

use util::{
    HSTEP, K, LatticeRun, Run, cluster_run, dense_difference, energy_series, fixed,
    fourier_to_cluster_basis, fourier_to_cluster_orbitals,
};

/// The instantaneous block `Sigma^HF(tstp, k, spin)` of a solved
/// approximation of the lattice.
type Blocks = Box<dyn Fn(i64, usize, usize) -> DenseMat>;

/// The number of real-time steps of the runs of the rings.
const NT: i64 = 5;

/// The number of Matsubara points of the runs of the rings.
const NTAU: i64 = 8;

/// The inverse temperature of the runs of the rings.
const BETA: f64 = 5.0;

/// The Kanamori couplings of a site: `U`, `U'`, `J` and `J'`, one value for
/// both orbitals.
#[derive(Clone)]
struct Kanamori {
    /// The on-site `U`.
    u: Coupling,

    /// The inter-orbital `U'`.
    up: Coupling,

    /// The spin flip `J`.
    j: Coupling,

    /// The pair hopping `J'`.
    jp: Coupling,
}

/// The approximations of the cases.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Approx {
    /// `hf`.
    HartreeFock,

    /// `2b`.
    Born,

    /// `gw`.
    Gw,

    /// `tpp`.
    Tpp,

    /// `tph`.
    Tph,
}

impl Approx {
    /// The name in the messages.
    fn name(self) -> &'static str {
        match self {
            Approx::HartreeFock => "hf",
            Approx::Born => "2b",
            Approx::Gw => "gw",
            Approx::Tpp => "tpp",
            Approx::Tph => "tph",
        }
    }

    /// Solves `lattice` on `run`: `G`, the two-time self-energy and the
    /// instantaneous block `Sigma^HF(tstp, k, spin)` of the approximation.
    fn lattice(self, run: &LatticeRun, lattice: &Lattice) -> (GreenSet, GreenSet, Blocks) {
        let (nt, dt) = (run.contour.nt, run.contour.tmax() / run.contour.nt as f64);
        match self {
            Approx::HartreeFock => {
                let mut a = KPointHartreeFock::new(lattice, nt);
                let (g, sigma) = run.solve(&mut a);
                let blocks: Blocks = Box::new(move |t, k, s| a.sigma_at(t, k, s).clone());
                (g, sigma, blocks)
            }
            Approx::Born => {
                let mut a = KPointSecondBorn::new(lattice, nt, dt);
                let (g, sigma) = run.solve(&mut a);
                let blocks: Blocks = Box::new(move |t, k, s| a.sigma_at(t, k, s).clone());
                (g, sigma, blocks)
            }
            Approx::Gw => {
                let mut a = KPointGW::new(lattice, nt, dt);
                let (g, sigma) = run.solve(&mut a);
                let blocks: Blocks = Box::new(move |t, k, s| a.sigma_at(t, k, s).clone());
                (g, sigma, blocks)
            }
            Approx::Tpp => {
                let mut a = KPointTPP::new(lattice, nt, dt);
                let (g, sigma) = run.solve(&mut a);
                let blocks: Blocks = Box::new(move |t, k, s| a.sigma_at(t, k, s).clone());
                (g, sigma, blocks)
            }
            Approx::Tph => {
                // the run of the driver is symmetric in the spins: the
                // pair basis is folded (V30 of the v5 plan)
                let mut a = KPointTPH::new_spin_symmetric(lattice, nt, dt);
                let (g, sigma) = run.solve(&mut a);
                let blocks: Blocks = Box::new(move |t, k, s| a.sigma_at(t, k, s).clone());
                (g, sigma, blocks)
            }
        }
    }

    /// Solves `lattice` on `run` and `cluster` on `crun`: `G` and the
    /// two-time self-energy of each.
    fn rings(
        self,
        run: &LatticeRun,
        crun: &Run,
        lattice: &Lattice,
        cluster: &Cluster,
    ) -> ((GreenSet, GreenSet), (GreenSet, GreenSet)) {
        let (g, sigma, _) = self.lattice(run, lattice);
        let (nt, dt) = (run.contour.nt, run.contour.tmax() / run.contour.nt as f64);
        let c = match self {
            Approx::HartreeFock => crun.solve(&mut KanamoriHartreeFock::new(cluster, nt, dt)),
            Approx::Born => crun.solve(&mut KanamoriSecondBorn::new(cluster, nt, dt)),
            Approx::Gw => crun.solve(&mut KanamoriGW::new(cluster, nt, dt)),
            Approx::Tpp => crun.solve(&mut KanamoriTPP::new(cluster, nt, dt)),
            Approx::Tph => crun.solve(&mut KanamoriTPH::new(cluster, nt, dt)),
        };
        ((g, sigma), c)
    }

    /// The differences `(|G_k - G_c|, |Sigma_k - Sigma_c|)` of the ring of
    /// `n` cells with two orbitals per cell: `orbital_differences` at
    /// `n_orb = 2`.
    fn ring_differences(self, n: usize, kanamori: Kanamori) -> (f64, f64) {
        self.orbital_differences(n, 2, kanamori)
    }

    /// The differences `(|G_k - G_c|, |Sigma_k - Sigma_c|)` of the ring of
    /// `n` cells with `n_orb` orbitals per cell and the couplings `kanamori`
    /// at `mu = 1`, order 2, a short grid, component by component after the
    /// Fourier transform of the `n_orb x n_orb` blocks to the layout of the
    /// cluster.
    fn orbital_differences(self, n: usize, n_orb: usize, kanamori: Kanamori) -> (f64, f64) {
        let (lattice, cluster) = kanamori_ring(n, n_orb, kanamori, 1.0, 0.0);
        let run = LatticeRun::with_grid(&lattice, 2, 0.5, NT, NTAU, BETA, HSTEP);
        let crun = cluster_run(&run, &cluster, 0.5);
        let ((gk, sk), (gc, sc)) = self.rings(&run, &crun, &lattice, &cluster);
        (
            dense_difference(&fourier_to_cluster_orbitals(&run, &gk), single(&gc)),
            dense_difference(&fourier_to_cluster_orbitals(&run, &sk), single(&sc)),
        )
    }
}

/// The quench `x: x0 -> x1` at `t = 0`.
fn quench(x0: f64, x1: f64) -> Coupling {
    Coupling::driven(x0, x1, Drive::step(0.0))
}

/// The dense block of a cluster run.
fn single(g: &GreenSet) -> &ContourGreen {
    g.get(K, 0)
}

/// The ring of `n` cells with `n_orb` orbitals per cell in momentum space
/// and its real-space cluster (two orbitals: the geometry of case M2 of
/// `tests/multi_orbital.rs`): between neighbouring cells the hopping
/// `- 1 + 0.2 m` of the orbital `m`, inside a cell the hopping
/// `- 0.3 - 0.1 (m' - m - 1)` between the orbitals `m` and `m' > m`, the
/// on-site energy `0.1 m`, the Kanamori couplings `kanamori` of every
/// site-orbital and `mu`; the bond `bond` between the orbitals `0` and `1`
/// of a cell (`0`: none). The cluster site-orbital is
/// `cell * n_orb + orbital`; a ring of two cells carries the double
/// hopping between its two cells; the atom `n = 1` has no inter-cell
/// hopping.
fn kanamori_ring(
    n: usize,
    n_orb: usize,
    kanamori: Kanamori,
    mu: f64,
    bond: f64,
) -> (Lattice, Cluster) {
    let c = Coupling::constant;
    let Kanamori { u, up, j, jp } = &kanamori;
    let (between, inside) = (
        |m: usize| -1.0 + 0.2 * m as f64,
        |m: usize, p: usize| -0.3 - 0.1 * (p - m - 1) as f64,
    );
    let mut hopping: Vec<Term> = (0..n_orb)
        .filter(|_| n > 1)
        .map(|m| Term {
            a: m,
            b: m,
            r: vec![1],
            c: c(between(m)),
        })
        .collect();
    for m in 0..n_orb {
        for p in m + 1..n_orb {
            hopping.push(Term {
                a: m,
                b: p,
                r: vec![0],
                c: c(inside(m, p)),
            });
        }
    }
    // the bond between the orbitals 0 and 1 of a cell, of cell vector zero
    let bond = if bond == 0.0 {
        vec![]
    } else {
        vec![Term {
            a: 0,
            b: 1,
            r: vec![0],
            c: c(bond),
        }]
    };
    let repeat = |x: &Coupling| (0..n * n_orb).map(|_| x.clone()).collect::<Vec<_>>();
    let lattice = Lattice::new(
        vec![n],
        vec![vec![1.0]],
        vec![vec![0.0]],
        n_orb,
        (0..n_orb).map(|m| c(0.1 * m as f64)).collect(),
        hopping,
        vec![u.clone(); n_orb],
        bond,
        c(mu),
    )
    .unwrap()
    .with_kanamori(vec![j.clone(); n_orb], vec![up.clone(); n_orb])
    .unwrap()
    .with_pair_hopping(vec![jp.clone(); n_orb], vec![])
    .unwrap();
    // a ring of two cells carries the double hopping between its two
    // cells; the atom `n = 1` has no inter-cell hopping
    let (factor, bonds): (f64, Vec<usize>) = if n == 1 {
        (1.0, vec![])
    } else if n == 2 {
        (2.0, vec![0])
    } else {
        (1.0, (0..n).collect())
    };
    let at = |cell: usize, m: usize| cell * n_orb + m;
    let mut hopping = Vec::new();
    for cell in bonds {
        for m in 0..n_orb {
            hopping.push((at(cell, m), at((cell + 1) % n, m), c(factor * between(m))));
        }
    }
    for cell in 0..n {
        for m in 0..n_orb {
            for p in m + 1..n_orb {
                hopping.push((at(cell, m), at(cell, p), c(inside(m, p))));
            }
        }
    }
    let cluster = Cluster::new(
        n,
        n_orb,
        (0..n)
            .flat_map(|_| (0..n_orb).map(|m| c(0.1 * m as f64)).collect::<Vec<_>>())
            .collect(),
        hopping,
        repeat(u),
        vec![],
        c(mu),
    )
    .unwrap()
    .with_kanamori(repeat(j), repeat(up))
    .unwrap()
    .with_pair_hopping(repeat(jp), vec![])
    .unwrap();
    (lattice, cluster)
}

/// Case K1: the Hartree-Fock approximation of the lattice with the
/// Kanamori lists is the Hartree-Fock approximation of the cluster
/// (`docs/theory/kpoint-kanamori.md`, section 9, item 1: the first
/// acceptance): on the rings of `N = 1, 2, 3` cells with two orbitals, the
/// quench `J: 0.3 -> 0.5` and `J': 0.3 -> 0.1` at `t = 0`, `U = 2`,
/// `U' = 1.2`, `mu = 1`, order 2, a short grid, `G` and `Sigma` against the
/// cluster ones, component by component after the Fourier transform of the
/// `2 x 2` blocks.
#[test]
fn k1_hartree_fock_matches_the_cluster() {
    let c = Coupling::constant;
    let kanamori = Kanamori {
        u: c(2.0),
        up: c(1.2),
        j: quench(0.3, 0.5),
        jp: quench(0.3, 0.1),
    };
    for n in [1, 2, 3] {
        let (dg, ds) = Approx::HartreeFock.ring_differences(n, kanamori.clone());
        eprintln!("K1: N = {n}: G {dg:.3e}, Sigma {ds:.3e}");
        assert!(
            dg <= 1e-10 && ds <= 1e-10,
            "N = {n}: G {dg:.3e}, Sigma {ds:.3e}"
        );
    }
}

/// Case K2: `gw` with the Kanamori lists is `KanamoriGW` of the cluster
/// (`docs/theory/kpoint-kanamori.md`, section 5 and section 9, item 2): the
/// rings of K1, `G` and `Sigma` against the cluster ones, component by
/// component after the Fourier transform of the `2 x 2` blocks.
#[test]
fn k2_gw_matches_the_cluster() {
    let c = Coupling::constant;
    let kanamori = Kanamori {
        u: c(2.0),
        up: c(1.2),
        j: quench(0.3, 0.5),
        jp: quench(0.3, 0.1),
    };
    for n in [1, 2, 3] {
        let (dg, ds) = Approx::Gw.ring_differences(n, kanamori.clone());
        eprintln!("K2: N = {n}: G {dg:.3e}, Sigma {ds:.3e}");
        assert!(
            dg <= 1e-10 && ds <= 1e-10,
            "N = {n}: G {dg:.3e}, Sigma {ds:.3e}"
        );
    }
}

/// Case K3: `tpp` and `tph` with the Kanamori lists are `KanamoriTPP` and
/// `KanamoriTPH` of the cluster (`docs/theory/kpoint-kanamori.md`,
/// sections 6 and 11 and section 9, item 2): the rings of K1 with `U = 1`,
/// `U' = 0.6`, `J = 0.3` and the quench `J': 0.3 -> 0.1`, `J'` apart from
/// `J` after it, `G` and `Sigma` against the cluster ones, component by
/// component after the Fourier transform of the `2 x 2` blocks. The rung
/// of `tpp` carries the spin flip and the pair hopping, that of `tph` the
/// density part alone.
#[test]
fn k3_ladders_match_the_cluster() {
    let c = Coupling::constant;
    let kanamori = Kanamori {
        u: c(1.0),
        up: c(0.6),
        j: c(0.3),
        jp: quench(0.3, 0.1),
    };
    for approx in [Approx::Tpp, Approx::Tph] {
        for n in [1, 2, 3] {
            let (dg, ds) = approx.ring_differences(n, kanamori.clone());
            eprintln!("K3: {}, N = {n}: G {dg:.3e}, Sigma {ds:.3e}", approx.name());
            assert!(
                dg <= 1e-10 && ds <= 1e-10,
                "{}, N = {n}: G {dg:.3e}, Sigma {ds:.3e}",
                approx.name()
            );
        }
    }
}

/// Case K4: `2b` with the Kanamori lists is `KanamoriSecondBorn` of the
/// cluster (`docs/theory/kpoint-kanamori.md`, section 4 and section 9,
/// item 2): the rings of K1, every term with its own time dependence
/// (`U` and `U'` constant, the quenches of `J` and `J'` apart), the four
/// groups of the tuple contraction together: the density direct term and
/// its exchange, `J^2`, `J'^2` and the mixed pairs.
#[test]
fn k4_second_born_matches_the_cluster() {
    let c = Coupling::constant;
    let kanamori = Kanamori {
        u: c(2.0),
        up: c(1.2),
        j: quench(0.3, 0.5),
        jp: quench(0.3, 0.1),
    };
    for n in [1, 2, 3] {
        let (dg, ds) = Approx::Born.ring_differences(n, kanamori.clone());
        eprintln!("K4: N = {n}: G {dg:.3e}, Sigma {ds:.3e}");
        assert!(
            dg <= 1e-10 && ds <= 1e-10,
            "N = {n}: G {dg:.3e}, Sigma {ds:.3e}"
        );
    }
}

/// The frozen threshold of case K5: the largest measured difference of `G`
/// and of `Sigma` is `4.0e-16` in both profiles (three times it
/// `1.2e-15`); the threshold leaves room for the rounding of another
/// machine.
const K5: f64 = 1e-13;

/// Case K5: at `J = J' = 0` the lists are the inter-orbital bond: the
/// vertex of the cell is `U` on every orbital and `U'` between two
/// orbitals, the image of the bond `v = U' / 2` of cell vector zero
/// (counted twice; `docs/theory/kpoint-kanamori.md`, section 2). Every
/// approximation solves the two lattices alike, `G` and `Sigma` component
/// by component, the Hartree-Fock blocks of the two codes included (the
/// Fock term on a complex density matrix). `U = 1`, `U' = 0.6`, where the
/// ladders converge.
#[test]
fn k5_zero_spin_flip_is_the_v_route() {
    let c = Coupling::constant;
    let lists = Kanamori {
        u: c(1.0),
        up: c(0.6),
        j: c(0.0),
        jp: c(0.0),
    };
    let plain = Kanamori {
        u: c(1.0),
        up: c(0.0),
        j: c(0.0),
        jp: c(0.0),
    };
    let mut worst = (0.0f64, 0.0f64);
    for approx in [
        Approx::HartreeFock,
        Approx::Born,
        Approx::Gw,
        Approx::Tpp,
        Approx::Tph,
    ] {
        for n in [2, 3] {
            let (with_lists, _) = kanamori_ring(n, 2, lists.clone(), 1.0, 0.0);
            let (with_bond, _) = kanamori_ring(n, 2, plain.clone(), 1.0, 0.3);
            assert!(with_lists.has_kanamori() && !with_lists.has_v());
            assert!(with_bond.has_v() && !with_bond.has_kanamori());
            let run = LatticeRun::with_grid(&with_lists, 2, 0.5, NT, NTAU, BETA, HSTEP);
            let bond_run = LatticeRun::with_grid(&with_bond, 2, 0.5, NT, NTAU, BETA, HSTEP);
            let (gl, sl, _) = approx.lattice(&run, &with_lists);
            let (gb, sb, _) = approx.lattice(&bond_run, &with_bond);
            let (dg, ds) = (
                dense_difference(
                    &fourier_to_cluster_orbitals(&run, &gl),
                    &fourier_to_cluster_orbitals(&bond_run, &gb),
                ),
                dense_difference(
                    &fourier_to_cluster_orbitals(&run, &sl),
                    &fourier_to_cluster_orbitals(&bond_run, &sb),
                ),
            );
            eprintln!("K5: {}, N = {n}: G {dg:.3e}, Sigma {ds:.3e}", approx.name());
            worst = (worst.0.max(dg), worst.1.max(ds));
        }
    }
    let (g, s) = worst;
    assert!(g <= K5 && s <= K5, "G {g:.3e}, Sigma {s:.3e}");
}

/// The exact `N` and interaction energy of the atom of the rings (the
/// on-site energies `0` and `0.1`, the hopping `-0.3` between the two
/// orbitals) with the couplings `kanamori` at `mu = 1` and `beta = 5`: the
/// exact diagonalization.
fn exact_atom(kanamori: &Kanamori) -> (f64, f64) {
    let model = KanamoriModel::new(
        1,
        2,
        vec![0.0, 0.1],
        vec![(0, 1, -0.3)],
        vec![kanamori.u.v0; 2],
        vec![kanamori.up.v0; 2],
        vec![kanamori.j.v0; 2],
        1.0,
    )
    .with_pair_hopping(vec![kanamori.jp.v0; 2], Vec::new());
    let state = ThermalState::new(&model, BETA);
    let e_int: f64 = (0..=model.n_spin_orbitals())
        .map(|p| {
            let sector = &model.sectors()[p];
            state.expectation(p, &model.interaction_matrix(sector))
        })
        .sum();
    let n = model.n_spin_orbitals();
    let rho = state.density_matrix(&model);
    ((0..n).map(|a| rho[a * n + a]).sum(), e_int)
}

/// The second-order coefficients of the second Born on the atom ring and
/// of the exact state at the coupling scale `x`: `(dN / x^2, dE_int / x^2)`
/// of each beyond the Hartree-Fock of the lists (the grid of `short_run`
/// of `tests/kanamori.rs`: order 2, `nt = 3`, `ntau = 24`, `beta = 5`).
fn second_order(scale: &Kanamori, x: f64) -> ((f64, f64), (f64, f64)) {
    let c = Coupling::constant;
    let scaled = Kanamori {
        u: c(scale.u.v0 * x),
        up: c(scale.up.v0 * x),
        j: c(scale.j.v0 * x),
        jp: c(scale.jp.v0 * x),
    };
    let (lattice, _) = kanamori_ring(1, 2, scaled.clone(), 1.0, 0.0);
    let run = LatticeRun::with_grid(&lattice, 2, 0.5, 3, 24, BETA, HSTEP);
    let (g_hf, sigma_hf, blocks_hf) = Approx::HartreeFock.lattice(&run, &lattice);
    let s_hf = energy_series(&run, &g_hf, &sigma_hf, &blocks_hf);
    let (g, sigma, blocks) = Approx::Born.lattice(&run, &lattice);
    let s = energy_series(&run, &g, &sigma, &blocks);
    let (n_ed, e_ed) = exact_atom(&scaled);
    (
        (
            (s.n[0] - s_hf.n[0]) / (x * x),
            (s.epot[0] - s_hf.epot[0]) / (x * x),
        ),
        (
            (n_ed - s_hf.n[0]) / (x * x),
            (e_ed - s_hf.epot[0]) / (x * x),
        ),
    )
}

/// Case K6: the second-order coefficients of the second Born of the lattice
/// against the exact diagonalization of the atom, under `J' = J`, `J' = 0`
/// and `J = 0` (three regimes of the vertex): the corrections of `N` and of
/// the interaction energy beyond Hartree-Fock, divided by the squared
/// coupling scale, agree with the exact ones at `x = 0.025` (both are
/// correct to second order, the difference is of higher order; the
/// thresholds are those of case K3 of `tests/kanamori.rs`).
#[test]
fn k6_second_order_against_the_exact_diagonalization() {
    let c = Coupling::constant;
    let sets = [
        (
            "J' = J",
            Kanamori {
                u: c(1.0),
                up: c(1.2),
                j: c(0.3),
                jp: c(0.3),
            },
        ),
        (
            "J' = 0",
            Kanamori {
                u: c(1.0),
                up: c(1.2),
                j: c(0.3),
                jp: c(0.0),
            },
        ),
        (
            "J = 0",
            Kanamori {
                u: c(1.0),
                up: c(1.2),
                j: c(0.0),
                jp: c(0.3),
            },
        ),
    ];
    for (name, scale) in sets {
        for x in [0.05, 0.025] {
            let ((dn_2b, de_2b), (dn_ed, de_ed)) = second_order(&scale, x);
            eprintln!(
                "K6: {name} at x = {x}: dN/x^2: 2B {dn_2b:+.5} ED {dn_ed:+.5} | dE_int/x^2: 2B {de_2b:+.5} ED {de_ed:+.5}"
            );
            if x == 0.025 {
                assert!(
                    (dn_2b - dn_ed).abs() <= 0.1 * dn_ed.abs() + 1e-3
                        && (de_2b - de_ed).abs() <= 0.1 * de_ed.abs() + 1e-3,
                    "{name}: dN/x^2 differs by {:.5} (ED {dn_ed:+.5}), dE_int/x^2 by {:.5} (ED {de_ed:+.5})",
                    (dn_2b - dn_ed).abs(),
                    (de_2b - de_ed).abs()
                );
            }
        }
    }
}

/// The frozen thresholds of case K8: the largest measured drift of `N`
/// (`2.5e-5`), of the total energy per particle (`3.7e-5`) and of `S^z`
/// (`1.5e-15`) in both profiles, times three; the last with room for the
/// rounding of another machine.
const K8: (f64, f64, f64) = (7.5e-5, 1.12e-4, 1e-13);

/// Case K8: the quench `U: 1 -> 1.4`, `U': 0.6 -> 0.8`, `J: 0.3 -> 0.5`
/// and `J': 0.3 -> 0.1` at `t = 0` on the ring of two cells: the particle
/// number per cell and the spin `S^z` per cell are conserved (`N` up and
/// `N` down apart, `docs/theory/kpoint-kanamori.md`, section 7) and the
/// total energy per particle stays at its value of the first step, under
/// `2b`, `gw`, `tpp` and `tph`; the solver at the order 4 on twenty steps.
#[test]
fn k8_a_quench_conserves_n_sz_and_the_energy() {
    let kanamori = Kanamori {
        u: quench(1.0, 1.4),
        up: quench(0.6, 0.8),
        j: quench(0.3, 0.5),
        jp: quench(0.3, 0.1),
    };
    let (lattice, _) = kanamori_ring(2, 2, kanamori, 1.0, 0.0);
    let (nt, ntau) = (20, 48);
    let mut worst = (0.0f64, 0.0f64, 0.0f64);
    for approx in [Approx::Born, Approx::Gw, Approx::Tpp, Approx::Tph] {
        let run = LatticeRun::with_grid(&lattice, 4, 0.5, nt, ntau, BETA, HSTEP);
        let (g, sigma, blocks) = approx.lattice(&run, &lattice);
        let s = energy_series(&run, &g, &sigma, &blocks);
        let sz0 = cell_spin(0, &lattice, &g);
        let n_drift =
            s.n.iter()
                .map(|n| (n - s.n[0]).abs() / s.n[0])
                .fold(0.0, f64::max);
        let e_drift = s
            .etot
            .iter()
            .map(|e| (e - s.etot[0]).abs() / s.n[0])
            .fold(0.0, f64::max);
        let sz_drift = (0..=nt)
            .map(|t| (cell_spin(t, &lattice, &g) - sz0).abs())
            .fold(0.0, f64::max);
        eprintln!(
            "K8: {}: N {n_drift:.3e}, E {e_drift:.3e}, S^z {sz_drift:.3e}",
            approx.name()
        );
        worst = (
            worst.0.max(n_drift),
            worst.1.max(e_drift),
            worst.2.max(sz_drift),
        );
    }
    assert!(
        worst.0 <= K8.0 && worst.1 <= K8.1 && worst.2 <= K8.2,
        "N {}, E {}, S^z {}",
        worst.0,
        worst.1,
        worst.2
    );
}

/// Case K9: one thread and four threads agree in `G` and `Sigma` to
/// `1e-12` on the ring of three cells (the threshold of
/// `tests/threading.rs`), under `2b`, `gw`, `tpp` and `tph` with a quench
/// of `J`.
#[test]
fn k9_threads_agree() {
    let c = Coupling::constant;
    let kanamori = Kanamori {
        u: c(1.0),
        up: c(0.6),
        j: quench(0.3, 0.5),
        jp: c(0.3),
    };
    let (lattice, _) = kanamori_ring(3, 2, kanamori, 1.0, 0.0);
    for approx in [Approx::Born, Approx::Gw, Approx::Tpp, Approx::Tph] {
        let mut one = LatticeRun::with_grid(&lattice, 2, 0.5, NT, NTAU, BETA, HSTEP);
        let mut four = LatticeRun::with_grid(&lattice, 2, 0.5, NT, NTAU, BETA, HSTEP);
        (one.solver.threads, four.solver.threads) = (1, 4);
        let (g1, s1, _) = approx.lattice(&one, &lattice);
        let (g4, s4, _) = approx.lattice(&four, &lattice);
        let (dg, ds) = (
            dense_difference(
                &fourier_to_cluster_orbitals(&one, &g1),
                &fourier_to_cluster_orbitals(&four, &g4),
            ),
            dense_difference(
                &fourier_to_cluster_orbitals(&one, &s1),
                &fourier_to_cluster_orbitals(&four, &s4),
            ),
        );
        eprintln!("K9: {}: G {dg:.3e}, Sigma {ds:.3e}", approx.name());
        assert!(
            dg <= 1e-12 && ds <= 1e-12,
            "{}: G {dg:.3e}, Sigma {ds:.3e}",
            approx.name()
        );
    }
}

/// Case K10: the binary with the Kanamori lists of `[lattice]`: the five
/// approximations run with a drive of `J` and write `summary.txt`,
/// `density.txt`, `energy.txt` and `current.txt`, the summary naming the
/// approximation and the drift of `S^z`; `toa` and the total double
/// occupancy are refused at the configuration layer (the exit code 1).
#[test]
fn k10_the_binary_takes_the_lists() {
    let lists = "[lattice]\nnk = [2, 2]\norbitals = 2\nu = [1.0, 1.0]\nup = [0.6, 0.6]\nj = [0.3, 0.3]\nmu = 1.0\n";
    let drive = "[[lattice.drive]]\ntarget = \"j.0\"\nv1 = 0.5\nt0 = 0.5\n";
    let solver = "[solver]\nnt = 20\nntau = 48\ntmax = 1.0\nbeta = 5.0\norder = 4\n";
    let root = env::temp_dir().join(format!("feynman-lattice-kanamori-{}", id()));
    let _ = fs::create_dir_all(&root);
    let binary = || Command::new(env!("CARGO_BIN_EXE_feynman"));
    for name in ["hf", "2b", "gw", "tpp", "tph"] {
        let path = root.join(format!("{name}.toml"));
        let dir = root.join(name);
        fs::write(
            &path,
            format!("{lists}approximation = \"{name}\"\n{drive}{solver}"),
        )
        .unwrap();
        let out = binary()
            .arg("lattice")
            .arg(&path)
            .arg("--output-dir")
            .arg(&dir)
            .arg("--threads")
            .arg("2")
            .output()
            .unwrap();
        let text = format!(
            "{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(out.status.success(), "{name}: {text}");
        for file in ["summary.txt", "density.txt", "energy.txt", "current.txt"] {
            assert!(dir.join(file).is_file(), "{name}: {file} is missing");
        }
        let stdout = String::from_utf8_lossy(&out.stdout).to_string();
        let summary = fs::read_to_string(dir.join("summary.txt")).unwrap();
        assert!(
            summary.contains(&format!("approximation = {name}\n"))
                && stdout.contains("run.drift_sz = "),
            "{summary}{stdout}"
        );
        // `S^z` per cell is conserved under the drive of `J`: the drift of
        // the report is at the level of the solver tolerance
        let drift: f64 = stdout
            .split("run.drift_sz = ")
            .nth(1)
            .and_then(|rest| rest.split_whitespace().next())
            .unwrap()
            .parse()
            .unwrap();
        eprintln!("K10: {name}: run.drift_sz = {drift:.3e}");
        assert!(drift.abs() <= 1e-8, "{name}: run.drift_sz = {drift}");
    }
    for (name, body, fragment) in [
        (
            "toa",
            format!("{lists}approximation = \"toa\"\n{drive}{solver}"),
            "takes the on-site U alone: the lattice has Kanamori lists",
        ),
        (
            "double_occupancy_total",
            format!("{lists}[observables]\nlist = [\"double_occupancy_total\"]\n{drive}{solver}"),
            "not available with the Kanamori lists of the lattice",
        ),
    ] {
        let path = root.join(format!("refused-{name}.toml"));
        fs::write(&path, body).unwrap();
        let out = binary()
            .arg("lattice")
            .arg(&path)
            .arg("--output-dir")
            .arg(root.join(format!("refused-{name}")))
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{name}: {err}");
        assert!(
            err.starts_with("error: ") && err.contains(fragment),
            "{name}: {err}"
        );
    }
    let _ = fs::remove_dir_all(&root);
}

/// Case K11 (the scope of the owner of 2026-12-11: the cells of three and
/// four orbitals are accepted under `2b` and `gw`, and `tpp` with `tph`
/// on the single cell alone): the rings of three and four orbitals per
/// cell on one to three cells under `hf`, `2b` and `gw`, and on the atom
/// alone under `tpp` and `tph`, each against its Kanamori cluster
/// approximation as in K1 to K4, `J` and `J'` quenched apart. Three cells
/// of four orbitals are the largest cluster the model takes (`24`
/// spin-orbitals).
#[test]
fn k11_cells_of_three_and_four_orbitals_match_the_cluster() {
    let c = Coupling::constant;
    let kanamori = Kanamori {
        u: quench(1.0, 1.2),
        up: c(0.6),
        j: quench(0.3, 0.4),
        jp: quench(0.3, 0.2),
    };
    let mut worst = (0.0f64, 0.0f64);
    for n_orb in [3, 4] {
        let mut cases = Vec::new();
        for approx in [Approx::HartreeFock, Approx::Born, Approx::Gw] {
            for n in [1, 2, 3] {
                cases.push((approx, n));
            }
        }
        for approx in [Approx::Tpp, Approx::Tph] {
            cases.push((approx, 1));
        }
        for (approx, n) in cases {
            let (g, s) = approx.orbital_differences(n, n_orb, kanamori.clone());
            eprintln!(
                "K11: {n_orb} orbitals, {}, N = {n}: G {g:.3e}, Sigma {s:.3e}",
                approx.name()
            );
            worst = (worst.0.max(g), worst.1.max(s));
        }
    }
    assert!(
        worst.0 <= 1e-10 && worst.1 <= 1e-10,
        "G {}, Sigma {}",
        worst.0,
        worst.1
    );
}

/// The lattice of `n` cells with two sites at the basis positions `0` and
/// `1 / 2` and two orbitals per site, with its real-space cluster (the
/// geometry of `two_site_cell` with two orbitals per site): the on-site
/// energy `0.1 (2 alpha + o)` of the site `alpha` and the orbital `o`;
/// inside a cell the hopping `- 0.4 - 0.1 o` between the orbital `o` of
/// the site 0 and the orbital `o` of the site 1, and `- 0.2` between the
/// orbital 0 of the site 0 and the orbital 1 of the site 1; between a
/// cell and the next one the hopping `- 0.3 - 0.1 o` between the orbital
/// `o` of the site 1 and the orbital `o` of the site 0 of the next cell;
/// the Kanamori couplings `kanamori` of every site-orbital and `mu`. The
/// cluster site is `cell * 2 + site`; the cell `n = 1` alone has no
/// inter-cell hopping.
fn kanamori_two_site(n: usize, kanamori: Kanamori, mu: f64) -> (Lattice, Cluster) {
    let c = Coupling::constant;
    let Kanamori { u, up, j, jp } = &kanamori;
    let (inside, cross, between) = (
        |o: usize| -0.4 - 0.1 * o as f64,
        -0.2,
        |o: usize| -0.3 - 0.1 * o as f64,
    );
    // the site-orbital of the site `alpha` and the orbital `o` of a cell
    let so = |alpha: usize, o: usize| alpha * 2 + o;
    // the site-orbital of the site `alpha` of the cell `cell` of the cluster
    let at = |cell: usize, alpha: usize, o: usize| (cell * 2 + alpha) * 2 + o;
    let eps = |alpha: usize, o: usize| c(0.1 * (2 * alpha + o) as f64);
    let mut hopping: Vec<Term> = Vec::new();
    let mut cluster_hopping = Vec::new();
    for o in 0..2 {
        hopping.push(Term {
            a: so(0, o),
            b: so(1, o),
            r: vec![0],
            c: c(inside(o)),
        });
        if n > 1 {
            hopping.push(Term {
                a: so(1, o),
                b: so(0, o),
                r: vec![1],
                c: c(between(o)),
            });
        }
    }
    hopping.push(Term {
        a: so(0, 0),
        b: so(1, 1),
        r: vec![0],
        c: c(cross),
    });
    for cell in 0..n {
        for o in 0..2 {
            cluster_hopping.push((at(cell, 0, o), at(cell, 1, o), c(inside(o))));
            if n > 1 {
                cluster_hopping.push((at(cell, 1, o), at((cell + 1) % n, 0, o), c(between(o))));
            }
        }
        cluster_hopping.push((at(cell, 0, 0), at(cell, 1, 1), c(cross)));
    }
    let lattice = Lattice::new(
        vec![n],
        vec![vec![1.0]],
        vec![vec![0.0], vec![0.5]],
        2,
        (0..4).map(|i| eps(i / 2, i % 2)).collect(),
        hopping,
        vec![u.clone(); 4],
        vec![],
        c(mu),
    )
    .unwrap()
    .with_kanamori(vec![j.clone(); 4], vec![up.clone(); 4])
    .unwrap()
    .with_pair_hopping(vec![jp.clone(); 4], vec![])
    .unwrap();
    let cluster = Cluster::new(
        2 * n,
        2,
        (0..2 * n)
            .flat_map(|site| (0..2).map(move |o| eps(site % 2, o)).collect::<Vec<_>>())
            .collect(),
        cluster_hopping,
        vec![u.clone(); 4 * n],
        vec![],
        c(mu),
    )
    .unwrap()
    .with_kanamori(vec![j.clone(); 4 * n], vec![up.clone(); 4 * n])
    .unwrap()
    .with_pair_hopping(vec![jp.clone(); 4 * n], vec![])
    .unwrap();
    (lattice, cluster)
}

/// Case K12 (the decision of the owner of 2026-12-14, V27 of the v5 plan:
/// a cell of several sites with distinct basis positions was validated by
/// no case): the lattice of `kanamori_two_site`, the Kanamori lists on
/// both sites, on one to three cells; `hf`, `2b` and `gw` with the
/// couplings of K11, `tpp` with `tph` with those of K3, each against its
/// Kanamori cluster one as in K1 to K4, after the Fourier transform with
/// the phases of the basis (`fourier_to_cluster_basis`). Three cells are
/// six sites, the limit of the model (`24` spin-orbitals). The measured
/// maxima (2026-12-14): `G 4.8e-15` (`hf`, three cells) and `Sigma
/// 3.0e-15` (`gw`, three cells); the threshold `1e-13` leaves room for the
/// rounding of another machine (three times the maxima is `1.4e-14`).
#[test]
fn k12_two_sites_per_cell_match_the_cluster() {
    let c = Coupling::constant;
    let cases = [
        (
            Kanamori {
                u: quench(1.0, 1.2),
                up: c(0.6),
                j: quench(0.3, 0.4),
                jp: quench(0.3, 0.2),
            },
            &[Approx::HartreeFock, Approx::Born, Approx::Gw][..],
        ),
        (
            Kanamori {
                u: c(1.0),
                up: c(0.6),
                j: c(0.3),
                jp: quench(0.3, 0.1),
            },
            &[Approx::Tpp, Approx::Tph][..],
        ),
    ];
    let mut worst = (0.0f64, 0.0f64);
    for (kanamori, approxs) in cases {
        for approx in approxs {
            for n in [1, 2, 3] {
                let (lattice, cluster) = kanamori_two_site(n, kanamori.clone(), 1.0);
                let run = LatticeRun::with_grid(&lattice, 2, 0.5, NT, NTAU, BETA, HSTEP);
                let crun = cluster_run(&run, &cluster, 0.5);
                let ((gk, sk), (gc, sc)) = approx.rings(&run, &crun, &lattice, &cluster);
                let (dg, ds) = (
                    dense_difference(&fourier_to_cluster_basis(&run, &gk), single(&gc)),
                    dense_difference(&fourier_to_cluster_basis(&run, &sk), single(&sc)),
                );
                eprintln!(
                    "K12: {}, N = {n}: G {dg:.3e}, Sigma {ds:.3e}",
                    approx.name()
                );
                worst = (worst.0.max(dg), worst.1.max(ds));
            }
        }
    }
    assert!(
        worst.0 <= 1e-13 && worst.1 <= 1e-13,
        "G {}, Sigma {}",
        worst.0,
        worst.1
    );
}

/// The ring of `n` cells with one orbital, the nearest-neighbour hopping
/// `t`, the on-site `u` and the nearest-neighbour bond `v`.
fn bonded_ring(n: usize, t: f64, u: f64, v: f64) -> Lattice {
    let c = Coupling::constant;
    Lattice::new(
        vec![n],
        vec![vec![1.0]],
        vec![vec![0.0]],
        1,
        vec![c(0.0)],
        vec![Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: c(t),
        }],
        vec![c(u)],
        vec![Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: c(v),
        }],
        c(0.0),
    )
    .unwrap()
}

/// The Kanamori couplings of the cases K13 to K15: `J` and `J'` apart,
/// `J` quenched.
fn folded_kanamori() -> Kanamori {
    let c = Coupling::constant;
    Kanamori {
        u: c(1.0),
        up: c(0.6),
        j: quench(0.3, 0.5),
        jp: c(0.2),
    }
}

/// The bound of K13: the folded ladder against the general one, `G` and
/// `Sigma`. The measured maxima (2026-12-14): `G 6.7e-16` (two cells with
/// the lists) and `Sigma 5.6e-16`; one and four threads give `0`. The
/// threshold `1e-13` leaves room for the rounding of another machine
/// (three times the maxima is `2.0e-15`).
const K13: (f64, f64) = (1e-13, 1e-13);

/// Case K13 (V30 of the v5 plan; `docs/theory/kpoint-kanamori.md`,
/// section 13): the particle-hole ladder of a run symmetric in the two
/// spins folds the two orientations of a pair. On the rings with the
/// Kanamori lists the folded ladder solves six types against twelve, on
/// the ring with the nearest-neighbour bond five against ten; its `G` and
/// `Sigma` equal those of the general ladder to the rounding level, and
/// one thread and four threads agree on the folded path.
#[test]
fn k13_the_folded_ladder_is_the_ladder() {
    let kanamori = folded_kanamori();
    let mut cases: Vec<(Lattice, &str, usize, usize)> = Vec::new();
    for n in [1, 2] {
        let (lattice, _) = kanamori_ring(n, 2, kanamori.clone(), 1.0, 0.0);
        cases.push((lattice, "lists", 6, 12));
    }
    cases.push((bonded_ring(3, -1.0, 2.0, 0.5), "bond", 5, 10));
    // the maxima: the folded ladder against the general one, then the
    // threads on the folded path; `G` and `Sigma`
    let mut worst = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for (lattice, name, m_folded, m_full) in &cases {
        let run = LatticeRun::with_grid(lattice, 2, 0.5, NT, NTAU, BETA, HSTEP);
        let (nt, dt) = (run.contour.nt, run.contour.tmax() / run.contour.nt as f64);
        let mut folded = KPointTPH::new_spin_symmetric(lattice, nt, dt);
        let mut full = KPointTPH::new(lattice, nt, dt);
        assert_eq!(
            (folded.block_size(), full.block_size()),
            (Some(*m_folded), Some(*m_full)),
            "{name}"
        );
        let (gf, sf) = run.solve(&mut folded);
        let (gu, su) = run.solve(&mut full);
        let (dg, ds) = (
            dense_difference(
                &fourier_to_cluster_orbitals(&run, &gf),
                &fourier_to_cluster_orbitals(&run, &gu),
            ),
            dense_difference(
                &fourier_to_cluster_orbitals(&run, &sf),
                &fourier_to_cluster_orbitals(&run, &su),
            ),
        );
        let (mut one, mut four) = (
            LatticeRun::with_grid(lattice, 2, 0.5, NT, NTAU, BETA, HSTEP),
            LatticeRun::with_grid(lattice, 2, 0.5, NT, NTAU, BETA, HSTEP),
        );
        (one.solver.threads, four.solver.threads) = (1, 4);
        let (g1, s1) = one.solve(&mut KPointTPH::new_spin_symmetric(lattice, nt, dt));
        let (g4, s4) = four.solve(&mut KPointTPH::new_spin_symmetric(lattice, nt, dt));
        let (tg, ts) = (
            dense_difference(
                &fourier_to_cluster_orbitals(&one, &g1),
                &fourier_to_cluster_orbitals(&four, &g4),
            ),
            dense_difference(
                &fourier_to_cluster_orbitals(&one, &s1),
                &fourier_to_cluster_orbitals(&four, &s4),
            ),
        );
        eprintln!("K13: {name}: G {dg:.3e}, Sigma {ds:.3e}; threads: G {tg:.3e}, Sigma {ts:.3e}");
        worst = (
            worst.0.max(dg),
            worst.1.max(ds),
            worst.2.max(tg),
            worst.3.max(ts),
        );
    }
    assert!(
        worst.0 <= K13.0 && worst.1 <= K13.1 && worst.2 <= 1e-12 && worst.3 <= 1e-12,
        "G {}, Sigma {}; threads: G {}, Sigma {}",
        worst.0,
        worst.1,
        worst.2,
        worst.3
    );
}

/// The bound of K14: the two-particle blocks of the folded ladder. The
/// measured maximum (2026-12-14) is `2.3e-16`; the threshold `1e-13`
/// leaves room for the rounding of another machine.
const K14: f64 = 1e-13;

/// Case K14: the two-particle blocks of the folded ladder are those of
/// the general one to the rounding level, `chi` and `screened` of every
/// q point of one evaluation over a fixed free `G`, on the labels of the
/// unfolded types.
#[test]
fn k14_the_two_particle_blocks_of_the_folded_ladder() {
    let c = Coupling::constant;
    let zero = Kanamori {
        u: c(0.0),
        up: c(0.0),
        j: c(0.0),
        jp: c(0.0),
    };
    let (free, _) = kanamori_ring(2, 2, zero, 1.0, 0.0);
    let (lattice, _) = kanamori_ring(2, 2, folded_kanamori(), 1.0, 0.0);
    let run = LatticeRun::with_grid(&free, 2, 0.5, NT, NTAU, BETA, HSTEP);
    let (nt, dt) = (run.contour.nt, run.contour.tmax() / run.contour.nt as f64);
    let g = run.solve(&mut KPointHartreeFock::new(&free, nt)).0;
    let ctx = run.ctx();
    let mut folded = KPointTPH::new_spin_symmetric(&lattice, nt, dt);
    let mut full = KPointTPH::new(&lattice, nt, dt);
    let _ = fixed(&ctx, &mut folded, &g);
    let _ = fixed(&ctx, &mut full, &g);
    let (a, b) = (folded.auxiliaries(), full.auxiliaries());
    assert_eq!((a.len(), b.len()), (4, 4));
    let mut worst = 0.0f64;
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.basis, y.basis);
        assert_eq!((x.q, x.quantity), (y.q, y.quantity));
        worst = worst.max(dense_difference(x.green, y.green));
    }
    eprintln!("K14: chi and screened: {worst:.3e}");
    assert!(worst <= K14, "chi and screened: {worst:.3e}");
}

/// Case K15: under a Zeeman field the approximation of a spin-symmetric
/// run is the general one: twelve types solved, and the self-energy of
/// one evaluation over a fixed `G` equal to it to the last bit.
#[test]
fn k15_under_a_field_the_ladder_is_the_general_one() {
    let c = Coupling::constant;
    let (lattice, _) = kanamori_ring(2, 2, folded_kanamori(), 1.0, 0.0);
    let field = lattice.clone().with_zeeman(vec![c(0.2); 2]).unwrap();
    let run = LatticeRun::with_grid(&field, 2, 0.5, NT, NTAU, BETA, HSTEP);
    let (nt, dt) = (run.contour.nt, run.contour.tmax() / run.contour.nt as f64);
    // the Hartree-Fock solution in the field, the two spins apart
    let g = run.solve(&mut KPointHartreeFock::new(&field, nt)).0;
    let ctx = run.ctx();
    let mut symmetric = KPointTPH::new_spin_symmetric(&field, nt, dt);
    let mut full = KPointTPH::new(&field, nt, dt);
    assert_eq!(
        (symmetric.block_size(), full.block_size()),
        (Some(12), Some(12))
    );
    let a = fixed(&ctx, &mut symmetric, &g);
    let b = fixed(&ctx, &mut full, &g);
    let mut worst = 0.0f64;
    for (x, y) in a.as_slice().iter().zip(b.as_slice()) {
        worst = worst.max(dense_difference(x, y));
    }
    eprintln!("K15: Sigma in the field: {worst:.3e}");
    assert_eq!(worst, 0.0, "Sigma in the field: {worst:.3e}");
}
