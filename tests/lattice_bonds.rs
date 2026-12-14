//
// Project : QuYuan (曲院)
// File    : tests/lattice_bonds.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the non-local bonds in momentum space
//

//! The acceptance cases of the non-local bonds of the momentum-space
//! approximations (`docs/theory/kpoint_ladder.md`, section 6): the
//! periodic rings with an on-site `U` and a nearest-neighbour `V`
//! against the real-space cluster, on a fixed free Green's function (B1)
//! and self-consistently on a quench (B2), a bond of zero amplitude
//! against the on-site channel (B3), two cells of two site-orbitals
//! against their cluster (B4), the conservation after a quench of
//! `V` (B5), two bonds of a different time dependence against the
//! cluster (B6) and the two-site cell against its cluster: HF (B7),
//! 2B and GW (B8), the ladders (B9) and GW in a Zeeman field (B10).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use feynman::greens::{GreenSet, KPointIdx};
use feynman::model::{Cluster, Coupling, Drive, DriveShape, Lattice, Term};
use feynman::sigma::{
    GW, HartreeFock, KPointGW, KPointHartreeFock, KPointSecondBorn, KPointTPH, KPointTPP,
    SecondBorn, SelfEnergy, TMatrixPH, TMatrixPP,
};

use feynman::observables::drift;

use crate::util::LatticeRun;

use crate::util::{
    HSTEP, cluster_run, dense_difference, energy_series, fixed, fourier_to_cluster,
    fourier_to_cluster_general, is_release, ring, ring_bonds_cluster, ring_cluster,
    ring_two_bonds_cluster, ring_with_bonds, ring_with_two_bonds, two_site_cell,
};

/// The dense block of a cluster run.
fn single(g: &GreenSet) -> &ContourGreen {
    g.get(KPointIdx(0), 0)
}

/// Case B1: on the free Green's function of the rings of `N = 3, 4` (the
/// solver order 2), one evaluation of the second Born and of the two
/// ladders of the on-site `U = 2` and the nearest-neighbour `V = 0.5`
/// equals the self-energy of the cluster approximation on the free
/// Green's function of the cluster, component by component after the
/// Fourier transform.
#[test]
fn b1_fixed_free_input_matches_the_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let (u, v) = (Coupling::constant(2.0), Coupling::constant(0.5));
    let zero = Coupling::constant(0.0);
    for n in [3, 4] {
        let free = ring(n, -1.0, zero.clone(), 1.0);
        let free_cluster = ring_cluster(n, -1.0, zero.clone(), 1.0);
        let run = LatticeRun::with_grid(&free, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, &free_cluster, 0.5);
        let (g, _) = run.solve(&mut KPointHartreeFock::new(&free, nt));
        let (gc, _) = crun.solve(&mut HartreeFock::new(&free_cluster, nt));
        let lattice = ring_with_bonds(n, -1.0, u.clone(), v.clone(), 1.0);
        let cluster = ring_bonds_cluster(n, -1.0, u.clone(), v.clone(), 1.0);
        let (ctx, cctx) = (run.ctx(), crun.ctx());
        let s2 = fixed(&ctx, &mut KPointSecondBorn::new(&lattice, nt, hstep), &g);
        let c2 = fixed(&cctx, &mut SecondBorn::new(&cluster, nt, hstep), &gc);
        let sp = fixed(&ctx, &mut KPointTPP::new(&lattice, nt, hstep), &g);
        let cp = fixed(&cctx, &mut TMatrixPP::new(&cluster, nt, hstep), &gc);
        // the ladder of a run symmetric in the spins (V30 of the v5 plan)
        let sh = fixed(
            &ctx,
            &mut KPointTPH::new_spin_symmetric(&lattice, nt, hstep),
            &g,
        );
        let ch = fixed(&cctx, &mut TMatrixPH::new(&cluster, nt, hstep), &gc);
        for (name, sk, sc) in [("2b", &s2, &c2), ("tpp", &sp, &cp), ("tph", &sh, &ch)] {
            let ds = dense_difference(&fourier_to_cluster(&run, sk), single(sc));
            eprintln!("B1: N = {n} {name}: Sigma {ds:.3e}");
            assert!(ds <= 1e-10, "N = {n} {name}: Sigma {ds:.3e}");
        }
    }
}

/// Case B2: the rings of `N = 3, 4` on the quench `U: 0 -> 2`,
/// `V: 0 -> 0.5` at `t = 0`: `G` and `Sigma` of HF, 2B, TPP and TPH
/// against the real-space cluster with the same bonds, after the Fourier
/// transform (`docs/theory/kpoint_ladder.md`, section 6).
#[test]
fn b2_rings_with_bonds_match_the_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let (u, v) = (
        Coupling::driven(0.0, 2.0, Drive::step(0.0)),
        Coupling::driven(0.0, 0.5, Drive::step(0.0)),
    );
    for n in [3, 4] {
        let lattice = ring_with_bonds(n, -1.0, u.clone(), v.clone(), 1.0);
        let cluster = ring_bonds_cluster(n, -1.0, u.clone(), v.clone(), 1.0);
        let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, &cluster, 0.5);
        let (gh, sh) = run.solve(&mut KPointHartreeFock::new(&lattice, nt));
        let (ch, csh) = crun.solve(&mut HartreeFock::new(&cluster, nt));
        let (g2, s2) = run.solve(&mut KPointSecondBorn::new(&lattice, nt, hstep));
        let (c2, cs2) = crun.solve(&mut SecondBorn::new(&cluster, nt, hstep));
        let (gp, sp) = run.solve(&mut KPointTPP::new(&lattice, nt, hstep));
        let (cp, csp) = crun.solve(&mut TMatrixPP::new(&cluster, nt, hstep));
        let (ghole, shole) = run.solve(&mut KPointTPH::new_spin_symmetric(&lattice, nt, hstep));
        let (chole, cshole) = crun.solve(&mut TMatrixPH::new(&cluster, nt, hstep));
        for (name, gk, sk, gc, sc) in [
            ("hf", &gh, &sh, &ch, &csh),
            ("2b", &g2, &s2, &c2, &cs2),
            ("tpp", &gp, &sp, &cp, &csp),
            ("tph", &ghole, &shole, &chole, &cshole),
        ] {
            let dg = dense_difference(&fourier_to_cluster(&run, gk), single(gc));
            let ds = dense_difference(&fourier_to_cluster(&run, sk), single(sc));
            eprintln!("B2: N = {n} {name}: G {dg:.3e}, Sigma {ds:.3e}");
            assert!(
                dg <= 1e-10 && ds <= 1e-10,
                "N = {n} {name}: G {dg:.3e}, Sigma {ds:.3e}"
            );
        }
    }
}

/// Case B3: a bond of zero amplitude takes the pair basis and reproduces
/// the on-site channel: the ring of `N = 4` on the quench `U: 0 -> 2`
/// gives the same `G` and `Sigma` as the ring without the bond for 2B,
/// TPP and TPH.
#[test]
fn b3_zero_bond_is_the_onsite_channel() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let u = Coupling::driven(0.0, 2.0, Drive::step(0.0));
    let plain = ring(4, -1.0, u.clone(), 1.0);
    let bonded = ring_with_bonds(4, -1.0, u, Coupling::constant(0.0), 1.0);
    let run = LatticeRun::with_grid(&plain, 2, 0.5, nt, ntau, beta, hstep);
    let compare = |name: &str, gp: &GreenSet, sp: &GreenSet, gb: &GreenSet, sb: &GreenSet| {
        let dg = dense_difference(&fourier_to_cluster(&run, gp), &fourier_to_cluster(&run, gb));
        let ds = dense_difference(&fourier_to_cluster(&run, sp), &fourier_to_cluster(&run, sb));
        eprintln!("B3: {name}: G {dg:.3e}, Sigma {ds:.3e}");
        assert!(
            dg <= 1e-10 && ds <= 1e-10,
            "{name}: G {dg:.3e}, Sigma {ds:.3e}"
        );
    };
    let (mut p, mut b) = (
        KPointSecondBorn::new(&plain, nt, hstep),
        KPointSecondBorn::new(&bonded, nt, hstep),
    );
    let (gp, sp) = run.solve(&mut p);
    let (gb, sb) = run.solve(&mut b);
    compare("2b", &gp, &sp, &gb, &sb);
    let (mut p, mut b) = (
        KPointTPP::new(&plain, nt, hstep),
        KPointTPP::new(&bonded, nt, hstep),
    );
    let (gp, sp) = run.solve(&mut p);
    let (gb, sb) = run.solve(&mut b);
    compare("tpp", &gp, &sp, &gb, &sb);
    let (mut p, mut b) = (
        KPointTPH::new(&plain, nt, hstep),
        KPointTPH::new_spin_symmetric(&bonded, nt, hstep),
    );
    let (gp, sp) = run.solve(&mut p);
    let (gb, sb) = run.solve(&mut b);
    compare("tph", &gp, &sp, &gb, &sb);
}

/// Case B4: two cells of two site-orbitals at the same position (a
/// four-site ring with the intra-cell hopping `-1` and the inter-cell
/// hopping `-0.6`) on the quench `U: 0 -> 2` with the intra-cell bond
/// `V: 0 -> 0.5` and the inter-cell bond `V: 0 -> 0.3`: `G` and `Sigma`
/// of HF, 2B, TPP and TPH against the four-site cluster after the
/// Fourier transform with the basis positions. A bond `(a, b, r)` of
/// the lattice between two different site-orbitals is the cluster bond
/// of twice its amplitude, the reverse bond being implied
/// (`docs/theory/lattice.md`, section 3).
#[test]
fn b4_two_site_orbitals_match_the_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let c = Coupling::constant;
    let quench = |v0: f64, v1: f64| Coupling::driven(v0, v1, Drive::step(0.0));
    let (u, v1, v2) = (quench(0.0, 2.0), quench(0.0, 0.5), quench(0.0, 0.3));
    let lattice = Lattice::new(
        vec![2],
        vec![vec![1.0]],
        vec![vec![0.0], vec![0.0]],
        1,
        vec![c(0.0); 2],
        vec![
            Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: c(-1.0),
            },
            Term {
                a: 1,
                b: 0,
                r: vec![1],
                c: c(-0.6),
            },
        ],
        vec![u.clone(); 2],
        vec![
            Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: v1,
            },
            Term {
                a: 0,
                b: 1,
                r: vec![1],
                c: v2,
            },
        ],
        c(1.0),
    )
    .unwrap();
    // the site `cell * 2 + site-orbital`; the reverse of every lattice
    // bond joins the same pairs, so each cluster bond carries twice the
    // amplitude
    let cluster = Cluster::new(
        4,
        1,
        vec![c(0.0); 4],
        vec![
            (0, 1, c(-1.0)),
            (2, 3, c(-1.0)),
            (1, 2, c(-0.6)),
            (0, 3, c(-0.6)),
        ],
        vec![u.clone(); 4],
        vec![
            (0, 1, quench(0.0, 1.0)),
            (2, 3, quench(0.0, 1.0)),
            (0, 3, quench(0.0, 0.6)),
            (1, 2, quench(0.0, 0.6)),
        ],
        c(1.0),
    )
    .unwrap();
    let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
    let crun = cluster_run(&run, &cluster, 0.5);
    let (gh, sh) = run.solve(&mut KPointHartreeFock::new(&lattice, nt));
    let (ch, csh) = crun.solve(&mut HartreeFock::new(&cluster, nt));
    let (g2, s2) = run.solve(&mut KPointSecondBorn::new(&lattice, nt, hstep));
    let (c2, cs2) = crun.solve(&mut SecondBorn::new(&cluster, nt, hstep));
    let (gp, sp) = run.solve(&mut KPointTPP::new(&lattice, nt, hstep));
    let (cp, csp) = crun.solve(&mut TMatrixPP::new(&cluster, nt, hstep));
    let (ghole, shole) = run.solve(&mut KPointTPH::new(&lattice, nt, hstep));
    let (chole, cshole) = crun.solve(&mut TMatrixPH::new(&cluster, nt, hstep));
    for (name, gk, sk, gc, sc) in [
        ("hf", &gh, &sh, &ch, &csh),
        ("2b", &g2, &s2, &c2, &cs2),
        ("tpp", &gp, &sp, &cp, &csp),
        ("tph", &ghole, &shole, &chole, &cshole),
    ] {
        let dg = dense_difference(&fourier_to_cluster_general(&run, gk), single(gc));
        let ds = dense_difference(&fourier_to_cluster_general(&run, sk), single(sc));
        eprintln!("B4: {name}: G {dg:.3e}, Sigma {ds:.3e}");
        assert!(
            dg <= 1e-10 && ds <= 1e-10,
            "{name}: G {dg:.3e}, Sigma {ds:.3e}"
        );
    }
}

/// Case B5: conservation after the quench `U: 1 -> 2`, `V: 0.3 -> 0.6`
/// on the ring of `N = 4` with 2B, TPP and TPH on a grid of `10` steps
/// (the quick profile order 2, the release profile order 4): `N` and
/// `E_tot` are conserved within the absolute thresholds of the cases R6
/// and R11 of `tests/lattice.rs`.
#[test]
fn b5_conservation_after_the_quench() {
    let quench = |v0: f64, v1: f64| Coupling::driven(v0, v1, Drive::step(0.0));
    let lattice = ring_with_bonds(4, -1.0, quench(1.0, 2.0), quench(0.3, 0.6), 1.0);
    let order = if is_release() { 4 } else { 2 };
    let run = LatticeRun::with_grid(&lattice, order, 0.5, 10, 24, 5.0, HSTEP);
    let (nt, dt) = (run.contour.nt, HSTEP);
    let mut born = KPointSecondBorn::new(&lattice, nt, dt);
    let (g, s) = run.solve(&mut born);
    let s2 = energy_series(&run, &g, &s, &|t, k, spin| {
        born.sigma_at(t, k, spin).clone()
    });
    let mut tpp = KPointTPP::new(&lattice, nt, dt);
    let (g, s) = run.solve(&mut tpp);
    let sp = energy_series(&run, &g, &s, &|t, k, spin| tpp.sigma_at(t, k, spin).clone());
    let mut tph = KPointTPH::new(&lattice, nt, dt);
    let (g, s) = run.solve(&mut tph);
    let sh = energy_series(&run, &g, &s, &|t, k, spin| tph.sigma_at(t, k, spin).clone());
    let (norm, base) = (s2.n[0], 0);
    let (tol_n, tol_e) = if is_release() {
        (1e-4, 3e-4)
    } else {
        (2e-3, 3e-3)
    };
    for (name, series) in [("2B", &s2), ("TPP", &sp), ("TPH", &sh)] {
        let (dn, de) = (
            drift(&series.n, base, norm),
            drift(&series.etot, base, norm),
        );
        eprintln!("B5: {name}: |dN|/N {dn:.3e}, |dE|/N {de:.3e}");
        assert!(dn <= tol_n, "{name}: |dN|/N {dn:.3e}");
        assert!(de <= tol_e, "{name}: |dE|/N {de:.3e}");
    }
}

/// Case B6: two bonds of a different time dependence. The ring of
/// `N = 5` with the on-site `U` and the nearest-neighbour bond `V`
/// ramping (a sine-squared ramp over the first three steps) and the
/// next-nearest bond `W` constant: on the free Green's function the
/// second Born of the lattice equals the second Born of the cluster
/// after the Fourier transform. The exchange term of the momentum space
/// is a closed loop and does not depend on the order of its two vertex
/// factors once the k points are summed; the exchange kernel of the
/// real-space cluster does, and takes the factor of the first time
/// argument at the earlier time of a lesser block
/// (`src/kernels/exchange.rs`).
#[test]
fn b6_two_bonds_of_different_drives_match_the_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let ramp =
        |v0: f64, v1: f64| Coupling::driven(v0, v1, Drive::ramp(DriveShape::Sin2, 0.0, 0.15));
    let (u, v, w) = (ramp(1.0, 2.0), ramp(0.2, 0.6), Coupling::constant(0.3));
    let zero = Coupling::constant(0.0);
    let n = 5;
    let free = ring(n, -1.0, zero.clone(), 1.0);
    let free_cluster = ring_cluster(n, -1.0, zero.clone(), 1.0);
    let run = LatticeRun::with_grid(&free, 2, 0.5, nt, ntau, beta, hstep);
    let crun = cluster_run(&run, &free_cluster, 0.5);
    let (g, _) = run.solve(&mut KPointHartreeFock::new(&free, nt));
    let (gc, _) = crun.solve(&mut HartreeFock::new(&free_cluster, nt));
    let lattice = ring_with_two_bonds(n, -1.0, u.clone(), v.clone(), w.clone(), 1.0);
    let cluster = ring_two_bonds_cluster(n, -1.0, u, v, w, 1.0);
    let (ctx, cctx) = (run.ctx(), crun.ctx());
    let s2 = fixed(&ctx, &mut KPointSecondBorn::new(&lattice, nt, hstep), &g);
    let c2 = fixed(&cctx, &mut SecondBorn::new(&cluster, nt, hstep), &gc);
    let ds = dense_difference(&fourier_to_cluster(&run, &s2), single(&c2));
    eprintln!("B6: N = {n} 2b: Sigma {ds:.3e}");
    assert!(ds <= 1e-10, "N = {n} 2b: Sigma {ds:.3e}");
}

/// Case B10: the two-site cell of B7 on `N = 2, 4` cells and both basis
/// positions in a Zeeman field `(0.4, -0.2)` on its two sites, the same
/// on every cell: `G` and `Sigma` of GW against the cluster. The
/// momentum-space GW solves the susceptibility of the four spin blocks
/// (`src/sigma/kpoint_gw.rs`): with `n_up != n_down` the two spin
/// channels of the spin-symmetric form no longer represent it. The
/// cluster in the field differs from the cluster without it, so the
/// comparison is not the spin-symmetric one of B8 in disguise.
#[test]
fn b10_two_site_cell_gw_with_a_zeeman_field_matches_the_cluster() {
    let (nt, ntau, beta, hstep) = (6, 16, 5.0, 0.05);
    let field = [0.4, -0.2];
    for n in [2, 4] {
        for split in [0.0, 0.5] {
            let (lattice, cluster) = two_site_cell(n, split, true);
            let zeeman = |h: f64| Coupling::constant(h);
            let lattice = lattice
                .with_zeeman(vec![zeeman(field[0]), zeeman(field[1])])
                .unwrap();
            let cluster = cluster
                .with_zeeman(
                    (0..n)
                        .flat_map(|_| field.iter().map(|h| zeeman(*h)))
                        .collect(),
                )
                .unwrap();
            let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
            let crun = cluster_run(&run, &cluster, 0.5);
            let (gw, sgw) = run.solve(&mut KPointGW::new(&lattice, nt, hstep));
            let (cgw, csgw) = crun.solve(&mut GW::new(&cluster, nt, hstep));
            let (dg, ds) = cell_difference(&run, &gw, &sgw, &cgw, &csgw);
            eprintln!("B10: N = {n}, split {split}: zeeman: gw: G {dg:.3e}, Sigma {ds:.3e}");
            assert!(
                dg <= 1e-10 && ds <= 1e-10,
                "N = {n}, split {split}: zeeman: gw: G {dg:.3e}, Sigma {ds:.3e}"
            );
            // the field acts: the cluster with it is not the cluster without it
            let (_, cluster0) = two_site_cell(n, split, true);
            let (_, cgw0) = crun.solve(&mut GW::new(&cluster0, nt, hstep));
            let d0 = dense_difference(single(&cgw), single(&cgw0));
            eprintln!("B10: N = {n}, split {split}: the field moves the cluster G by {d0:.3e}");
            assert!(
                d0 > 1e-3,
                "N = {n}, split {split}: the field does not act: {d0:.3e}"
            );
        }
    }
}

/// The differences `G` and `Sigma` of a lattice with a basis against its
/// cluster after the Fourier transform with the basis positions.
fn cell_difference(
    run: &LatticeRun,
    gk: &GreenSet,
    sk: &GreenSet,
    gc: &GreenSet,
    sc: &GreenSet,
) -> (f64, f64) {
    (
        dense_difference(&fourier_to_cluster_general(run, gk), single(gc)),
        dense_difference(&fourier_to_cluster_general(run, sk), single(sc)),
    )
}

/// Case B7: the two-site cell (`two_site_cell`: the intra-cell hopping
/// `-1`, the inter-cell hopping `-0.6`, `U = 1`, the intra-cell bond
/// `0.5` and the inter-cell bond `0.3`), the second site at the basis
/// position `0` or `0.5`: `G` of Hartree-Fock of the lattice of `N = 2`,
/// `3, 4` cells against the cluster after the Fourier transform with the
/// basis positions. The Fock term of the bonds is taken in the
/// cell-periodic gauge, on the hermitian part of the density and with
/// the phases by site (`src/sigma/kpoint_hf.rs`); with the real parts of
/// its elements it was wrong from `N = 3` on and for the split basis.
#[test]
fn b7_two_site_cell_hartree_fock_matches_the_cluster() {
    let (nt, ntau, beta, hstep) = (6, 16, 5.0, 0.05);
    for n in [2, 3, 4] {
        for split in [0.0, 0.5] {
            let (lattice, cluster) = two_site_cell(n, split, true);
            let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
            let crun = cluster_run(&run, &cluster, 0.5);
            let (g, s) = run.solve(&mut KPointHartreeFock::new(&lattice, nt));
            let (gc, sc) = crun.solve(&mut HartreeFock::new(&cluster, nt));
            let (dg, ds) = cell_difference(&run, &g, &s, &gc, &sc);
            eprintln!("B7: N = {n}, split {split}: hf: G {dg:.3e}, Sigma {ds:.3e}");
            assert!(
                dg <= 1e-10 && ds <= 1e-10,
                "N = {n}, split {split}: hf: G {dg:.3e}, Sigma {ds:.3e}"
            );
        }
    }
}

/// Case B8: the two-site cell of B7 on `N = 2, 4` cells and both basis
/// positions: `G` and `Sigma` of 2B and GW against the cluster. The
/// self-consistent run needs the Fock term on the hermitian part of the
/// density: after the first start-up solve the iterate is not a solution
/// and its equal-time lesser block is not antihermitian to about `1e-5`.
#[test]
fn b8_two_site_cell_second_born_and_gw_match_the_cluster() {
    let (nt, ntau, beta, hstep) = (6, 16, 5.0, 0.05);
    for n in [2, 4] {
        for split in [0.0, 0.5] {
            let (lattice, cluster) = two_site_cell(n, split, true);
            let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
            let crun = cluster_run(&run, &cluster, 0.5);
            let (g2, s2) = run.solve(&mut KPointSecondBorn::new(&lattice, nt, hstep));
            let (c2, cs2) = crun.solve(&mut SecondBorn::new(&cluster, nt, hstep));
            let (gw, sgw) = run.solve(&mut KPointGW::new(&lattice, nt, hstep));
            let (cgw, csgw) = crun.solve(&mut GW::new(&cluster, nt, hstep));
            for (name, gk, sk, gc, sc) in
                [("2b", &g2, &s2, &c2, &cs2), ("gw", &gw, &sgw, &cgw, &csgw)]
            {
                let (dg, ds) = cell_difference(&run, gk, sk, gc, sc);
                eprintln!("B8: N = {n}, split {split}: {name}: G {dg:.3e}, Sigma {ds:.3e}");
                assert!(
                    dg <= 1e-10 && ds <= 1e-10,
                    "N = {n}, split {split}: {name}: G {dg:.3e}, Sigma {ds:.3e}"
                );
            }
        }
    }
}

/// Case B9: the two-site cell of B7 on `N = 2` cells and both basis
/// positions, on a fixed input (the Hartree-Fock solution of the cell
/// without the bonds, the same on both sides): one evaluation of TPP and
/// TPH of the lattice with the bonds equals the self-energy of the
/// cluster ladders after the Fourier transform, as B1 does for the
/// rings. The self-consistent ladders of the cell are the costlier case
/// of `docs/acceptance/v3-index.md`.
#[test]
fn b9_two_site_cell_ladders_match_the_cluster() {
    let (nt, ntau, beta, hstep) = (6, 16, 5.0, 0.05);
    for split in [0.0, 0.5] {
        let (lattice, cluster) = two_site_cell(2, split, true);
        let (plain, plain_cluster) = two_site_cell(2, split, false);
        let run = LatticeRun::with_grid(&plain, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, &plain_cluster, 0.5);
        let (g, _) = run.solve(&mut KPointHartreeFock::new(&plain, nt));
        let (gc, _) = crun.solve(&mut HartreeFock::new(&plain_cluster, nt));
        let (ctx, cctx) = (run.ctx(), crun.ctx());
        for (name, sk, sc) in [
            (
                "tpp",
                fixed(&ctx, &mut KPointTPP::new(&lattice, nt, hstep), &g),
                fixed(&cctx, &mut TMatrixPP::new(&cluster, nt, hstep), &gc),
            ),
            (
                "tph",
                fixed(&ctx, &mut KPointTPH::new(&lattice, nt, hstep), &g),
                fixed(&cctx, &mut TMatrixPH::new(&cluster, nt, hstep), &gc),
            ),
        ] {
            let ds = dense_difference(&fourier_to_cluster_general(&run, &sk), single(&sc));
            eprintln!("B9: N = 2, split {split}: {name}: Sigma {ds:.3e}");
            assert!(ds <= 1e-10, "N = 2, split {split}: {name}: Sigma {ds:.3e}");
        }
    }
}
