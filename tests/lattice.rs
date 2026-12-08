//
// Project : QuYuan (曲院)
// File    : tests/lattice.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the k-space lattice model
//

//! The acceptance cases of the k-space lattice model
//! (`docs/acceptance/p9-cases.md`): the periodic rings against the
//! real-space cluster and the exact diagonalization, the Peierls phase,
//! the conservation, the approximation-error table, the selected
//! components and the golden standards `tests/golden/p9-2b-ring-quench.txt`
//! (and `-release.txt`), written by `write_golden_2b_ring_quench` (ignored).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::PathBuf;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{ContourGreen, MATSUBARA};

use kadanoffbaym::io::fmt_g17;
use kadanoffbaym::observables::density_matrix;

use feynman::ed::{HubbardModel, RealTimeEvolution, ThermalState};
use feynman::greens::{GreenSet, HamiltonianSet, KPointIdx, SPIN, SpinLayout};
use feynman::model::{Cluster, Coupling, Drive, Lattice, Pulse, Term, gregory_integral};
use feynman::observables::{
    cell_particle_number, current_peierls, current_plain, drift, occupation, potential_energy,
    total_kinetic_energy,
};
use feynman::output::{Element, read_block, write_block, write_table};
use feynman::sigma::{
    GW, HartreeFock, KPointGW, KPointHartreeFock, KPointSecondBorn, KPointTPH, KPointTPP,
    SecondBorn, SelfEnergy, TMatrixPH, TMatrixPP,
};

use crate::util::{HSTEP, K, LatticeRun};

use crate::util::{
    cluster_run, dense_difference, fourier_to_cluster, fourier_to_cluster_general, golden_path,
    is_release, max_abs_difference, ring, ring_cluster,
};

/// The quench `U: 0 -> 2` at `t = 0` of the rings.
fn quench_u() -> Coupling {
    Coupling::driven(0.0, 2.0, Drive::step(0.0))
}

/// The dense block of a cluster run.
fn single(g: &GreenSet) -> &ContourGreen {
    g.get(K, 0)
}

/// The observables of a k-space run on the library steps `0..=nt`: the
/// cell particle number, the energies and the two currents; `nk[t][k]`
/// is the occupation of the k point summed over the spins.
struct Series {
    /// `N(t)`.
    n: Vec<f64>,

    /// `E_kin(t)`.
    ekin: Vec<f64>,

    /// `E_pot(t)`.
    epot: Vec<f64>,

    /// `E_tot(t)`.
    etot: Vec<f64>,

    /// `j_plain(t)`.
    j_plain: Vec<f64>,

    /// `j_peierls(t)`.
    j_peierls: Vec<f64>,

    /// `sum_sigma n_{k sigma}(t)`.
    nk: Vec<Vec<f64>>,
}

/// The series of a run; `sigma_h` gives the recorded `Sigma^HF` block of
/// the k point and the spin at the step.
fn series(
    run: &LatticeRun,
    g: &GreenSet,
    sigma: &GreenSet,
    sigma_h: &dyn Fn(i64, usize, usize) -> DenseMat,
) -> Series {
    let (nt, nk) = (run.contour.nt, run.lattice.nk());
    let (beta, dt) = (run.contour.beta, run.contour.tmax() / run.contour.nt as f64);
    let mut s = Series {
        n: Vec::new(),
        ekin: Vec::new(),
        epot: Vec::new(),
        etot: Vec::new(),
        j_plain: Vec::new(),
        j_peierls: Vec::new(),
        nk: Vec::new(),
    };
    for tstp in 0..=nt {
        let blocks: Vec<DenseMat> = (0..nk)
            .flat_map(|k| (0..SPIN).map(move |spin| sigma_h(tstp, k, spin)))
            .collect();
        let ekin = total_kinetic_energy(tstp, &run.lattice, g, &run.a_field, dt);
        let epot = potential_energy(tstp, &run.lattice, g, sigma, &blocks, &run.integ, beta, dt);
        s.n.push(cell_particle_number(tstp, &run.lattice, g));
        s.ekin.push(ekin);
        s.epot.push(epot);
        s.etot.push(ekin + epot);
        s.j_plain.push(current_plain(tstp, &run.lattice, g, dt));
        s.j_peierls
            .push(current_peierls(tstp, &run.lattice, g, &run.a_field, dt));
        s.nk.push(
            (0..nk)
                .map(|k| {
                    (0..SPIN)
                        .map(|spin| occupation(tstp, g, k, spin))
                        .sum::<f64>()
                })
                .collect(),
        );
    }
    s
}

/// The exact diagonalization of a ring of `n` sites: the hopping of
/// `ring_cluster`, the on-site `u` per site and `mu`.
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

/// Case R3: the rings of `N = 2, 3, 4` sites on the quench `U: 0 -> 2`
/// at `mu = 1`, order 2, a short grid: `G` and `Sigma` of the k-space
/// run against the real-space cluster run of the same approximation,
/// component by component after the Fourier transform, for HF, 2B and
/// GW.
#[test]
fn r3_rings_match_the_real_space_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    for n in [2, 3, 4] {
        let lattice = ring(n, -1.0, quench_u(), 1.0);
        let cluster = ring_cluster(n, -1.0, quench_u(), 1.0);
        let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, &cluster, 0.5);
        let (gh, sh) = run.solve(&mut KPointHartreeFock::new(&lattice, nt));
        let (ch, csh) = crun.solve(&mut HartreeFock::new(&cluster, nt));
        let (g2, s2) = run.solve(&mut KPointSecondBorn::new(&lattice, nt, hstep));
        let (c2, cs2) = crun.solve(&mut SecondBorn::new(&cluster, nt, hstep));
        let (gg, sg) = run.solve(&mut KPointGW::new(&lattice, nt, hstep));
        let (cg, csg) = crun.solve(&mut GW::new(&cluster, nt, hstep));
        for (name, gk, sk, gc, sc) in [
            ("hf", &gh, &sh, &ch, &csh),
            ("2b", &g2, &s2, &c2, &cs2),
            ("gw", &gg, &sg, &cg, &csg),
        ] {
            let dg = dense_difference(&fourier_to_cluster(&run, gk), single(gc));
            let ds = dense_difference(&fourier_to_cluster(&run, sk), single(sc));
            eprintln!("R3: N = {n} {name}: G {dg:.3e}, Sigma {ds:.3e}");
            assert!(
                dg <= 1e-10 && ds <= 1e-10,
                "N = {n} {name}: G {dg:.3e}, Sigma {ds:.3e}"
            );
        }
    }
}

/// Case R1: the ring of `N = 4`, `t = 1`, `mu = 1`, `U = 0`, under the
/// pulse `E0 = 1`, `omega = 6`, `t0 = 1`, `w = 0.5` (HF, a vanishing
/// self-energy): `n_k(t)` stays at `n_k(0)`, the two currents equal the
/// direct sums with the band velocity `-2 t sin(k)` and `-2 t sin(k - A(t))`,
/// and `G^R_k(t, 0)` equals the free phase under the Peierls substitution
/// by the Gregory weights of the solver.
#[test]
fn r1_pulse_free_propagation() {
    let pulse = Pulse {
        e0: 1.0,
        omega: 6.0,
        t0: 1.0,
        width: 0.5,
    };
    let lattice = ring(4, 1.0, Coupling::constant(0.0), 1.0).with_pulse(pulse);
    let order = if is_release() { 4 } else { 2 };
    let run = LatticeRun::new(&lattice, order, 0.5);
    let (g, _) = run.solve(&mut KPointHartreeFock::new(&lattice, run.contour.nt));
    let (nt, nk) = (run.contour.nt, lattice.nk());
    let dt = run.contour.tmax() / nt as f64;
    // the populations of the Houston states are conserved
    let mut worst_n = 0.0f64;
    for k in 0..nk {
        let occ = |tstp: i64| {
            (0..SPIN)
                .map(|spin| occupation(tstp, &g, k, spin))
                .sum::<f64>()
        };
        for tstp in 0..=nt {
            worst_n = worst_n.max((occ(tstp) - occ(0)).abs());
        }
    }
    // the currents against the direct sums
    let (mut worst_plain, mut worst_peierls) = (0.0f64, 0.0f64);
    for tstp in 0..=nt {
        let a = run.a_at(tstp);
        let (mut plain, mut peierls) = (0.0, 0.0);
        for k in 0..nk {
            let kv = lattice.k_point(KPointIdx(k));
            let n = (0..SPIN)
                .map(|spin| occupation(tstp, &g, k, spin))
                .sum::<f64>();
            plain += -2.0 * kv[0].sin() * n;
            peierls += -2.0 * (kv[0] - a).sin() * n;
        }
        let w = lattice.weight();
        worst_plain = worst_plain.max((current_plain(tstp, &lattice, &g, dt) - w * plain).abs());
        worst_peierls = worst_peierls
            .max((current_peierls(tstp, &lattice, &g, &run.a_field, dt) - w * peierls).abs());
    }
    // G^R_k(t, 0) = -i exp(-i int_0^t (eps(k - A(s)) - mu) ds)
    let mut worst_gr = 0.0f64;
    for k in 0..nk {
        let kv = lattice.k_point(KPointIdx(k));
        let mut e = vec![0.0; nt as usize + 2];
        for n in 0..=nt {
            e[n as usize + 1] = 2.0 * (kv[0] - run.a_at(n)).cos() - run.mu;
        }
        let phi = gregory_integral(&e, dt, nt, order);
        let gb = g.get(KPointIdx(k), 0);
        for n in 0..=nt {
            let got = gb.ret.block(gb.ret.idx(n, 0))[0];
            let p = phi[n as usize + 1];
            let want = Complex::new(-p.sin(), -p.cos());
            worst_gr = worst_gr.max((got - want).abs());
        }
    }
    eprintln!(
        "R1: |dn_k| {worst_n:.3e}, j_plain {worst_plain:.3e}, j_peierls {worst_peierls:.3e}, G^R vs the phase {worst_gr:.3e}"
    );
    assert!(worst_plain <= 1e-12, "j_plain: {worst_plain:.3e}");
    assert!(worst_peierls <= 1e-12, "j_peierls: {worst_peierls:.3e}");
    // measured: quick (order 2) 7.2e-3 and 1.8e-3, release (order 4) 2.0e-4
    let tol = if is_release() { 1e-3 } else { 2e-2 };
    assert!(worst_n <= tol, "|dn_k|: {worst_n:.3e}");
    assert!(worst_gr <= tol, "G^R vs the phase: {worst_gr:.3e}");
}

/// Case R2: the rings `N = 2, 3, 4` at `U = 0` without a pulse: the
/// Matsubara Green's function and the Matsubara density matrix of the
/// real-space sites against the exact diagonalization.
#[test]
fn r2_free_rings_match_ed() {
    for n in [2, 3, 4] {
        let lattice = ring(n, -1.0, Coupling::constant(0.0), 1.0);
        let run = LatticeRun::new(&lattice, 2, 0.5);
        let (g, _) = run.solve(&mut KPointHartreeFock::new(&lattice, run.contour.nt));
        let ed = ed_ring(n, -1.0, 0.0, 1.0);
        let state = ThermalState::new(&ed, run.contour.beta);
        let dense = fourier_to_cluster(&run, &g);
        let (d, ntau, beta) = (2 * n, run.contour.ntau, run.contour.beta);
        let mut worst_g = 0.0f64;
        for m in 0..=ntau {
            let tau = m as f64 * beta / ntau as f64;
            for a in 0..d {
                for b in 0..d {
                    let x = dense.mat.block(m as usize)[a * d + b].re;
                    worst_g = worst_g.max((x - state.green(&ed, a, b, tau)).abs());
                }
            }
        }
        let rho = density_matrix(&dense, MATSUBARA);
        let rho_ed = state.density_matrix(&ed);
        let mut worst_rho = 0.0f64;
        for a in 0..d {
            for b in 0..d {
                worst_rho = worst_rho.max((rho.get(a, b).re - rho_ed[a * d + b]).abs());
            }
        }
        eprintln!("R2: N = {n}: G^M vs ED {worst_g:.3e}, rho^M vs ED {worst_rho:.3e}");
        // the Fixpoint Matsubara method leaves a residual of about 1e-11
        // even for a vanishing self-energy
        assert!(worst_g <= 1e-10, "N = {n}: G^M vs ED {worst_g:.3e}");
        assert!(worst_rho <= 1e-10, "N = {n}: rho^M vs ED {worst_rho:.3e}");
    }
}

/// Case R4: the two-dimensional `2 x 2` periodic lattice with one site
/// per cell, and two cells of a two-site basis (a dimerized four-site
/// ring), on the quench `U: 0 -> 2`: `G` and `Sigma` of HF, 2B and GW
/// against the four-site cluster of the same geometry, after the Fourier
/// transform with the basis positions in the phases.
#[test]
fn r4_two_dimensions_and_a_basis_match_the_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let c = Coupling::constant;
    // (a) the 2 x 2 lattice: the cell (m1, m2) is the site m1 * 2 + m2,
    // both directions of a two-cell axis join the same pair (2 t)
    let square = Lattice::new(
        vec![2, 2],
        vec![vec![1.0, 0.0], vec![0.0, 1.0]],
        vec![vec![0.0, 0.0]],
        1,
        vec![c(0.0)],
        vec![
            Term {
                a: 0,
                b: 0,
                r: vec![1, 0],
                c: c(-1.0),
            },
            Term {
                a: 0,
                b: 0,
                r: vec![0, 1],
                c: c(-1.0),
            },
        ],
        vec![quench_u()],
        vec![],
        c(1.0),
    )
    .unwrap();
    let square_cluster = Cluster::new(
        4,
        1,
        vec![c(0.0); 4],
        vec![
            (0, 1, c(-2.0)),
            (2, 3, c(-2.0)),
            (0, 2, c(-2.0)),
            (1, 3, c(-2.0)),
        ],
        vec![quench_u(); 4],
        vec![],
        c(1.0),
    )
    .unwrap();
    // (b) two cells of the basis (0, 1/2): the site (cell, alpha) is
    // cell * 2 + alpha; the intra-cell bond t1 and the inter-cell bond t2
    let dimerized = Lattice::new(
        vec![2],
        vec![vec![1.0]],
        vec![vec![0.0], vec![0.5]],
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
        vec![quench_u(); 2],
        vec![],
        c(1.0),
    )
    .unwrap();
    let dimerized_cluster = Cluster::new(
        4,
        1,
        vec![c(0.0); 4],
        vec![
            (0, 1, c(-1.0)),
            (2, 3, c(-1.0)),
            (1, 2, c(-0.6)),
            (0, 3, c(-0.6)),
        ],
        vec![quench_u(); 4],
        vec![],
        c(1.0),
    )
    .unwrap();
    for (name, lattice, cluster) in [
        ("square", &square, &square_cluster),
        ("dimerized", &dimerized, &dimerized_cluster),
    ] {
        let run = LatticeRun::with_grid(lattice, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, cluster, 0.5);
        let (gh, sh) = run.solve(&mut KPointHartreeFock::new(lattice, nt));
        let (ch, csh) = crun.solve(&mut HartreeFock::new(cluster, nt));
        let (g2, s2) = run.solve(&mut KPointSecondBorn::new(lattice, nt, hstep));
        let (c2, cs2) = crun.solve(&mut SecondBorn::new(cluster, nt, hstep));
        let (gg, sg) = run.solve(&mut KPointGW::new(lattice, nt, hstep));
        let (cg, csg) = crun.solve(&mut GW::new(cluster, nt, hstep));
        for (approx, gk, sk, gc, sc) in [
            ("hf", &gh, &sh, &ch, &csh),
            ("2b", &g2, &s2, &c2, &cs2),
            ("gw", &gg, &sg, &cg, &csg),
        ] {
            let dg = dense_difference(&fourier_to_cluster_general(&run, gk), single(gc));
            let ds = dense_difference(&fourier_to_cluster_general(&run, sk), single(sc));
            eprintln!("R4: {name} {approx}: G {dg:.3e}, Sigma {ds:.3e}");
            assert!(
                dg <= 1e-10 && ds <= 1e-10,
                "{name} {approx}: G {dg:.3e}, Sigma {ds:.3e}"
            );
        }
    }
}

/// Case R5: the Peierls phase enters the dispersion only: the vertex
/// record of the GW approximation of a pulsed ring is the one of the run
/// without the pulse, element by element, while `h_k(t)` is not.
#[test]
fn r5_the_phase_enters_the_dispersion_only() {
    let pulse = Pulse {
        e0: 1.0,
        omega: 6.0,
        t0: 1.0,
        width: 0.5,
    };
    let plain = ring(4, -1.0, quench_u(), 1.0);
    let pulsed = plain.clone().with_pulse(pulse);
    let (nt, hstep) = (5, 0.05);
    let run_p = LatticeRun::with_grid(&plain, 2, 0.5, nt, 8, 5.0, hstep);
    let run_d = LatticeRun::with_grid(&pulsed, 2, 0.5, nt, 8, 5.0, hstep);
    let gw_p = KPointGW::new(&plain, nt, hstep);
    let gw_d = KPointGW::new(&pulsed, nt, hstep);
    for tstp in 0..=nt {
        for q in 0..plain.nk() {
            assert_eq!(
                gw_p.vertex_at(tstp, q).raw(),
                gw_d.vertex_at(tstp, q).raw(),
                "the vertex at the step {tstp}, k point {q}"
            );
        }
    }
    for q in 0..plain.nk() {
        assert_eq!(
            gw_p.vertex_at(MATSUBARA, q).raw(),
            gw_d.vertex_at(MATSUBARA, q).raw()
        );
    }
    // h_k(t) carries the phase: the pulsed Hamiltonian differs from the
    // plain one once the field is on, and agrees in the Matsubara slot
    let mut differs = false;
    let mut agrees = true;
    for k in 0..plain.nk() {
        for spin in 0..SPIN {
            let (hp, hd) = (
                run_p.h.get(KPointIdx(k), spin),
                run_d.h.get(KPointIdx(k), spin),
            );
            for tstp in 0..=nt {
                differs |= hp.block(tstp) != hd.block(tstp);
            }
            agrees &= hp.block(MATSUBARA) == hd.block(MATSUBARA);
        }
    }
    assert!(differs && agrees);
}

/// Case R6: the ring of `N = 4` on the quench `U: 1 -> 2`, 2B and GW:
/// the particle number and the total energy are conserved.
#[test]
fn r6_conservation_after_the_quench() {
    let u = Coupling::driven(1.0, 2.0, Drive::step(0.0));
    let lattice = ring(4, -1.0, u, 1.0);
    let order = if is_release() { 4 } else { 2 };
    let run = LatticeRun::new(&lattice, order, 0.5);
    let (nt, dt) = (run.contour.nt, run.contour.tmax() / run.contour.nt as f64);
    let mut born = KPointSecondBorn::new(&lattice, nt, dt);
    let (g, s) = run.solve(&mut born);
    let sb = series(&run, &g, &s, &|t, k, spin| {
        born.sigma_at(t, k, spin).clone()
    });
    let mut gw = KPointGW::new(&lattice, nt, dt);
    let (g, s) = run.solve(&mut gw);
    let sg = series(&run, &g, &s, &|t, k, spin| gw.sigma_at(t, k, spin).clone());
    let (norm, base) = (sb.n[0], 0);
    let (dn_b, de_b) = (drift(&sb.n, base, norm), drift(&sb.etot, base, norm));
    let (dn_g, de_g) = (drift(&sg.n, base, norm), drift(&sg.etot, base, norm));
    eprintln!("R6: 2B |dN|/N {dn_b:.3e} |dE|/N {de_b:.3e}; GW |dN|/N {dn_g:.3e} |dE|/N {de_g:.3e}");
    // measured: quick (order 2) 3.0e-4 and 6.3e-4, release (order 4) 6.4e-6 and 3.3e-5
    let (tol_n, tol_e) = if is_release() {
        (1e-4, 3e-4)
    } else {
        (2e-3, 3e-3)
    };
    for (name, dn, de) in [("2B", dn_b, de_b), ("GW", dn_g, de_g)] {
        assert!(dn <= tol_n, "{name}: |dN|/N {dn:.3e}");
        assert!(de <= tol_e, "{name}: |dE|/N {de:.3e}");
    }
}

/// The directory of the approximation-error tables.
const ERROR_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/p9"
);

/// Case R7: the ring of `N = 4`, `mu = 1`, `U` in
/// `{0.5, 1, 2}`, no drive: the density per site and spin and the
/// double occupancy of HF, 2B and GW against the exact diagonalization,
/// written to `docs/acceptance/approximation-error/p9/` by the quick
/// profile (`U = 3` lies beyond the RPA pole of the half-filled ring
/// and the GW Matsubara loop does not converge there). The largest errors
/// of the table are asserted at 1.5 times the documented values
/// (`docs/acceptance/p9-cases.md`, section 2: the Hartree-Fock theory at
/// `U = 1` and `U = 2`, the same values in both profiles).
#[test]
fn r7_approximation_error_table() {
    let mut rows = Vec::new();
    for u in [0.5, 1.0, 2.0] {
        let lattice = ring(4, -1.0, Coupling::constant(u), 1.0);
        let run = LatticeRun::new(&lattice, 2, 0.5);
        let (nt, dt, sites) = (
            run.contour.nt,
            run.contour.tmax() / run.contour.nt as f64,
            lattice.n_sites() as f64,
        );
        let mut hf = KPointHartreeFock::new(&lattice, nt);
        let (g, s) = run.solve(&mut hf);
        let sh = series(&run, &g, &s, &|t, k, spin| hf.sigma_at(t, k, spin).clone());
        let (n_hf, d_hf) = (sh.n[0] / sites, sh.epot[0] / (u * sites));
        let mut born = KPointSecondBorn::new(&lattice, nt, dt);
        let (g, s) = run.solve(&mut born);
        let sb = series(&run, &g, &s, &|t, k, spin| {
            born.sigma_at(t, k, spin).clone()
        });
        let (n_2b, d_2b) = (sb.n[0] / sites, sb.epot[0] / (u * sites));
        let mut gw = KPointGW::new(&lattice, nt, dt);
        let (g, s) = run.solve(&mut gw);
        let sg = series(&run, &g, &s, &|t, k, spin| gw.sigma_at(t, k, spin).clone());
        let (n_gw, d_gw) = (sg.n[0] / sites, sg.epot[0] / (u * sites));
        let ed = ed_ring(4, -1.0, u, 1.0);
        let state = ThermalState::new(&ed, run.contour.beta);
        let rho = state.density_matrix(&ed);
        let n_ed = (0..4)
            .map(|i| rho[8 * (2 * i) + 2 * i] + rho[8 * (2 * i + 1) + 2 * i + 1])
            .sum::<f64>()
            / 4.0;
        let d_ed = (0..4).map(|i| state.double_occupancy(&ed, i)).sum::<f64>() / 4.0;
        rows.push(vec![u, n_hf, n_2b, n_gw, n_ed, d_hf, d_2b, d_gw, d_ed]);
    }
    for row in &rows {
        eprintln!(
            "R7: U = {}: n HF {:.6} 2B {:.6} GW {:.6} ED {:.6}; d HF {:.6} 2B {:.6} GW {:.6} ED {:.6}",
            row[0], row[1], row[2], row[3], row[4], row[5], row[6], row[7], row[8]
        );
    }
    // the largest errors of the table against the exact diagonalization
    let mut worst = [0.0f64; 2];
    for r in &rows {
        for c in 1..4 {
            worst[0] = worst[0].max((r[c] - r[4]).abs());
        }
        for c in 5..8 {
            worst[1] = worst[1].max((r[c] - r[8]).abs());
        }
    }
    eprintln!(
        "R7: worst |n_approx - n_exact| {:.4e}, worst |d_approx - d_exact| {:.4e}",
        worst[0], worst[1]
    );
    // the documented values: `0.0324` (the density, HF at `U = 1`) and
    // `0.1123` (the double occupancy, HF at `U = 2`)
    assert!(worst[0] <= 1.5 * 0.0324, "density: {:.4e}", worst[0]);
    assert!(
        worst[1] <= 1.5 * 0.1123,
        "double occupancy: {:.4e}",
        worst[1]
    );
    if !is_release() {
        let path = PathBuf::from(ERROR_DIR).join("ring-4-equilibrium.txt");
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        write_table(
            &path,
            &[
                "U", "n_hf", "n_2b", "n_gw", "n_ed", "d_hf", "d_2b", "d_gw", "d_ed",
            ],
            &rows,
        )
        .unwrap();
    }
}

/// The golden run: the ring of `N = 4` on the quench `U: 0 -> 2`, 2B, the
/// solver order 4 on the grid of the active test profile; the run, `G`,
/// `Sigma` and the series.
fn golden_run() -> (LatticeRun, GreenSet, GreenSet, Series, KPointSecondBorn) {
    let lattice = ring(4, -1.0, quench_u(), 1.0);
    let run = LatticeRun::new(&lattice, 4, 0.5);
    let mut born = KPointSecondBorn::new(&lattice, run.contour.nt, HSTEP);
    let (g, s) = run.solve(&mut born);
    let ser = series(&run, &g, &s, &|t, k, spin| {
        born.sigma_at(t, k, spin).clone()
    });
    (run, g, s, ser, born)
}

/// The golden rows: `t`, `N`, `E_kin`, `E_pot`, `E_tot`, `Re G^R_{k = 0}(t, 0)`
/// and `Im G^<_{k = 0}(t, t)`.
fn golden_rows(run: &LatticeRun, g: &GreenSet, s: &Series) -> Vec<Vec<f64>> {
    let gb = g.get(KPointIdx(0), 0);
    let mut rows = Vec::new();
    for tstp in 0..=run.contour.nt {
        let gret = gb.ret.block(gb.ret.idx(tstp, 0))[0].re;
        let gless = gb.less.block(gb.less.idx(tstp, tstp))[0].im;
        let k = tstp as usize;
        rows.push(vec![
            tstp as f64 * HSTEP,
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

/// Case R8: the golden standard of the active test profile, the four-site
/// ring quench with the second Born approximation, is reproduced.
#[test]
fn r8_golden_2b_ring_quench() {
    let (run, g, _, ser, _) = golden_run();
    let rows = golden_rows(&run, &g, &ser);
    let text = fs::read_to_string(golden_path("p9-2b-ring-quench"))
        .expect("the golden standard is missing: run write_golden_2b_ring_quench");
    let expected: Vec<Vec<f64>> = text
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), expected.len());
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!("R8: golden standard reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the active test profile (ignored; the file is
/// updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_2b_ring_quench() {
    let (run, g, _, ser, _) = golden_run();
    let path = golden_path("p9-2b-ring-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_k0", "gless_k0"],
        &golden_rows(&run, &g, &ser),
    )
    .unwrap();
}

/// Case R9: the selected components of the golden run written and read
/// back: the block of a `(k, spin)` in the text format of the library
/// round-trips exactly, and the element tables carry exactly the
/// elements of the run.
#[test]
fn r9_selected_components_round_trip() {
    let (run, g, _, _, _) = golden_run();
    let (nt, dt, dtau) = (
        run.contour.nt,
        run.contour.tmax() / run.contour.nt as f64,
        run.contour.beta / run.contour.ntau as f64,
    );
    let dir = std::env::temp_dir().join(format!("feynman-lattice-r9-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let path = dir.join("g_k1_s0.dat");
    write_block(&g, 1, 0, &path).unwrap();
    let back = read_block(&path).unwrap();
    assert_eq!(back.to_string(), g.get(KPointIdx(1), 0).to_string());
    let element = Element::new(&g, 0, 1, 0, 0, dt, dtau);
    element.write(&dir.join("element")).unwrap();
    let text = fs::read_to_string(dir.join("element_ret.dat")).unwrap();
    let rows: Vec<Vec<f64>> = text
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), (nt as usize + 1) * (nt as usize + 2) / 2);
    let gb = g.get(KPointIdx(0), 1);
    for t in 0..=nt as usize {
        for m in 0..=t {
            let z = gb.ret.block(gb.ret.idx(t as i64, m as i64))[0];
            let row = &rows[t * (t + 1) / 2 + m];
            assert_eq!(
                (row[0], row[1], row[2], row[3]),
                (t as f64 * dt, m as f64 * dt, z.re, z.im)
            );
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The ring of `n` sites with the on-site energies `eps`, the on-site
/// `u` and the chemical potential `mu` as given couplings (they may be
/// driven).
fn ring_with(n: usize, eps: Vec<Coupling>, u: Coupling, mu: Coupling) -> Lattice {
    Lattice::new(
        vec![n],
        vec![vec![1.0]],
        vec![vec![0.0]],
        1,
        eps,
        vec![Term {
            a: 0,
            b: 0,
            r: vec![1],
            c: Coupling::constant(-1.0),
        }],
        vec![u],
        vec![],
        mu,
    )
    .unwrap()
}

/// Case R14: a `mu(t)` drive is the diagonal shift of `h_k`; the physics
/// is unchanged by it (`[N, H_phys] = 0`), under Hartree-Fock as well.
#[test]
fn r14_mu_shift_is_diagonal_and_physical() {
    let u = Coupling::constant(2.0);
    // (i) mu: 1 -> 1.3 at t = 0 under Hartree-Fock
    let driven = ring_with(
        4,
        vec![Coupling::constant(0.0)],
        u,
        Coupling::driven(1.0, 1.3, Drive::step(0.0)),
    );
    // (ii) the same shift moved into the on-site energies, fixed mu: the
    // same discrete equation
    let shifted = ring_with(
        4,
        vec![Coupling::driven(0.0, -0.3, Drive::step(0.0))],
        u,
        Coupling::constant(1.0),
    );
    // (iii) no mu drive: the occupations agree with (i)
    let plain = ring_with(4, vec![Coupling::constant(0.0)], u, Coupling::constant(1.0));
    for order in [2, 4] {
        let (r1, r2, r3) = (
            LatticeRun::new(&driven, order, 1.0),
            LatticeRun::new(&shifted, order, 1.0),
            LatticeRun::new(&plain, order, 1.0),
        );
        let (g1, _) = r1.solve(&mut KPointHartreeFock::new(&driven, r1.contour.nt));
        let (g2, _) = r2.solve(&mut KPointHartreeFock::new(&shifted, r2.contour.nt));
        let (g3, _) = r3.solve(&mut KPointHartreeFock::new(&plain, r3.contour.nt));
        let (nk, nt) = (r1.lattice.nk(), r1.contour.nt);
        let mut diff = 0.0f64;
        let mut worst = 0.0f64;
        for k in 0..nk {
            for spin in 0..SPIN {
                let (a, b, c) = (
                    g1.get(KPointIdx(k), spin),
                    g2.get(KPointIdx(k), spin),
                    g3.get(KPointIdx(k), spin),
                );
                diff = diff.max(max_abs_difference(a, b));
                for tstp in 0..=nt {
                    let (x, y) = (
                        density_matrix(a, tstp).get(0, 0).re,
                        density_matrix(c, tstp).get(0, 0).re,
                    );
                    worst = worst.max((x - y).abs());
                }
            }
        }
        eprintln!(
            "R14: order {order}, (i) vs (ii) {diff:.3e}, (i) vs (iii) occupation drift {worst:.3e}"
        );
        // measured (order 2 / order 4): quick 5.2e-4 / 3.6e-6, release
        // 1.3e-3 / 1.2e-5; the step at t = 0 costs one order
        let tol = match (is_release(), order) {
            (false, 2) => 2e-3,
            (false, _) => 2e-5,
            (true, 2) => 5e-3,
            _ => 5e-5,
        };
        assert!(diff <= 1e-12, "order {order}, (i) vs (ii): {diff:.3e}");
        assert!(
            worst <= tol,
            "order {order}, (i) vs (iii): occupation drift {worst:.3e}"
        );
    }
}

/// Case R10: the rings `N = 2, 3, 4`, the quench `U: 0 -> 2` at
/// `mu = 1`, order 2, a short grid; TPP and TPH: `G` and `Sigma` of the
/// k-space run against the real-space cluster run of the same
/// approximation, component by component after the Fourier transform
/// (`docs/theory/kpoint_ladder.md`, section 4).
#[test]
fn r10_ladders_match_the_real_space_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    for n in [2, 3, 4] {
        let lattice = ring(n, -1.0, quench_u(), 1.0);
        let cluster = ring_cluster(n, -1.0, quench_u(), 1.0);
        let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, &cluster, 0.5);
        let (gp, sp) = run.solve(&mut KPointTPP::new(&lattice, nt, hstep));
        let (cp, csp) = crun.solve(&mut TMatrixPP::new(&cluster, nt, hstep));
        let (gh, sh) = run.solve(&mut KPointTPH::new(&lattice, nt, hstep));
        let (ch, csh) = crun.solve(&mut TMatrixPH::new(&cluster, nt, hstep));
        for (name, gk, sk, gc, sc) in [("tpp", &gp, &sp, &cp, &csp), ("tph", &gh, &sh, &ch, &csh)] {
            let dg = dense_difference(&fourier_to_cluster(&run, gk), single(gc));
            let ds = dense_difference(&fourier_to_cluster(&run, sk), single(sc));
            eprintln!("R10: N = {n} {name}: G {dg:.3e}, Sigma {ds:.3e}");
            assert!(
                dg <= 1e-10 && ds <= 1e-10,
                "N = {n} {name}: G {dg:.3e}, Sigma {ds:.3e}"
            );
        }
    }
}

/// Case R11: conservation after the quench of `U: 1 -> 2` on the ring of
/// `N = 4` with TPP and TPH, on a grid of `10` steps (the quick profile
/// order 2, the release profile order 4): `N` and `E_tot` are conserved.
#[test]
fn r11_conservation_after_the_quench() {
    let u = Coupling::driven(1.0, 2.0, Drive::step(0.0));
    let lattice = ring(4, -1.0, u, 1.0);
    let order = if is_release() { 4 } else { 2 };
    let run = LatticeRun::with_grid(&lattice, order, 0.5, 10, 24, 5.0, HSTEP);
    let (nt, dt) = (run.contour.nt, HSTEP);
    let mut tpp = KPointTPP::new(&lattice, nt, dt);
    let (g, s) = run.solve(&mut tpp);
    let sp = series(&run, &g, &s, &|t, k, spin| tpp.sigma_at(t, k, spin).clone());
    let mut tph = KPointTPH::new(&lattice, nt, dt);
    let (g, s) = run.solve(&mut tph);
    let sh = series(&run, &g, &s, &|t, k, spin| tph.sigma_at(t, k, spin).clone());
    let (norm, base) = (sp.n[0], 0);
    let (dn_p, de_p) = (drift(&sp.n, base, norm), drift(&sp.etot, base, norm));
    let (dn_h, de_h) = (drift(&sh.n, base, norm), drift(&sh.etot, base, norm));
    eprintln!(
        "R11: TPP |dN|/N {dn_p:.3e} |dE|/N {de_p:.3e}; TPH |dN|/N {dn_h:.3e} |dE|/N {de_h:.3e}"
    );
    let (tol_n, tol_e) = if is_release() {
        (1e-4, 3e-4)
    } else {
        (2e-3, 3e-3)
    };
    for (name, dn, de) in [("TPP", dn_p, de_p), ("TPH", dn_h, de_h)] {
        assert!(dn <= tol_n, "{name}: |dN|/N {dn:.3e}");
        assert!(de <= tol_e, "{name}: |dE|/N {de:.3e}");
    }
}

/// Case R12: the weak-coupling coefficient of the ladders in momentum
/// space at a fixed input: on the ring of `N = 4` at `mu = 1` (the
/// solver order 1, two steps), with the free Green's function as the
/// input, the Matsubara component of `Sigma` of a ladder minus the one
/// of the second Born starts at the order `U^3` (`U^2` is the second
/// Born, `U^4` vanishes for the spin-symmetric input), so halving `U`
/// divides it by `8`.
#[test]
fn r12_ladders_start_at_the_third_order() {
    let (nt, ntau, hstep) = (2, 32, 0.05);
    let free = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let run0 = LatticeRun::with_grid(&free, 1, 0.5, nt, ntau, 5.0, hstep);
    let (g0, _) = run0.solve(&mut KPointHartreeFock::new(&free, nt));
    let difference = |u: f64, tpp: bool| {
        let lattice = ring(4, -1.0, Coupling::constant(u), 1.0);
        let run = LatticeRun::with_grid(&lattice, 1, 0.5, nt, ntau, 5.0, hstep);
        let layout = SpinLayout::Diagonal { n_orb: 1 };
        let mut h_eff = HamiltonianSet::new(&run.contour, layout, lattice.nk(), Complex::ZERO);
        let mut born = KPointSecondBorn::new(&lattice, nt, hstep);
        let (mut sb, mut st) = (run.greens(), run.greens());
        born.matsubara(&run.ctx(), &g0, &mut sb, &mut h_eff)
            .unwrap();
        if tpp {
            KPointTPP::new(&lattice, nt, hstep)
                .matsubara(&run.ctx(), &g0, &mut st, &mut h_eff)
                .unwrap();
        } else {
            KPointTPH::new(&lattice, nt, hstep)
                .matsubara(&run.ctx(), &g0, &mut st, &mut h_eff)
                .unwrap();
        }
        let mut worst = 0.0f64;
        for k in 0..lattice.nk() {
            for spin in 0..SPIN {
                worst = worst.max(max_abs_difference(
                    st.get(KPointIdx(k), spin),
                    sb.get(KPointIdx(k), spin),
                ));
            }
        }
        worst
    };
    for (name, tpp) in [("TPP", true), ("TPH", false)] {
        let (d1, d2) = (difference(0.2, tpp), difference(0.1, tpp));
        let ratio = d2 / d1;
        eprintln!("R12: {name}: dSigma(0.2) {d1:.6e}, dSigma(0.1) {d2:.6e}, ratio {ratio:.4}");
        assert!(
            (0.10..=0.14).contains(&ratio),
            "{name}: the ratio {ratio:.4} is not 1 / 8"
        );
    }
}

/// The TPP golden run: the ring of `N = 4` on the quench `U: 0 -> 2`,
/// TPP, the solver order 4 on the grid of the active test profile.
fn golden_tpp() -> (LatticeRun, GreenSet, Series) {
    let lattice = ring(4, -1.0, quench_u(), 1.0);
    let run = LatticeRun::new(&lattice, 4, 0.5);
    let mut tpp = KPointTPP::new(&lattice, run.contour.nt, HSTEP);
    let (g, s) = run.solve(&mut tpp);
    let ser = series(&run, &g, &s, &|t, k, spin| tpp.sigma_at(t, k, spin).clone());
    (run, g, ser)
}

/// Case R13: the golden standard of the active test profile, the four-site
/// ring quench with TPP, is reproduced.
#[test]
fn r13_golden_tpp_ring_quench() {
    let (run, g, ser) = golden_tpp();
    let rows = golden_rows(&run, &g, &ser);
    let text = fs::read_to_string(golden_path("p11-tpp-ring-quench"))
        .expect("the golden standard is missing: run write_golden_tpp_ring_quench");
    let expected: Vec<Vec<f64>> = text
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), expected.len());
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!("R13: golden standard reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the TPP golden standard of the active test profile (ignored; the
/// file is updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_tpp_ring_quench() {
    let (run, g, ser) = golden_tpp();
    let path = golden_path("p11-tpp-ring-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_k0", "gless_k0"],
        &golden_rows(&run, &g, &ser),
    )
    .unwrap();
}

/// The directory of the approximation-error tables of the ladders.
const ERROR_DIR_LADDER: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/p11"
);

/// Case R15: the ring of `N = 4` at `mu = 1` with TPP and TPH
/// against the exact diagonalization: the quench `U: 0 -> 2` in time (the
/// density per site and the double occupancy per site against the exact
/// real-time evolution) and the equilibrium densities and double
/// occupancies as functions of `U`. The grid is fixed (the quick grid,
/// solver order 4) so that the tables do not depend on the active
/// profile; written to `docs/acceptance/approximation-error/p11/`. The
/// largest errors are asserted at 1.5 times the documented values
/// (`docs/acceptance/p11-cases.md`, case R15 and its equilibrium table).
#[test]
fn r15_ladder_approximation_error_tables() {
    let (nt, ntau, beta, hstep) = (20, 24, 5.0, 0.05);
    let dir = PathBuf::from(ERROR_DIR_LADDER);
    fs::create_dir_all(&dir).unwrap();
    let mut worst = 0.0f64;

    // the quench U: 0 -> 2 against the exact real-time evolution
    let lattice = ring(4, -1.0, quench_u(), 1.0);
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, nt, ntau, beta, hstep);
    let model1 = ed_ring(4, -1.0, 2.0, 1.0);
    let evolution = RealTimeEvolution::new(&ed_ring(4, -1.0, 0.0, 1.0), &model1, beta);
    let mut tpp = KPointTPP::new(&lattice, nt, hstep);
    let (g, s) = run.solve(&mut tpp);
    let sp = series(&run, &g, &s, &|t, k, spin| tpp.sigma_at(t, k, spin).clone());
    let mut tph = KPointTPH::new(&lattice, nt, hstep);
    let (g, s) = run.solve(&mut tph);
    let sh = series(&run, &g, &s, &|t, k, spin| tph.sigma_at(t, k, spin).clone());
    let mut text =
        String::from("# t approximation observable approximation reference difference\n");
    for (name, ser) in [("tpp", &sp), ("tph", &sh)] {
        for tstp in 0..=nt {
            let t = tstp as f64 * hstep;
            // E_pot = U sum_i <n_iup n_idown> after the step: d per site
            let n = ser.n[tstp as usize];
            let d = ser.epot[tstp as usize] / 2.0;
            let n_ref = evolution.density(&model1, 0, 0, t) + evolution.density(&model1, 0, 1, t);
            let d_ref = evolution.double_occupancy(&model1, 0, t);
            for (observable, x, y) in [("n", n, n_ref), ("d", d, d_ref)] {
                text.push_str(&format!(
                    "{t} {name} {observable} {} {} {}\n",
                    fmt_g17(x),
                    fmt_g17(y),
                    fmt_g17(x - y)
                ));
            }
            worst = worst.max((n - n_ref).abs());
        }
    }
    fs::write(dir.join("ring-4-quench.txt"), text).unwrap();

    // the equilibrium ring as a function of U against the exact thermal state
    let solve = |lattice: &Lattice, pp: bool| {
        let run = LatticeRun::with_grid(lattice, 4, 0.5, 4, 24, beta, hstep);
        if pp {
            let mut tpp = KPointTPP::new(lattice, 4, hstep);
            let (g, s) = run.solve(&mut tpp);
            series(&run, &g, &s, &|t, k, spin| tpp.sigma_at(t, k, spin).clone())
        } else {
            let mut tph = KPointTPH::new(lattice, 4, hstep);
            let (g, s) = run.solve(&mut tph);
            series(&run, &g, &s, &|t, k, spin| tph.sigma_at(t, k, spin).clone())
        }
    };
    let mut text =
        String::from("# U approximation observable approximation reference difference\n");
    let mut worst_eq = [0.0f64; 2];
    for u in [0.5, 1.0, 2.0, 3.0] {
        let lattice = ring(4, -1.0, Coupling::constant(u), 1.0);
        let ed = ed_ring(4, -1.0, u, 1.0);
        let state = ThermalState::new(&ed, beta);
        let rho = state.density_matrix(&ed);
        let n_ed = (0..4)
            .map(|i| rho[8 * (2 * i) + 2 * i] + rho[8 * (2 * i + 1) + 2 * i + 1])
            .sum::<f64>()
            / 4.0;
        let d_ed = (0..4).map(|i| state.double_occupancy(&ed, i)).sum::<f64>() / 4.0;
        for (name, pp) in [("tpp", true), ("tph", false)] {
            let s = solve(&lattice, pp);
            worst_eq[0] = worst_eq[0].max((s.n[0] - n_ed).abs());
            worst_eq[1] = worst_eq[1].max((s.epot[0] / u - d_ed).abs());
            for (observable, x, y) in [("n", s.n[0], n_ed), ("d", s.epot[0] / u, d_ed)] {
                text.push_str(&format!(
                    "{u} {name} {observable} {} {} {}\n",
                    fmt_g17(x),
                    fmt_g17(y),
                    fmt_g17(x - y)
                ));
            }
        }
    }
    fs::write(dir.join("ring-4-equilibrium.txt"), text).unwrap();
    eprintln!("R15: worst |n_approx - n_exact| over the quench {worst:.3e}");
    eprintln!(
        "R15: equilibrium ring: worst |n_approx - n_exact| {:.4e}",
        worst_eq[0]
    );
    eprintln!(
        "R15: equilibrium ring: worst |d_approx - d_exact| {:.4e}",
        worst_eq[1]
    );
    // the documented values: the density of the quench (`2.9e-5`, TPP), the
    // density (`0.1087`, TPP at `U = 3`) and the double occupancy (`0.0585`,
    // TPH at `U = 3`) of the equilibrium table; the grid is fixed, so the
    // thresholds hold in both profiles
    assert!(worst <= 1.5 * 2.9e-5, "density of the quench: {worst:.3e}");
    assert!(
        worst_eq[0] <= 1.5 * 0.1087,
        "density of the equilibrium ring: {:.4e}",
        worst_eq[0]
    );
    assert!(
        worst_eq[1] <= 1.5 * 0.0585,
        "double occupancy of the equilibrium ring: {:.4e}",
        worst_eq[1]
    );
}

/// The largest difference between the `2 x 2` blocks of `two` (two
/// site-orbitals on one site) and the scalar blocks of the two
/// single-orbital runs `one`: the diagonal elements against the blocks
/// and the off-diagonal elements against zero, in every component.
fn two_orbital_difference(two: &GreenSet, one: &[&GreenSet; 2]) -> f64 {
    let mut worst = 0.0f64;
    for spin in 0..SPIN {
        let tb = two.get(KPointIdx(0), spin);
        let ob = |i: usize| one[i].get(KPointIdx(0), spin);
        let parts = [
            (tb.mat.raw(), ob(0).mat.raw(), ob(1).mat.raw()),
            (tb.ret.raw(), ob(0).ret.raw(), ob(1).ret.raw()),
            (tb.less.raw(), ob(0).less.raw(), ob(1).less.raw()),
            (tb.lmix.raw(), ob(0).lmix.raw(), ob(1).lmix.raw()),
        ];
        for (t, x, y) in parts {
            assert_eq!(t.len(), 4 * x.len());
            for (t, (x, y)) in t.as_chunks::<4>().0.iter().zip(x.iter().zip(y)) {
                worst = worst
                    .max((t[0] - *x).abs())
                    .max((t[3] - *y).abs())
                    .max(t[1].abs())
                    .max(t[2].abs());
            }
        }
    }
    worst
}

/// Case R16: one site with two decoupled orbitals (the bands `-0.3` and
/// `0.4`, the hoppings `-0.5` and `-0.3` of the ring of `N = 4`, `U`
/// quenched `0 -> 2` on each orbital) against two single-orbital
/// lattices: `G` and `Sigma` of HF, 2B and GW of the two-orbital lattice
/// are block-diagonal with the blocks of the single-orbital runs. The
/// cell-periodic phases are built by site; with one matrix per basis
/// position only HF ran, 2B and GW read past it.
#[test]
fn r16_two_orbitals_on_one_site_equal_two_single_orbital_sites() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let (u, mu) = (quench_u(), Coupling::constant(0.5));
    let c = Coupling::constant;
    let two = Lattice::new(
        vec![4],
        vec![vec![1.0]],
        vec![vec![0.0]],
        2,
        vec![c(-0.3), c(0.4)],
        vec![
            Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: c(-0.5),
            },
            Term {
                a: 1,
                b: 1,
                r: vec![1],
                c: c(-0.3),
            },
        ],
        vec![u; 2],
        vec![],
        mu,
    )
    .unwrap();
    let single = [(-0.3, -0.5), (0.4, -0.3)].map(|(eps, t)| {
        Lattice::new(
            vec![4],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![c(eps)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: c(t),
            }],
            vec![u],
            vec![],
            mu,
        )
        .unwrap()
    });
    let runs = single
        .each_ref()
        .map(|l| LatticeRun::with_grid(l, 2, 0.5, nt, ntau, beta, hstep));
    let run = LatticeRun::with_grid(&two, 2, 0.5, nt, ntau, beta, hstep);
    let compare = |name: &str,
                   (gt, st): (&GreenSet, &GreenSet),
                   (g1, s1): (&GreenSet, &GreenSet),
                   (g2, s2): (&GreenSet, &GreenSet)| {
        let (dg, ds) = (
            two_orbital_difference(gt, &[g1, g2]),
            two_orbital_difference(st, &[s1, s2]),
        );
        eprintln!("R16: {name}: G {dg:.3e}, Sigma {ds:.3e}");
        assert!(
            dg <= 1e-12 && ds <= 1e-12,
            "{name}: G {dg:.3e}, Sigma {ds:.3e}"
        );
    };
    let (gt, st) = run.solve(&mut KPointHartreeFock::new(&two, nt));
    let (g1, s1) = runs[0].solve(&mut KPointHartreeFock::new(&single[0], nt));
    let (g2, s2) = runs[1].solve(&mut KPointHartreeFock::new(&single[1], nt));
    compare("hf", (&gt, &st), (&g1, &s1), (&g2, &s2));
    let (gt, st) = run.solve(&mut KPointSecondBorn::new(&two, nt, hstep));
    let (g1, s1) = runs[0].solve(&mut KPointSecondBorn::new(&single[0], nt, hstep));
    let (g2, s2) = runs[1].solve(&mut KPointSecondBorn::new(&single[1], nt, hstep));
    compare("2b", (&gt, &st), (&g1, &s1), (&g2, &s2));
    let (gt, st) = run.solve(&mut KPointGW::new(&two, nt, hstep));
    let (g1, s1) = runs[0].solve(&mut KPointGW::new(&single[0], nt, hstep));
    let (g2, s2) = runs[1].solve(&mut KPointGW::new(&single[1], nt, hstep));
    compare("gw", (&gt, &st), (&g1, &s1), (&g2, &s2));
}
