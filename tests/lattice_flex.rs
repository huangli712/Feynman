//
// Project : QuYuan (曲院)
// File    : tests/lattice_flex.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the FLEX approximation of the lattice
//

//! The acceptance cases of the FLEX approximation of the lattice in
//! momentum space (`src/sigma/kpoint_flex.rs`, `docs/theory/flex.md`,
//! section 8): F1 the k-space FLEX against the real-space cluster FLEX
//! after the Fourier transform on the rings, F2 the free solution at
//! `U = 0`, F3 the conservation after a quench, F4 the golden standard of
//! the quick profile `tests/golden/v3-lattice-flex-ring-quench.txt`,
//! written by `write_golden_lattice_flex_ring_quench` (ignored).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::PathBuf;

use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use feynman::ed::{HubbardModel, ThermalState};
use feynman::greens::{GreenSet, KPointIdx, SPIN};
use feynman::model::{Coupling, Drive};
use feynman::observables::drift;
use feynman::output::write_table;
use feynman::sigma::{Flex, KPointFlex, SelfEnergy};

use util::{EnergySeries, HSTEP, K, LatticeRun, ZeroSelfEnergy};

use util::{
    cluster_run, dense_difference, energy_series, fourier_to_cluster, is_release,
    max_abs_difference, ring, ring_cluster,
};

/// The quench `U: 0 -> 2` at `t = 0`.
fn quench_u() -> Coupling {
    Coupling::driven(0.0, 2.0, Drive::step(0.0))
}

/// The dense block of a cluster run.
fn single(g: &GreenSet) -> &ContourGreen {
    g.get(K, 0)
}

/// Case F1: the rings `N = 2, 3, 4`, the quench `U: 0 -> 2` at `mu = 1`,
/// order 2, a short grid: `G` and `Sigma` of the k-space FLEX against the
/// real-space cluster FLEX, component by component after the Fourier
/// transform (`docs/theory/flex.md`, section 8).
#[test]
fn f1_rings_match_the_cluster() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    for n in [2, 3, 4] {
        let lattice = ring(n, -1.0, quench_u(), 1.0);
        let cluster = ring_cluster(n, -1.0, quench_u(), 1.0);
        let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
        let crun = cluster_run(&run, &cluster, 0.5);
        let (gk, sk) = run.solve(&mut KPointFlex::new(&lattice, nt, hstep));
        let (gc, sc) = crun.solve(&mut Flex::new(&cluster, nt, hstep));
        let dg = dense_difference(&fourier_to_cluster(&run, &gk), single(&gc));
        let ds = dense_difference(&fourier_to_cluster(&run, &sk), single(&sc));
        eprintln!("F1: N = {n}: G {dg:.3e}, Sigma {ds:.3e}");
        assert!(
            dg <= 1e-10 && ds <= 1e-10,
            "N = {n}: G {dg:.3e}, Sigma {ds:.3e}"
        );
    }
}

/// Case F2: at `U = 0` FLEX returns the free solution: the run equals the
/// one with a vanishing self-energy exactly, and the Matsubara Green's
/// function and density matrix of the real-space sites of the ring agree
/// with the exact diagonalization (R2 of `tests/lattice.rs`).
#[test]
fn f2_zero_coupling_returns_the_free_solution() {
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let order = if is_release() { 4 } else { 2 };
    let run = LatticeRun::new(&lattice, order, 0.5);
    let dt = run.contour.tmax() / run.contour.nt as f64;
    let (g, _) = run.solve(&mut KPointFlex::new(&lattice, run.contour.nt, dt));
    let (g_free, _) = run.solve(&mut ZeroSelfEnergy);
    let mut diff = 0.0f64;
    for k in 0..lattice.nk() {
        for spin in 0..SPIN {
            diff = diff.max(max_abs_difference(
                g.get(KPointIdx(k), spin),
                g_free.get(KPointIdx(k), spin),
            ));
        }
    }
    eprintln!("F2: FLEX at U = 0 vs free {diff:.3e}");
    assert!(diff <= 1e-15, "FLEX at U = 0 vs free: {diff:.3e}");
    let ed = HubbardModel::new(
        4,
        vec![0.0; 4],
        vec![(0, 1, -1.0), (1, 2, -1.0), (2, 3, -1.0), (0, 3, -1.0)],
        vec![0.0; 4],
        1.0,
    );
    let state = ThermalState::new(&ed, run.contour.beta);
    let dense = fourier_to_cluster(&run, &g);
    let (d, ntau, beta) = (8, run.contour.ntau, run.contour.beta);
    let (mut worst_g, mut worst_rho) = (0.0f64, 0.0f64);
    for m in 0..=ntau {
        let tau = m as f64 * beta / ntau as f64;
        for a in 0..d {
            for b in 0..d {
                let x = dense.mat.block(m as usize)[a * d + b].re;
                worst_g = worst_g.max((x - state.green(&ed, a, b, tau)).abs());
            }
        }
    }
    let (rho, rho_ed) = (density_matrix(&dense, MATSUBARA), state.density_matrix(&ed));
    for a in 0..d {
        for b in 0..d {
            worst_rho = worst_rho.max((rho.get(a, b).re - rho_ed[a * d + b]).abs());
        }
    }
    eprintln!("F2: G^M vs ED {worst_g:.3e}, rho^M vs ED {worst_rho:.3e}");
    assert!(worst_g <= 1e-10, "G^M vs ED: {worst_g:.3e}");
    assert!(worst_rho <= 1e-10, "rho^M vs ED: {worst_rho:.3e}");
}

/// Case F3: conservation after the quench of `U: 1 -> 2` on the ring of
/// `N = 4` at `mu = 1`, on a grid of `10` steps (the quick profile order
/// 2, the release profile order 4): `N` and `E_tot` stay within the
/// absolute thresholds of R6 and R11 of `tests/lattice.rs`. The drift of
/// FLEX is not required to stay below the one of the second Born: it is
/// larger on the accepted fourth-order dimer
/// (`docs/acceptance/v2-flex.md`).
#[test]
fn f3_conservation_after_the_quench() {
    let u = Coupling::driven(1.0, 2.0, Drive::step(0.0));
    let lattice = ring(4, -1.0, u, 1.0);
    let order = if is_release() { 4 } else { 2 };
    let run = LatticeRun::with_grid(&lattice, order, 0.5, 10, 24, 5.0, HSTEP);
    let (nt, dt) = (run.contour.nt, HSTEP);
    let mut flex = KPointFlex::new(&lattice, nt, dt);
    let (g, s) = run.solve(&mut flex);
    let ser = energy_series(&run, &g, &s, &|t, k, spin| {
        flex.sigma_at(t, k, spin).clone()
    });
    let (norm, base) = (ser.n[0], 0);
    let (dn, de) = (drift(&ser.n, base, norm), drift(&ser.etot, base, norm));
    eprintln!("F3: FLEX |dN|/N {dn:.3e} |dE|/N {de:.3e}");
    let (tol_n, tol_e) = if is_release() {
        (1e-4, 3e-4)
    } else {
        (2e-3, 3e-3)
    };
    assert!(dn <= tol_n, "FLEX: |dN|/N {dn:.3e}");
    assert!(de <= tol_e, "FLEX: |dE|/N {de:.3e}");
}

/// The golden standard of the quick profile.
const GOLDEN: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/golden/v3-lattice-flex-ring-quench.txt"
);

/// The golden run: the ring of `N = 4` on the quench `U: 0 -> 2`, FLEX,
/// the solver order 4 on the quick grid; the run, `G`, `Sigma`, the
/// series and the approximation.
fn golden_run() -> (LatticeRun, GreenSet, GreenSet, EnergySeries, KPointFlex) {
    let lattice = ring(4, -1.0, quench_u(), 1.0);
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, 20, 24, 5.0, HSTEP);
    let mut flex = KPointFlex::new(&lattice, run.contour.nt, HSTEP);
    let (g, s) = run.solve(&mut flex);
    let ser = energy_series(&run, &g, &s, &|t, k, spin| {
        flex.sigma_at(t, k, spin).clone()
    });
    (run, g, s, ser, flex)
}

/// The golden rows: `t`, `N`, `E_kin`, `E_pot`, `E_tot`, `Re G^R_{k = 0}(t, 0)`
/// and `Im G^<_{k = 0}(t, t)`.
fn golden_rows(run: &LatticeRun, g: &GreenSet, s: &EnergySeries) -> Vec<Vec<f64>> {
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

/// Case F4: the golden standard of the quick profile, the four-site ring
/// quench with FLEX, is reproduced.
#[test]
fn f4_golden_flex_ring_quench() {
    let (run, g, _, ser, _) = golden_run();
    let rows = golden_rows(&run, &g, &ser);
    if is_release() {
        // the golden standard is a quick-profile number
        return;
    }
    let text = fs::read_to_string(GOLDEN)
        .expect("the golden standard is missing: run write_golden_lattice_flex_ring_quench");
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
    eprintln!("F4: golden standard reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the quick profile (ignored; the file is
/// updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_lattice_flex_ring_quench() {
    let (run, g, _, ser, _) = golden_run();
    let path = PathBuf::from(GOLDEN);
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "ekin", "epot", "etot", "gret_k0", "gless_k0"],
        &golden_rows(&run, &g, &ser),
    )
    .unwrap();
}
