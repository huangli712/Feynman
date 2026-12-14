//
// Project : QuYuan (曲院)
// File    : tests/holstein.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the lattice Holstein model
//

//! The acceptance cases of the lattice Holstein model in the Migdal
//! approximation (`docs/acceptance/p12-cases.md`): the conservation after
//! a ramp, the weak-coupling scaling, the free phonons, the stationarity,
//! the approximation-error curves against the exact diagonalization with
//! phonons (`ed/holstein.rs`), the limits of the Hubbard-Holstein
//! combination and its cross diagram of the order `U g^2` (H11 to H13,
//! `docs/theory/migdal.md`, section 4.1; on a cell of two sites against
//! the exact diagonalization, its limits and its conservation H14 to
//! H16, the two defects of the Migdal part on such a cell H17 and H18,
//! and the column of the second term of the cross self-energy and the
//! pairing of the electron line with the phonon mode on a lattice
//! without inversion symmetry H19 and H20), the dispersive modes, the
//! one-electron atom, the golden standard
//! `tests/golden/p12-migdal-ring-quench.txt` (and `-release.txt`), written by
//! `write_golden_migdal_ring_quench` (ignored), and the combination `2b+migdal`
//! with a non-local bond through its second Born part (H23), and the
//! combinations of V25 of the v5 plan with GW and the ladders (H27 to
//! H30, `docs/theory/migdal.md`, section 9).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::PathBuf;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::convolution::ConvWorkspace;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{ContourGreen, Sign};

use kadanoffbaym::convolution::{conv_mat, convolution_timestep};
use kadanoffbaym::observables::correlation_energy;
use kadanoffbaym::types::MATSUBARA;

use feynman::ed::{HolsteinModel, RealTimeEvolution, ThermalState};
use feynman::greens::{GreenSet, HamiltonianSet, KPointIdx, SPIN, SpinLayout};
use feynman::kernels::Pair;
use feynman::model::{Coupling, Drive, DriveShape, Holstein, Lattice, Pulse, Term};
use feynman::observables::{
    cell_particle_number, cell_spin, drift, interaction_energy, momentum_fluctuation_matsubara,
    phonon_energy, phonon_number, potential_energy,
};
use feynman::output::write_table;
use feynman::sigma::{
    KPointGW, KPointHartreeFock, KPointHubbardHolstein, KPointMigdal, KPointSecondBorn, KPointTPH,
    KPointTPP, SelfEnergy,
};

use feynman::kernels::{bubble1_step, bubble2_lines_step, clear_step};

use feynman::ed::{eigh_symmetric, thermal_values, values_at};

use crate::util::{Grid, HSTEP, LatticeRun, PhononSeries};

use crate::util::{
    fixed, fourier_to_cluster_general, golden_path, grid, holstein, is_release, max_abs_difference,
    phonon_scratch, phonon_series, ring, ring_with_bonds,
};

/// The solver order of the conservation cases: 2 in the quick profile,
/// 4 in the release profile.
fn profile_order() -> i64 {
    if is_release() { 4 } else { 2 }
}

/// The Matsubara intervals of the profile for a run of fixed real-time
/// steps.
fn profile_ntau() -> i64 {
    if is_release() { 64 } else { 24 }
}

/// The largest absolute element of a set.
fn set_norm(set: &GreenSet) -> f64 {
    set.iter()
        .map(|c| {
            [c.mat.raw(), c.ret.raw(), c.less.raw(), c.lmix.raw()]
                .iter()
                .flat_map(|x| x.iter())
                .map(|z| z.abs())
                .fold(0.0, f64::max)
        })
        .fold(0.0, f64::max)
}

/// The largest absolute element difference of two sets.
fn set_difference(a: &GreenSet, b: &GreenSet) -> f64 {
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| max_abs_difference(x, y))
        .fold(0.0, f64::max)
}

/// The phonon observables of the Matsubara slot per cell,
/// `(n, x, n_ph, E_ep, E_ph)`: the reference of the stationarity.
fn matsubara_values(
    run: &LatticeRun,
    g: &GreenSet,
    migdal: &KPointMigdal,
) -> (f64, f64, f64, f64, f64) {
    let model = migdal.model();
    let weight = model.weight();
    let omega: Vec<f64> = (0..model.nq()).map(|q| model.omega_initial(q)).collect();
    let mut scratch = phonon_scratch(run);
    let x2: Vec<f64> = (0..omega.len())
        .map(|q| migdal.fluctuation_at(MATSUBARA, q))
        .collect();
    let p2: Vec<f64> = (0..omega.len())
        .map(|q| {
            momentum_fluctuation_matsubara(
                migdal.phonon_at(q),
                omega[q],
                &run.integ,
                run.contour.beta,
                &mut scratch,
            )
        })
        .collect();
    let (n, x) = (
        cell_particle_number(MATSUBARA, &run.lattice, g),
        migdal.displacement_at(MATSUBARA).0,
    );
    let (sx2, sp2) = (
        x * x + weight * x2.iter().sum::<f64>(),
        weight * p2.iter().sum::<f64>(),
    );
    (
        n,
        x,
        phonon_number(sx2, sp2),
        interaction_energy(
            model.g_initial(0),
            x,
            n,
            migdal.interaction_correlation_at(MATSUBARA),
        ),
        phonon_energy(omega[0], x, 0.0, &omega, weight, &x2, &p2),
    )
}

/// The largest distance of a series from a reference value.
fn distance(v: &[f64], reference: f64) -> f64 {
    v.iter().map(|x| (x - reference).abs()).fold(0.0, f64::max)
}

/// The exact diagonalization of a Holstein ring of `n` sites: the
/// hopping of `ring_cluster`, the on-site `u`, the coupling `g` and the
/// frequency `omega` per site, the chemical potential `mu` and the
/// phonon truncation `m`.
#[allow(clippy::too_many_arguments)]
fn ed_ring(n: usize, t: f64, u: f64, g: f64, omega: f64, mu: f64, m: usize) -> HolsteinModel {
    let mut hopping = Vec::new();
    if n == 2 {
        hopping.push((0, 1, 2.0 * t));
    } else {
        for i in 0..n.saturating_sub(1) {
            hopping.push((i, i + 1, t));
        }
        if n > 2 {
            hopping.push((0, n - 1, t));
        }
    }
    HolsteinModel::new(
        n,
        vec![0.0; n],
        hopping,
        vec![u; n],
        mu,
        vec![g; n],
        vec![omega; n],
        m,
    )
}

/// The Migdal run of the Holstein ring of `n` sites on a grid: the run,
/// `G`, the series and the approximation.
#[allow(clippy::too_many_arguments)]
fn migdal_run(
    n: usize,
    t: f64,
    u: Coupling,
    mu: f64,
    g: Vec<Coupling>,
    omega: Vec<f64>,
    order: i64,
    nt: i64,
    ntau: i64,
    beta: f64,
) -> (LatticeRun, GreenSet, PhononSeries, KPointMigdal) {
    let lattice = ring(n, t, u, mu);
    let model = holstein(&lattice, g, omega);
    migdal_run_of(&model, order, nt, ntau, beta)
}

/// The Migdal run of the Holstein `model` on a grid: the run, `G`, the
/// series and the approximation.
fn migdal_run_of(
    model: &Holstein,
    order: i64,
    nt: i64,
    ntau: i64,
    beta: f64,
) -> (LatticeRun, GreenSet, PhononSeries, KPointMigdal) {
    let run = LatticeRun::with_grid(model.lattice(), order, 0.5, nt, ntau, beta, HSTEP);
    let mut migdal = KPointMigdal::new(model, nt, HSTEP);
    let (g, _) = run.solve(&mut migdal);
    let s = phonon_series(&run, &g, &migdal);
    (run, g, s, migdal)
}

/// Case H1: conservation after the sin² ramp `g: 0.1 -> 0.4` on
/// `[0, 0.5]` of the ring of `N = 4` at `mu = 1` (40 steps of `0.05`):
/// `N` and `E_0 + E_ep + E_ph` per cell stay at their values at the end
/// of the ramp.
#[test]
fn h1_conservation_after_the_ramp() {
    let g = Coupling::driven(0.1, 0.4, Drive::ramp(DriveShape::Sin2, 0.0, 0.5));
    let (_, _, s, _) = migdal_run(
        4,
        -1.0,
        Coupling::constant(0.0),
        1.0,
        vec![g; 4],
        vec![1.0; 4],
        profile_order(),
        40,
        profile_ntau(),
        5.0,
    );
    let etot: Vec<f64> = (0..s.n.len())
        .map(|k| s.e0[k] + s.e_ep[k] + s.e_ph[k])
        .collect();
    let (base, norm) = (10, s.n[10]);
    let (dn, de) = (drift(&s.n, base, norm), drift(&etot, base, norm));
    eprintln!("H1: |dN|/N {dn:.3e}, |dE|/N {de:.3e}");
    // measured: quick 3.745e-3 / 8.493e-3 (the solver order 2), release
    // 6.670e-5 / 1.490e-4 (the order 4)
    let (tol_n, tol_e) = if is_release() {
        (1.5e-4, 3.0e-4)
    } else {
        (8.0e-3, 2.0e-2)
    };
    assert!(dn <= tol_n, "|dN|/N {dn:.3e}");
    assert!(de <= tol_e, "|dE|/N {de:.3e}");
}

/// Case H2: the ring of `N = 4` at `mu = 1` with the free Green's
/// function as the input, `g` in `{0.1, 0.05}`: the Matsubara component
/// of `Sigma` and the field scale as `g^2`, the displacement as `g` (the
/// mean field at the fixed density).
#[test]
fn h2_weak_coupling_scales_as_g_squared() {
    let (nt, ntau, hstep) = (2, 32, 0.05);
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let run = LatticeRun::with_grid(&lattice, 1, 0.5, nt, ntau, 5.0, hstep);
    let (g0, _) = run.solve(&mut KPointHartreeFock::new(&lattice, nt));
    let evaluate = |gc: f64| {
        let model = holstein(&lattice, vec![Coupling::constant(gc); 4], vec![1.0; 4]);
        let mut migdal = KPointMigdal::new(&model, nt, hstep);
        let mut sigma = run.greens();
        let mut h_eff = HamiltonianSet::new(
            &run.contour,
            SpinLayout::Diagonal { n_orb: 1 },
            lattice.nk(),
            Complex::ZERO,
        );
        migdal
            .matsubara(&run.ctx(), &g0, &mut sigma, &mut h_eff)
            .unwrap();
        (
            set_norm(&sigma),
            migdal.displacement_at(MATSUBARA).0,
            migdal.field_at(MATSUBARA),
        )
    };
    let (big, small) = (evaluate(0.1), evaluate(0.05));
    let (rs, rx, rf) = (big.0 / small.0, big.1 / small.1, big.2 / small.2);
    eprintln!(
        "H2: Sigma {:.6e} / {:.6e} = {rs:.4}, x {:.6} / {:.6} = {rx:.6}, g x {:.6e} / {:.6e} = {rf:.6}",
        big.0, small.0, big.1, small.1, big.2, small.2
    );
    assert!((3.9..=4.1).contains(&rs), "Sigma ratio {rs:.4}");
    assert!((1.99..=2.01).contains(&rx), "x ratio {rx:.6}");
    assert!((3.99..=4.01).contains(&rf), "field ratio {rf:.6}");
}

/// Case H3: the ring of `N = 4`, `g = 0`, `Omega = 1`: the phonon
/// number per cell equals the Bose occupation at every step (the solver
/// order 4, the step `0.05`) and in the Matsubara slot.
#[test]
fn h3_free_phonons_keep_the_bose_occupation() {
    let (run, g, s, migdal) = migdal_run(
        4,
        -1.0,
        Coupling::constant(0.0),
        1.0,
        vec![Coupling::constant(0.0); 4],
        vec![1.0; 4],
        4,
        20,
        24,
        5.0,
    );
    let nb = 1.0 / ((5.0f64).exp() - 1.0);
    let (_, _, n_ph, e_ep, e_ph) = matsubara_values(&run, &g, &migdal);
    let d = distance(&s.n_ph, nb);
    eprintln!(
        "H3: n_B {nb:.9}; |n_ph - n_B| on the steps {d:.3e}, in the Matsubara slot {:.3e}; E_ep {e_ep:.3e}, E_ph - Omega (n_B + 1/2) {:.3e}",
        (n_ph - nb).abs(),
        e_ph - (nb + 0.5)
    );
    // measured: 9.5e-7 on the steps and 3.4e-5 in the Matsubara slot in
    // both profiles (the truncation error of the mixed derivative; the
    // Matsubara slot on the coarse tau grid)
    let (tol_t, tol_m) = (5.0e-6, 2.0e-4);
    assert!(d <= tol_t, "|n_ph - n_B| {d:.3e}");
    assert!((n_ph - nb).abs() <= tol_m, "Matsubara slot: {n_ph:.9}");
    assert!(e_ep.abs() <= 1e-14, "E_ep {e_ep:.3e}");
}

/// Case H4: the ring of `N = 4`, `g = 0.3`, `Omega = 1`, undriven, the
/// grid of the profile: `n`, `x`, `n_ph`, `E_ep` and `E_ph` at every
/// step against their values in the Matsubara slot; the run starts from
/// the self-consistent Matsubara result.
#[test]
fn h4_undriven_run_is_stationary() {
    let (run, g, s, migdal) = migdal_run(
        4,
        -1.0,
        Coupling::constant(0.0),
        1.0,
        vec![Coupling::constant(0.3); 4],
        vec![1.0; 4],
        profile_order(),
        20,
        profile_ntau(),
        5.0,
    );
    let (n, x, n_ph, e_ep, e_ph) = matsubara_values(&run, &g, &migdal);
    let (dn, dx, dp, dep, deph) = (
        distance(&s.n, n),
        distance(&s.x, x),
        distance(&s.n_ph, n_ph),
        distance(&s.e_ep, e_ep),
        distance(&s.e_ph, e_ph),
    );
    eprintln!(
        "H4: n {n:.9} x {x:.9} n_ph {n_ph:.9} E_ep {e_ep:.9} E_ph {e_ph:.9}; |d| n {dn:.3e} x {dx:.3e} n_ph {dp:.3e} E_ep {dep:.3e} E_ph {deph:.3e}"
    );
    // measured: quick 2.734e-3 / 9.571e-5 / 1.719e-3 / 6.737e-4 /
    // 1.719e-3 (the solver order 2), release 2.921e-5 / 2.323e-6 /
    // 1.426e-5 / 6.678e-6 / 1.426e-5 (the order 4)
    let (tol_n, tol_x, tol_p, tol_e) = if is_release() {
        (6.0e-5, 5.0e-6, 3.0e-5, 3.0e-5)
    } else {
        (5.0e-3, 2.0e-4, 3.0e-3, 3.0e-3)
    };
    assert!(dn <= tol_n, "n: {dn:.3e}");
    assert!(dx <= tol_x, "x: {dx:.3e}");
    assert!(dp <= tol_p, "n_ph: {dp:.3e}");
    assert!(dep <= tol_e, "E_ep: {dep:.3e}");
    assert!(deph <= tol_e, "E_ph: {deph:.3e}");
}

/// Case H21 (V8 of the v4 plan): a frequency driven to its own value takes
/// the time-dependent path (the phase-space free propagator, the
/// full-source displacement, the second-moment energies) and reproduces
/// the constant path of case H4 on the ring of `N = 4`, `g = 0.3`, `Omega
/// = 1`: `n`, `x`, `n_ph`, `E_ep`, `E_ph` at every step and every
/// component of `G` agree.
#[test]
fn h21_time_dependent_path_reproduces_the_constant_path() {
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let constant = holstein(&lattice, vec![Coupling::constant(0.3); 4], vec![1.0; 4]);
    let driven = Holstein::new(
        lattice,
        vec![Coupling::constant(0.3); 4],
        vec![Coupling::driven(1.0, 1.0, Drive::step(0.0)); 4],
    )
    .unwrap();
    assert!(!constant.omega_driven() && driven.omega_driven());
    let (_, ga, sa, _) = migdal_run_of(&constant, profile_order(), 20, profile_ntau(), 5.0);
    let (_, gb, sb, _) = migdal_run_of(&driven, profile_order(), 20, profile_ntau(), 5.0);
    let worst = |a: &[f64], b: &[f64]| {
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs())
            .fold(0.0f64, f64::max)
    };
    let (dn, dx, dp, dep, deph) = (
        worst(&sa.n, &sb.n),
        worst(&sa.x, &sb.x),
        worst(&sa.n_ph, &sb.n_ph),
        worst(&sa.e_ep, &sb.e_ep),
        worst(&sa.e_ph, &sb.e_ph),
    );
    let green = set_difference(&ga, &gb);
    eprintln!(
        "H21: the time-dependent path against the constant path: n {dn:.3e} x {dx:.3e} n_ph {dp:.3e} E_ep {dep:.3e} E_ph {deph:.3e}, G {green:.3e}"
    );
    let series = [dn, dx, dp, dep, deph].into_iter().fold(0.0f64, f64::max);
    assert!(
        series <= 1e-9 && green <= 1e-10,
        "the series {series:.3e}, G {green:.3e}"
    );
}

/// Case H22 (V8 of the v4 plan): conservation after the sin² ramp of the
/// frequency `Omega: 1 -> 0.8` on `[0, 0.5]` of the ring of `N = 4` at
/// `g = 0.3`, `mu = 1` (40 steps of `0.05`): `N` and `E_0 + E_ep + E_ph`
/// per cell stay at their values at the end of the ramp.
#[test]
fn h22_conservation_after_the_frequency_ramp() {
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let omega = Coupling::driven(1.0, 0.8, Drive::ramp(DriveShape::Sin2, 0.0, 0.5));
    let model = Holstein::new(lattice, vec![Coupling::constant(0.3); 4], vec![omega; 4]).unwrap();
    let (_, _, s, _) = migdal_run_of(&model, profile_order(), 40, profile_ntau(), 5.0);
    let etot: Vec<f64> = (0..s.n.len())
        .map(|k| s.e0[k] + s.e_ep[k] + s.e_ph[k])
        .collect();
    let (base, norm) = (10, s.n[10]);
    let (dn, de) = (drift(&s.n, base, norm), drift(&etot, base, norm));
    eprintln!(
        "H22: |dN|/N {dn:.3e}, |dE|/N {de:.3e}; n_ph {:.9} -> {:.9} -> {:.9}, x {:.9} -> {:.9} -> {:.9}",
        s.n_ph[0], s.n_ph[10], s.n_ph[40], s.x[0], s.x[10], s.x[40]
    );
    // measured: quick 3.978e-3 / 8.995e-3 (the solver order 2), release
    // 6.402e-5 / 1.493e-4 (the order 4)
    let (tol_n, tol_e) = if is_release() {
        (1.5e-4, 3.0e-4)
    } else {
        (8.0e-3, 2.0e-2)
    };
    assert!(dn <= tol_n, "|dN|/N {dn:.3e}");
    assert!(de <= tol_e, "|dE|/N {de:.3e}");
}

/// The directory of the approximation-error tables.
const ERROR_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/p12"
);

/// Case H5 (report): the atom and the two-site cluster at `mu = 0` on
/// the quench `g: 0.2 -> 0.4` (the solver order 4, `20` steps of
/// `0.05`): `n`, `x`, `n_ph` and `E_ep` per site of the Migdal
/// approximation against the exact evolution, the Matsubara Green's
/// function of the initial state at the k point `0` against the exact
/// reference, and the convergence of the phonon truncation `M` of the
/// reference; written to `docs/acceptance/approximation-error/p12/` by
/// the quick profile (the dimer is diagonalized up to `M = 6`: its
/// largest sector has `6 (M + 1)^2` states).
#[test]
fn h5_approximation_error_curves() {
    let (beta, hstep, nt, ntau) = (5.0, 0.05, 20, 32);
    let mut worst = Vec::new();
    for (name, n, m, ms) in [
        ("atom", 1usize, 12usize, vec![2usize, 4, 6, 8, 10, 12]),
        ("dimer", 2, 6, vec![2, 4, 6]),
    ] {
        let t = if n == 1 { 0.0 } else { -1.0 };
        // the truncation table of the thermal state at g = 0.4
        let mut rows = Vec::new();
        for mm in &ms {
            let model = ed_ring(n, t, 0.0, 0.4, 1.0, 0.0, *mm);
            let v = thermal_values(&ThermalState::new(&model, beta), &model);
            let mean = |x: &[f64]| x.iter().sum::<f64>() / n as f64;
            rows.push(vec![
                *mm as f64,
                mean(&v.density),
                mean(&v.x),
                mean(&v.phonon),
                v.eep / n as f64,
            ]);
        }
        for row in &rows {
            eprintln!(
                "H5: {name} M = {}: n {:.9} x {:.9} n_ph {:.9} E_ep {:.9}",
                row[0] as usize, row[1], row[2], row[3], row[4]
            );
        }
        if !is_release() {
            let path = PathBuf::from(ERROR_DIR).join(format!("truncation-{name}.txt"));
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            write_table(&path, &["M", "n", "x", "n_ph", "e_ep"], &rows).unwrap();
        }
        // the quench g: 0.2 -> 0.4 against the exact evolution
        let drive = Coupling::driven(0.2, 0.4, Drive::step(0.0));
        let (_, g, s, _) = migdal_run(
            n,
            t,
            Coupling::constant(0.0),
            0.0,
            vec![drive; n],
            vec![1.0; n],
            4,
            nt,
            ntau,
            beta,
        );
        let (model0, model1) = (
            ed_ring(n, t, 0.0, 0.2, 1.0, 0.0, m),
            ed_ring(n, t, 0.0, 0.4, 1.0, 0.0, m),
        );
        let evolution = RealTimeEvolution::new(&model0, &model1, beta);
        let mut rows = Vec::new();
        let mut dev = [0.0f64; 4];
        for k in 0..=nt {
            let v = values_at(&evolution, &model1, k as f64 * hstep);
            let mean = |x: &[f64]| x.iter().sum::<f64>() / n as f64;
            let exact = [
                mean(&v.density),
                mean(&v.x),
                mean(&v.phonon),
                v.eep / n as f64,
            ];
            let got = [
                s.n[k as usize],
                s.x[k as usize],
                s.n_ph[k as usize],
                s.e_ep[k as usize],
            ];
            for i in 0..4 {
                dev[i] = dev[i].max((got[i] - exact[i]).abs());
            }
            rows.push(vec![
                k as f64 * hstep,
                got[0],
                exact[0],
                got[1],
                exact[1],
                got[2],
                exact[2],
                got[3],
                exact[3],
            ]);
        }
        // the Matsubara Green's function of the initial state at k = 0
        let state = ThermalState::new(&model0, beta);
        let taus: Vec<f64> = (0..=ntau)
            .map(|mm| mm as f64 * beta / ntau as f64)
            .collect();
        let mut exact = vec![0.0; taus.len()];
        for i in 0..n {
            for j in 0..n {
                let values = state.green_values(&model0, 2 * i, 2 * j, &taus);
                for (a, v) in exact.iter_mut().zip(values) {
                    *a += v / n as f64;
                }
            }
        }
        let mut gmat = Vec::new();
        let mut dg = 0.0f64;
        for (mm, &tau) in taus.iter().enumerate() {
            let got = g.get(KPointIdx(0), 0).mat.block(mm)[0].re;
            dg = dg.max((got - exact[mm]).abs());
            gmat.push(vec![tau, got, exact[mm]]);
        }
        eprintln!(
            "H5: {name} quench: max |Migdal - ED| n {:.3e} x {:.3e} n_ph {:.3e} E_ep {:.3e}; G^M (k = 0) {:.3e}",
            dev[0], dev[1], dev[2], dev[3], dg
        );
        // W5 (`docs/acceptance/v3-ed-thresholds.md`): the grid is fixed, so
        // the thresholds hold in both profiles; measured on 2026-12-04:
        // the atom `2.2e-3 / 1.3e-3 / 1.4e-3 / 4.9e-3` and `G^M` `1.9e-3`,
        // the dimer `5.8e-6 / 4.6e-7 / 6.7e-4 / 3.0e-3` and `G^M` `9.1e-6`;
        // the thresholds are three times the measured values
        let (tol, tol_g) = if n == 1 {
            ([6.7e-3, 3.9e-3, 4.3e-3, 1.5e-2], 5.8e-3)
        } else {
            ([1.8e-5, 1.4e-6, 2.1e-3, 9.1e-3], 2.8e-5)
        };
        for (label, x, limit) in [
            ("n", dev[0], tol[0]),
            ("x", dev[1], tol[1]),
            ("n_ph", dev[2], tol[2]),
            ("E_ep", dev[3], tol[3]),
            ("G^M", dg, tol_g),
        ] {
            assert!(x <= limit, "{name}: {label} {x:.3e}");
        }
        worst.push(dev);
        if !is_release() {
            let dir = PathBuf::from(ERROR_DIR);
            write_table(
                &dir.join(format!("{name}-quench-g.txt")),
                &[
                    "t",
                    "n_migdal",
                    "n_ed",
                    "x_migdal",
                    "x_ed",
                    "n_ph_migdal",
                    "n_ph_ed",
                    "e_ep_migdal",
                    "e_ep_ed",
                ],
                &rows,
            )
            .unwrap();
            write_table(
                &dir.join(format!("{name}-gmat-k0.txt")),
                &["tau", "g_migdal", "g_ed"],
                &gmat,
            )
            .unwrap();
        }
    }
    for dev in &worst {
        assert!(dev.iter().all(|x| x.is_finite()), "non-finite deviation");
    }
}

/// Case H6: the Hubbard-Holstein combination on the ring of `N = 4`:
/// the limits `U = 0` (the Migdal run) and `g = 0` (the second Born run)
/// on a short grid, and the conservation of `N` and
/// `E_0 + E_U + E_ep + E_ph` per cell after the quench `U: 1 -> 2`,
/// `g: 0.2 -> 0.4`.
#[test]
fn h6_hubbard_holstein_limits_and_conservation() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let gc = Coupling::driven(0.2, 0.4, Drive::step(0.0));
    // U = 0: the Migdal run
    let free = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let run = LatticeRun::with_grid(&free, 2, 0.5, nt, ntau, beta, hstep);
    let model = holstein(&free, vec![gc.clone(); 4], vec![1.0; 4]);
    let (gm, sm) = run.solve(&mut KPointMigdal::new(&model, nt, hstep));
    let (gh, sh) = run.solve(&mut KPointHubbardHolstein::new(&model, nt, hstep));
    let (dgm, dsm) = (set_difference(&gh, &gm), set_difference(&sh, &sm));
    // g = 0: the second Born run
    let u = Coupling::driven(1.0, 2.0, Drive::step(0.0));
    let born_lattice = ring(4, -1.0, u, 1.0);
    let run_b = LatticeRun::with_grid(&born_lattice, 2, 0.5, nt, ntau, beta, hstep);
    let model_b = holstein(
        &born_lattice,
        vec![Coupling::constant(0.0); 4],
        vec![1.0; 4],
    );
    let (gb, sb) = run_b.solve(&mut KPointSecondBorn::new(&born_lattice, nt, hstep));
    let (ghb, shb) = run_b.solve(&mut KPointHubbardHolstein::new(&model_b, nt, hstep));
    let (dgb, dsb) = (set_difference(&ghb, &gb), set_difference(&shb, &sb));
    eprintln!("H6: limits U = 0: G {dgm:.3e} Sigma {dsm:.3e}; g = 0: G {dgb:.3e} Sigma {dsb:.3e}");
    assert!(
        dgm <= 1e-14 && dsm <= 1e-14,
        "U = 0: G {dgm:.3e}, Sigma {dsm:.3e}"
    );
    assert!(
        dgb <= 1e-14 && dsb <= 1e-14,
        "g = 0: G {dgb:.3e}, Sigma {dsb:.3e}"
    );
    // the conservation after the quench
    let lattice = born_lattice;
    let model = holstein(&lattice, vec![gc.clone(); 4], vec![1.0; 4]);
    let run = LatticeRun::with_grid(
        &lattice,
        profile_order(),
        0.5,
        40,
        profile_ntau(),
        beta,
        HSTEP,
    );
    let nt = run.contour.nt;
    let dt = run.contour.tmax() / nt as f64;
    let mut hh = KPointHubbardHolstein::new(&model, nt, HSTEP);
    let (g, _) = run.solve(&mut hh);
    let s = phonon_series(&run, &g, hh.migdal());
    let electronic = hh.electronic();
    let etot: Vec<f64> = (0..=nt)
        .map(|tstp| {
            let blocks: Vec<DenseMat> = (0..4)
                .flat_map(|k| (0..SPIN).map(move |spin| electronic.sigma_at(tstp, k, spin).clone()))
                .collect();
            let e_u = potential_energy(
                tstp,
                &lattice,
                &g,
                hh.sigma_electronic(),
                &blocks,
                &run.integ,
                beta,
                dt,
            );
            s.e0[tstp as usize] + e_u + s.e_ep[tstp as usize] + s.e_ph[tstp as usize]
        })
        .collect();
    let (dn, de) = (drift(&s.n, 0, s.n[0]), drift(&etot, 0, s.n[0]));
    eprintln!("H6: quench: |dN|/N {dn:.3e}, |dE|/N {de:.3e}");
    // measured: quick 9.623e-4 / 2.513e-3 (the solver order 2), release
    // 7.530e-6 / 4.470e-5 (the order 4)
    let (tol_n, tol_e) = if is_release() {
        (2.0e-5, 1.0e-4)
    } else {
        (2.0e-3, 5.0e-3)
    };
    assert!(dn <= tol_n, "|dN|/N {dn:.3e}");
    assert!(de <= tol_e, "|dE|/N {de:.3e}");
}

/// Case H23 (V21 of the v5 plan): `2b+migdal` takes the non-local bonds
/// through its second Born part. On the ring of `N = 4` with the
/// nearest-neighbour bond `V`, at `g = 0` the combination equals the
/// second Born run with the bond (short grid), and after the quench
/// `U: 1 -> 2`, `g: 0.2 -> 0.4` the particle number and
/// `E_0 + E_U + E_ep + E_ph` per cell stay at their values at the quench.
#[test]
fn h23_hubbard_holstein_with_bonds() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let gc = Coupling::driven(0.2, 0.4, Drive::step(0.0));
    // g = 0: the second Born run with the bond
    let u = Coupling::driven(1.0, 2.0, Drive::step(0.0));
    let lattice = ring_with_bonds(4, -1.0, u, Coupling::constant(0.5), 1.0);
    let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
    let model = holstein(&lattice, vec![Coupling::constant(0.0); 4], vec![1.0; 4]);
    let (gb, sb) = run.solve(&mut KPointSecondBorn::new(&lattice, nt, hstep));
    let (gh, sh) = run.solve(&mut KPointHubbardHolstein::new(&model, nt, hstep));
    let (dg, ds) = (set_difference(&gh, &gb), set_difference(&sh, &sb));
    eprintln!("H23: limit g = 0 with the bond: G {dg:.3e} Sigma {ds:.3e}");
    assert!(
        dg <= 1e-14 && ds <= 1e-14,
        "g = 0: G {dg:.3e}, Sigma {ds:.3e}"
    );
    // the conservation after the quench
    let model = holstein(&lattice, vec![gc; 4], vec![1.0; 4]);
    let run = LatticeRun::with_grid(
        &lattice,
        profile_order(),
        0.5,
        40,
        profile_ntau(),
        beta,
        HSTEP,
    );
    let nt = run.contour.nt;
    let dt = run.contour.tmax() / nt as f64;
    let mut hh = KPointHubbardHolstein::new(&model, nt, HSTEP);
    let (g, _) = run.solve(&mut hh);
    let s = phonon_series(&run, &g, hh.migdal());
    let electronic = hh.electronic();
    let etot: Vec<f64> = (0..=nt)
        .map(|tstp| {
            let blocks: Vec<DenseMat> = (0..4)
                .flat_map(|k| (0..SPIN).map(move |spin| electronic.sigma_at(tstp, k, spin).clone()))
                .collect();
            let e_u = potential_energy(
                tstp,
                &lattice,
                &g,
                hh.sigma_electronic(),
                &blocks,
                &run.integ,
                beta,
                dt,
            );
            s.e0[tstp as usize] + e_u + s.e_ep[tstp as usize] + s.e_ph[tstp as usize]
        })
        .collect();
    let (dn, de) = (drift(&s.n, 0, s.n[0]), drift(&etot, 0, s.n[0]));
    eprintln!("H23: quench with the bond: |dN|/N {dn:.3e}, |dE|/N {de:.3e}");
    // measured: quick 9.171e-4 / 2.650e-3 (the solver order 2), release
    // 9.004e-6 / 5.737e-5 (the order 4); the thresholds are three times the
    // measured values, rounded up
    let (tol_n, tol_e) = if is_release() {
        (3.0e-5, 1.8e-4)
    } else {
        (3.0e-3, 8.0e-3)
    };
    assert!(dn <= tol_n, "|dN|/N {dn:.3e}");
    assert!(de <= tol_e, "|dE|/N {de:.3e}");
}

/// Case H7: the ring of `N = 4` with the dispersive modes
/// `Omega_q = 1 + 0.2 cos q` and the couplings `g_q = 0.3 (1 + 0.1 cos q)`
/// at `mu = 1`, undriven: the run is stationary against the Matsubara
/// slot; `g = 0` gives `n_ph = sum_q w_q n_B (Omega_q)`.
#[test]
fn h7_dispersive_modes_are_stationary() {
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let (omega, g): (Vec<f64>, Vec<Coupling>) = (0..4)
        .map(|q| {
            let k = lattice.k_point(KPointIdx(q))[0];
            (
                1.0 + 0.2 * k.cos(),
                Coupling::constant(0.3 * (1.0 + 0.1 * k.cos())),
            )
        })
        .unzip();
    let (run, gk, s, migdal) = migdal_run(
        4,
        -1.0,
        Coupling::constant(0.0),
        1.0,
        g.clone(),
        omega.clone(),
        profile_order(),
        20,
        profile_ntau(),
        5.0,
    );
    let (n, x, n_ph, e_ep, e_ph) = matsubara_values(&run, &gk, &migdal);
    let (dn, dx, dp, dep, deph) = (
        distance(&s.n, n),
        distance(&s.x, x),
        distance(&s.n_ph, n_ph),
        distance(&s.e_ep, e_ep),
        distance(&s.e_ph, e_ph),
    );
    eprintln!(
        "H7: n {n:.9} x {x:.9} n_ph {n_ph:.9} E_ep {e_ep:.9} E_ph {e_ph:.9}; |d| n {dn:.3e} x {dx:.3e} n_ph {dp:.3e} E_ep {dep:.3e} E_ph {deph:.3e}"
    );
    // measured: quick 2.742e-3 / 1.284e-4 / 1.692e-3 / 6.946e-4 /
    // 1.807e-3 (the solver order 2), release 2.966e-5 / 2.927e-6 /
    // 1.644e-5 / 6.916e-6 / 1.339e-5 (the order 4)
    let (tol_n, tol_x, tol_p, tol_e) = if is_release() {
        (6.0e-5, 5.0e-6, 3.0e-5, 3.0e-5)
    } else {
        (5.0e-3, 2.0e-4, 3.0e-3, 3.0e-3)
    };
    assert!(dn <= tol_n, "n: {dn:.3e}");
    assert!(dx <= tol_x, "x: {dx:.3e}");
    assert!(dp <= tol_p, "n_ph: {dp:.3e}");
    assert!(dep <= tol_e, "E_ep: {dep:.3e}");
    assert!(deph <= tol_e, "E_ph: {deph:.3e}");
    // the free dispersive phonons
    let zero: Vec<Coupling> = g.iter().map(|_| Coupling::constant(0.0)).collect();
    let (run, gk, s, migdal) = migdal_run(
        4,
        -1.0,
        Coupling::constant(0.0),
        1.0,
        zero,
        omega.clone(),
        4,
        20,
        24,
        5.0,
    );
    let nb: f64 = omega
        .iter()
        .map(|w| 1.0 / ((5.0 * w).exp() - 1.0))
        .sum::<f64>()
        / 4.0;
    let d = distance(&s.n_ph, nb);
    let (_, _, n_ph, _, _) = matsubara_values(&run, &gk, &migdal);
    eprintln!(
        "H7: free dispersive: n_ph {nb:.9}, |d| on the steps {d:.3e}, in the Matsubara slot {:.3e}",
        (n_ph - nb).abs()
    );
    // measured: 1.06e-6 on the steps and 3.81e-5 in the Matsubara slot in
    // both profiles
    let (tol_t, tol_m) = (5.0e-6, 2.0e-4);
    assert!(d <= tol_t, "|n_ph - n_B| {d:.3e}");
    assert!((n_ph - nb).abs() <= tol_m, "Matsubara slot: {n_ph:.9}");
}

/// The golden run: the ring of `N = 4` at `mu = 1` on the quench
/// `g: 0.2 -> 0.4`, Migdal, the solver order 4 on the grid of the active
/// test profile.
fn golden_run() -> PhononSeries {
    let drive = Coupling::driven(0.2, 0.4, Drive::step(0.0));
    let Grid { nt, ntau, beta } = grid();
    migdal_run(
        4,
        -1.0,
        Coupling::constant(0.0),
        1.0,
        vec![drive; 4],
        vec![1.0; 4],
        4,
        nt,
        ntau,
        beta,
    )
    .2
}

/// The golden rows: `t`, `N`, `x`, `n_ph`, `E_0`, `E_ep` and `E_ph` per
/// cell.
fn golden_rows(s: &PhononSeries) -> Vec<Vec<f64>> {
    (0..s.n.len())
        .map(|k| {
            vec![
                k as f64 * HSTEP,
                s.n[k],
                s.x[k],
                s.n_ph[k],
                s.e0[k],
                s.e_ep[k],
                s.e_ph[k],
            ]
        })
        .collect()
}

/// Case H8: the golden standard of the active test profile, the four-site
/// ring quench of the Migdal approximation, is reproduced.
#[test]
fn h8_golden_migdal_ring_quench() {
    let rows = golden_rows(&golden_run());
    let text = fs::read_to_string(golden_path("p12-migdal-ring-quench"))
        .expect("the golden standard is missing: run write_golden_migdal_ring_quench");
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
    eprintln!("H8: golden standard reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "golden standard: {worst:.3e}");
}

/// Writes the golden standard of the active test profile (ignored; the file is
/// updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_migdal_ring_quench() {
    let path = golden_path("p12-migdal-ring-quench");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    write_table(
        &path,
        &["t", "n", "x", "n_ph", "e0", "e_ep", "e_ph"],
        &golden_rows(&golden_run()),
    )
    .unwrap();
}

/// Case H9: the one-electron atom: `U = 2` pins the single electron (the
/// self-consistent solution is polarized, `n_up = 1`, `n_down = 0`),
/// `mu = 0.7`, `beta = 40`, `g = 0.5`, `Omega = 1`: the exact
/// displacement obeys `<X> = - 2 g < n > / Omega` (every electron number
/// carries its own displaced oscillator), the Migdal displacement is
/// `- 2 g n_0 / Omega` by construction, and the densities carry the error
/// of the second Born at this coupling (`1.16e-1`, converged in the
/// Matsubara grid: the same at `ntau = 128` and `512`).
#[test]
fn h9_one_electron_atom_matches_the_exact_displacement() {
    let (u, mu, gc, beta) = (2.0, 0.7, 0.5, 40.0);
    let lattice = ring(1, 0.0, Coupling::constant(u), mu);
    let model = holstein(&lattice, vec![Coupling::constant(gc)], vec![1.0]);
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, 6, 128, beta, HSTEP);
    let mut hh = KPointHubbardHolstein::new(&model, 6, HSTEP);
    let (g, _) = run.solve(&mut hh);
    let migdal = hh.migdal();
    let s = phonon_series(&run, &g, migdal);
    let ed = ed_ring(1, 0.0, u, gc, 1.0, mu, 12);
    let v = thermal_values(&ThermalState::new(&ed, beta), &ed);
    let (n_ed, x_ed) = (v.density[0] + v.density[1], v.x[0]);
    let (n, x) = (s.n[0], s.x[0]);
    let identity = x_ed + 2.0 * gc * n_ed;
    let (dn, dx) = ((n - n_ed).abs(), (x - x_ed).abs());
    eprintln!(
        "H9: ED <X> + 2 g <n> / Omega {identity:.3e}; n Migdal {n:.12} ED {n_ed:.12} ({dn:.3e}); x Migdal {x:.12} ED {x_ed:.12} ({dx:.3e}); field {:.12}",
        migdal.field_at(MATSUBARA)
    );
    assert!(
        identity.abs() < 1e-8,
        "the exact displacement: {identity:.3e}"
    );
    // measured on 2026-12-04: `1.163e-1` (the same at `ntau = 512`), the
    // error of the approximation; the threshold is 1.5 times it
    let tol = 1.75e-1;
    assert!(dn <= tol, "n: {dn:.3e}");
    assert!(dx <= tol, "x: {dx:.3e}");
}

/// Case H10 (report): the Hubbard-Holstein atom and the two-site cluster
/// with `U = 1`, `g = 0.4`, `Omega = 1` at `mu = U / 2` on the quench
/// `U: 1 -> 1.5`: `n`, `x`, `n_ph` and `E_U` per site of the
/// approximation against the exact evolution, written to
/// `docs/acceptance/approximation-error/p12/` by the quick profile.
#[test]
fn h10_hubbard_holstein_error_curves() {
    let (u0, u1, gc, beta, hstep, nt, ntau) = (1.0, 1.5, 0.4, 5.0, 0.05, 20, 32);
    for (name, n, m) in [("atom", 1usize, 12usize), ("dimer", 2, 6)] {
        let t = if n == 1 { 0.0 } else { -1.0 };
        let lattice = ring(n, t, Coupling::driven(u0, u1, Drive::step(0.0)), u0 / 2.0);
        let model = holstein(&lattice, vec![Coupling::constant(gc); n], vec![1.0; n]);
        let run = LatticeRun::with_grid(&lattice, 4, 0.5, nt, ntau, beta, hstep);
        let dt = run.contour.tmax() / nt as f64;
        let mut hh = KPointHubbardHolstein::new(&model, nt, hstep);
        let (g, _) = run.solve(&mut hh);
        let s = phonon_series(&run, &g, hh.migdal());
        let electronic = hh.electronic();
        let (model0, model1) = (
            ed_ring(n, t, u0, gc, 1.0, u0 / 2.0, m),
            ed_ring(n, t, u1, gc, 1.0, u0 / 2.0, m),
        );
        let evolution = RealTimeEvolution::new(&model0, &model1, beta);
        let mut rows = Vec::new();
        let mut dev = [0.0f64; 4];
        for k in 0..=nt {
            let tstp = k;
            let blocks: Vec<DenseMat> = (0..n)
                .flat_map(|kk| {
                    (0..SPIN).map(move |spin| electronic.sigma_at(tstp, kk, spin).clone())
                })
                .collect();
            let e_u = potential_energy(
                tstp,
                &lattice,
                &g,
                hh.sigma_electronic(),
                &blocks,
                &run.integ,
                beta,
                dt,
            );
            let v = values_at(&evolution, &model1, k as f64 * hstep);
            let mean = |x: &[f64]| x.iter().sum::<f64>() / n as f64;
            let exact = [
                mean(&v.density),
                mean(&v.x),
                mean(&v.phonon),
                v.eu / n as f64,
            ];
            let got = [s.n[k as usize], s.x[k as usize], s.n_ph[k as usize], e_u];
            for i in 0..4 {
                dev[i] = dev[i].max((got[i] - exact[i]).abs());
            }
            rows.push(vec![
                k as f64 * hstep,
                got[0],
                exact[0],
                got[1],
                exact[1],
                got[2],
                exact[2],
                got[3],
                exact[3],
            ]);
        }
        eprintln!(
            "H10: {name}: max |HH - ED| n {:.3e} x {:.3e} n_ph {:.3e} E_U {:.3e}",
            dev[0], dev[1], dev[2], dev[3]
        );
        assert!(dev.iter().all(|x| x.is_finite()), "non-finite deviation");
        // W5 (`docs/acceptance/v3-ed-thresholds.md`): the grid is fixed, so
        // the thresholds hold in both profiles; measured on 2026-12-04:
        // the atom `4.4e-3 / 3.5e-3 / 3.8e-2 / 2.8e-2`, the dimer
        // `2.4e-5 / 6.8e-6 / 2.5e-3 / 6.4e-3`; three times the measured values
        let tol = if n == 1 {
            [1.4e-2, 1.1e-2, 1.2e-1, 8.4e-2]
        } else {
            [7.4e-5, 2.1e-5, 7.6e-3, 2.0e-2]
        };
        for (label, x, limit) in [
            ("n", dev[0], tol[0]),
            ("x", dev[1], tol[1]),
            ("n_ph", dev[2], tol[2]),
            ("E_U", dev[3], tol[3]),
        ] {
            assert!(x <= limit, "{name}: {label} {x:.3e}");
        }
        if !is_release() {
            let path =
                PathBuf::from(ERROR_DIR).join(format!("{name}-hubbard-holstein-quench-u.txt"));
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            write_table(
                &path,
                &[
                    "t", "n_hh", "n_ed", "x_hh", "x_ed", "n_ph_hh", "n_ph_ed", "e_u_hh", "e_u_ed",
                ],
                &rows,
            )
            .unwrap();
        }
    }
}

/// The exact density per site of the Hubbard-Holstein ring of `n` sites
/// in equilibrium.
fn hh_exact_density(n: usize, t: f64, u: f64, g: f64, mu: f64, m: usize) -> f64 {
    let model = ed_ring(n, t, u, g, 1.0, mu, m);
    let state = ThermalState::new(&model, 5.0);
    thermal_values(&state, &model).density.iter().sum::<f64>() / n as f64
}

/// The density per site of the Hubbard-Holstein ring of `n` sites in the
/// Matsubara slot of an undriven run, with the cross diagram or without.
fn hh_density(
    n: usize,
    t: f64,
    u: f64,
    g: f64,
    mu: f64,
    cross: bool,
    threads: usize,
) -> (f64, GreenSet, GreenSet) {
    let lattice = ring(n, t, Coupling::constant(u), mu);
    let model = holstein(&lattice, vec![Coupling::constant(g); n], vec![1.0; n]);
    let mut run = LatticeRun::with_grid(&lattice, 4, 0.5, 10, 64, 5.0, HSTEP);
    run.solver.threads = threads;
    let nt = run.contour.nt;
    let mut hh = if cross {
        KPointHubbardHolstein::with_cross(&model, nt, HSTEP)
    } else {
        KPointHubbardHolstein::new(&model, nt, HSTEP)
    };
    let (g, sigma) = run.solve(&mut hh);
    (cell_particle_number(MATSUBARA, &lattice, &g), g, sigma)
}

/// Case H11: the cross diagram is the term of the order `U g^2`. On the
/// atom and on the two-site cluster with the hopping `- 0.3` at
/// `mu = 0.3` (off half filling) the mixed difference of the error of the
/// density against the exact diagonalization, `E = e (U, g) - e (U, 0) -
/// e (0, g)`, per `U g^2` is a constant for `2b + migdal` (of order one
/// on the atom) and is removed by the cross diagram (below `0.1` on the
/// atom, below one half on the cluster, where the mixed difference keeps
/// the Matsubara quadrature error of `e (0, 0)`).
#[test]
fn h11_cross_diagram_is_the_mixed_term() {
    let (mu, m) = (0.3, 8usize);
    for (name, n, t) in [("atom", 1usize, 0.0), ("dimer", 2, -0.3)] {
        let error = |u: f64, g: f64, cross: bool| {
            hh_density(n, t, u, g, mu, cross, 1).0 - hh_exact_density(n, t, u, g, mu, m)
        };
        let (mut worst_base, mut worst_cross) = (0.0f64, 0.0f64);
        for u in [0.1, 0.05] {
            for g in [0.1, 0.05] {
                let mixed = |cross: bool| {
                    (error(u, g, cross) - error(u, 0.0, cross) - error(0.0, g, cross)
                        + error(0.0, 0.0, cross))
                        / (u * g * g)
                };
                let (base, cross) = (mixed(false), mixed(true));
                eprintln!(
                    "H11: {name} U {u:.2} g {g:.2}: E / (U g^2) base {base:+.3e} cross {cross:+.3e}"
                );
                worst_base = worst_base.max(base.abs());
                worst_cross = worst_cross.max(cross.abs());
            }
        }
        eprintln!("H11: {name}: worst |E / (U g^2)| base {worst_base:.3e} cross {worst_cross:.3e}");
        // measured: the atom base 1.58, cross 2.3e-2; the cluster base
        // 3.3e-2, cross 9.8e-3
        let (base_min, cross_max) = if n == 1 {
            (1.0, 0.1)
        } else {
            (1.0e-2, 0.5 * worst_base)
        };
        assert!(
            worst_base > base_min,
            "{name}: the baseline misses the term ({worst_base:.3e})"
        );
        assert!(
            worst_cross < cross_max,
            "{name}: the cross diagram leaves {worst_cross:.3e}"
        );
    }
}

/// Case H12: the limits of the cross diagram on the ring of `N = 4`:
/// `U = 0` leaves the Migdal run and `g = 0` the second Born run, the
/// cross diagram changes nothing in either; one and two threads agree.
#[test]
fn h12_cross_diagram_limits_and_threads() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let gc = Coupling::driven(0.2, 0.4, Drive::step(0.0));
    // U = 0: the Migdal run
    let free = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let run = LatticeRun::with_grid(&free, 2, 0.5, nt, ntau, beta, hstep);
    let model = holstein(&free, vec![gc; 4], vec![1.0; 4]);
    let (gm, sm) = run.solve(&mut KPointMigdal::new(&model, nt, hstep));
    let (gh, sh) = run.solve(&mut KPointHubbardHolstein::with_cross(&model, nt, hstep));
    let (dgm, dsm) = (set_difference(&gh, &gm), set_difference(&sh, &sm));
    // g = 0: the second Born run
    let u = Coupling::driven(1.0, 2.0, Drive::step(0.0));
    let born_lattice = ring(4, -1.0, u, 1.0);
    let run_b = LatticeRun::with_grid(&born_lattice, 2, 0.5, nt, ntau, beta, hstep);
    let model_b = holstein(
        &born_lattice,
        vec![Coupling::constant(0.0); 4],
        vec![1.0; 4],
    );
    let (gb, sb) = run_b.solve(&mut KPointSecondBorn::new(&born_lattice, nt, hstep));
    let (ghb, shb) = run_b.solve(&mut KPointHubbardHolstein::with_cross(&model_b, nt, hstep));
    let (dgb, dsb) = (set_difference(&ghb, &gb), set_difference(&shb, &sb));
    eprintln!("H12: limits U = 0: G {dgm:.3e} Sigma {dsm:.3e}; g = 0: G {dgb:.3e} Sigma {dsb:.3e}");
    assert!(
        dgm <= 1e-14 && dsm <= 1e-14,
        "U = 0: G {dgm:.3e}, Sigma {dsm:.3e}"
    );
    assert!(
        dgb <= 1e-14 && dsb <= 1e-14,
        "g = 0: G {dgb:.3e}, Sigma {dsb:.3e}"
    );
    // one and two threads
    let (n1, g1, s1) = hh_density(4, -1.0, 1.0, 0.4, 1.0, true, 1);
    let (n2, g2, s2) = hh_density(4, -1.0, 1.0, 0.4, 1.0, true, 2);
    let (dg, ds) = (set_difference(&g1, &g2), set_difference(&s1, &s2));
    eprintln!("H12: threads: n {n1:.9} against {n2:.9}, G {dg:.3e} Sigma {ds:.3e}");
    assert!(
        dg <= 1e-13 && ds <= 1e-13,
        "threads: G {dg:.3e}, Sigma {ds:.3e}"
    );
}

/// The interaction energy per cell of a step of a Hubbard-Holstein run
/// with the cross diagram: `E_U` of the second Born part and the cross
/// diagram's `1 / 2 Re Tr[ Sigma^cross G ] - E_ep^cross / 2`, the `e_ep`
/// column carrying `E_ep^cross` (`docs/theory/migdal.md`, section 4.1).
fn hh_potential_energy(
    hh: &KPointHubbardHolstein,
    tstp: i64,
    run: &LatticeRun,
    g: &GreenSet,
) -> f64 {
    let lattice = &run.lattice;
    let dt = run.contour.tmax() / run.contour.nt as f64;
    let electronic = hh.electronic();
    let blocks: Vec<DenseMat> = (0..lattice.nk())
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| electronic.sigma_at(tstp, k, spin).clone())
        .collect();
    let e_u = potential_energy(
        tstp,
        lattice,
        g,
        hh.sigma_electronic(),
        &blocks,
        &run.integ,
        run.contour.beta,
        dt,
    );
    let Some(sigma_cross) = hh.sigma_cross() else {
        return e_u;
    };
    let e_cross: f64 = (0..lattice.nk())
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| {
            correlation_energy(
                tstp,
                g.get(KPointIdx(k), spin),
                sigma_cross.get(KPointIdx(k), spin),
                &run.integ,
                run.contour.beta,
                dt,
            )
        })
        .sum::<f64>()
        * lattice.weight();
    e_u + e_cross - 0.5 * hh.migdal().extra_correlation_at(tstp)
}

/// Case H13: the conservation of the Hubbard-Holstein run with the cross
/// diagram on the ring of `N = 4` after the quench `U: 1 -> 2` at the
/// constant `g = 0.4`: `N` and `E_0 + E_U + E_ep + E_ph` per cell, `E_U`
/// carrying the Galitskii term of the diagram less half of its
/// correlation term and `E_ep` the correlation term of the total
/// polarization; the drift is that of the plain `2b + migdal` run.
#[test]
fn h13_cross_diagram_conserves_the_energy() {
    let (beta, gc) = (5.0, 0.4f64);
    let lattice = ring(4, -1.0, Coupling::driven(1.0, 2.0, Drive::step(0.0)), 1.0);
    let model = holstein(&lattice, vec![Coupling::constant(gc); 4], vec![1.0; 4]);
    let run = LatticeRun::with_grid(
        &lattice,
        profile_order(),
        0.5,
        40,
        profile_ntau(),
        beta,
        HSTEP,
    );
    let nt = run.contour.nt;
    let mut drifts = [(0.0f64, 0.0f64); 2];
    for cross in [false, true] {
        let mut hh = if cross {
            KPointHubbardHolstein::with_cross(&model, nt, HSTEP)
        } else {
            KPointHubbardHolstein::new(&model, nt, HSTEP)
        };
        let (g, _) = run.solve(&mut hh);
        let s = phonon_series(&run, &g, hh.migdal());
        let etot: Vec<f64> = (0..=nt)
            .map(|tstp| {
                let e_u = hh_potential_energy(&hh, tstp, &run, &g);
                s.e0[tstp as usize] + e_u + s.e_ep[tstp as usize] + s.e_ph[tstp as usize]
            })
            .collect();
        let (dn, de) = (drift(&s.n, 0, s.n[0]), drift(&etot, 0, s.n[0]));
        eprintln!("H13: cross {cross}: quench: |dN|/N {dn:.3e}, |dE|/N {de:.3e}");
        drifts[cross as usize] = (dn, de);
        let (tol_n, tol_e) = if is_release() {
            (2.0e-5, 1.0e-4)
        } else {
            (2.0e-3, 5.0e-3)
        };
        assert!(dn <= tol_n, "cross {cross}: |dN|/N {dn:.3e}");
        assert!(de <= tol_e, "cross {cross}: |dE|/N {de:.3e}");
    }
    // the drift with the diagram is that of the plain run
    let ratio = drifts[1].1 / drifts[0].1;
    eprintln!("H13: |dE|/N with the diagram against the plain run: {ratio:.3}");
    assert!(
        ratio <= 2.0,
        "|dE|/N with the diagram {ratio:.3} times the plain run"
    );
}

/// The Hubbard-Holstein model of the ring of four sites as the lattice of
/// two cells of two single-orbital sites, the second at `1 / 2`: the
/// uniform hopping `-1` is the terms `(0, 1, r = 0)` and `(1, 0, r = 1)`,
/// and the site `cell * 2 + alpha` of the cell is the site
/// `2 cell + alpha` of `ring (4, -1, ...)`; the on-site `u` and `mu`.
fn folded_cell(u: Coupling, mu: f64) -> Lattice {
    let c = Coupling::constant;
    Lattice::new(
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
                c: c(-1.0),
            },
        ],
        vec![u; 2],
        vec![],
        c(mu),
    )
    .unwrap()
}

/// The Hubbard-Holstein atom of two sites: one cell of two
/// single-orbital sites, the second at `1 / 2`, the hopping `t`, the
/// on-site `u` and `mu`; the Holstein coupling of the lattice is the one
/// oscillator of the cell acting on the total density of its two sites.
fn two_site_atom(t: f64, u: f64, mu: f64) -> Lattice {
    let c = Coupling::constant;
    Lattice::new(
        vec![1],
        vec![vec![1.0]],
        vec![vec![0.0], vec![0.5]],
        1,
        vec![c(0.0); 2],
        vec![Term {
            a: 0,
            b: 1,
            r: vec![0],
            c: c(t),
        }],
        vec![c(u); 2],
        vec![],
        c(mu),
    )
    .unwrap()
}

/// The exact density per site of the Hubbard-Holstein cluster of `n`
/// sites with the hopping `t` between the neighbours and one oscillator
/// shared by the cluster, `H_ep = g (b + b^dag) N_op` of the frequency
/// `omega`, truncated to `m` phonons: the Hamiltonian in the product
/// basis of the `4^n` occupation patterns of the spin-orbitals
/// `site * 2 + spin` and the phonon levels, diagonalized by
/// `eigh_symmetric`; the thermal expectation value of `N_op` at `beta`
/// over the number of sites.
#[allow(clippy::too_many_arguments)]
fn shared_oscillator_density(
    n: usize,
    t: f64,
    u: f64,
    g: f64,
    omega: f64,
    mu: f64,
    beta: f64,
    m: usize,
) -> f64 {
    let (patterns, levels) = (1usize << (2 * n), m + 1);
    let dim = patterns * levels;
    let occupied = |p: usize, s: usize| (p >> s) & 1 == 1;
    let number = |p: usize| (0..2 * n).filter(|&s| occupied(p, s)).count();
    let mut h = vec![0.0; dim * dim];
    for p in 0..patterns {
        for q in 0..levels {
            let i = p * levels + q;
            let e = (0..2 * n)
                .map(|s| if occupied(p, s) { -mu } else { 0.0 })
                .sum::<f64>()
                + (0..n)
                    .map(|site| {
                        if occupied(p, 2 * site) && occupied(p, 2 * site + 1) {
                            u
                        } else {
                            0.0
                        }
                    })
                    .sum::<f64>()
                + omega * (q as f64 + 0.5);
            h[i * dim + i] = e;
            // the oscillator acts on the total density
            if q + 1 < levels {
                let v = g * (q as f64 + 1.0).sqrt() * number(p) as f64;
                h[i * dim + i + 1] = v;
                h[(i + 1) * dim + i] = v;
            }
            // the hopping of each spin between the neighbouring sites
            for site in 0..n - 1 {
                for spin in 0..2 {
                    let (a, b) = (2 * site + spin, 2 * (site + 1) + spin);
                    for (from, to) in [(a, b), (b, a)] {
                        if occupied(p, from) && !occupied(p, to) {
                            let between = (from.min(to) + 1..from.max(to))
                                .filter(|&s| occupied(p, s))
                                .count();
                            let sign = if between % 2 == 0 { 1.0 } else { -1.0 };
                            let moved = (p & !(1 << from)) | (1 << to);
                            h[(moved * levels + q) * dim + i] = t * sign;
                        }
                    }
                }
            }
        }
    }
    let (values, vectors) = eigh_symmetric(&h, dim);
    let weight = |k: usize| (-(values[k] - values[0]) * beta).exp();
    let z = (0..dim).map(weight).sum::<f64>();
    let mut total = 0.0;
    for p in 0..patterns {
        for q in 0..levels {
            let i = p * levels + q;
            total += number(p) as f64
                * (0..dim)
                    .map(|k| weight(k) * vectors[i * dim + k].powi(2))
                    .sum::<f64>();
        }
    }
    total / z / n as f64
}

/// Case H14: the cross diagram is the term of the order `U g^2` on a
/// cell of two site-orbitals. The Hubbard-Holstein atom of two sites
/// (the hopping `- 0.3`, `mu = 0.3` off half filling, the one oscillator
/// of the cell acting on the density of both sites) against its exact
/// diagonalization: the mixed difference of the error of the density per
/// `U g^2` is a constant for `2b + migdal` and is removed by the cross
/// diagram, whose bubbles carry every pair of the two site-orbitals.
/// Before the generalization of the diagram its constructor refused the
/// lattice. The exact reference of the shared oscillator is tied to
/// `ed_ring` on the one-site atom first.
#[test]
fn h14_cross_diagram_on_a_two_site_cell_matches_the_exact_atom() {
    let (t, mu, omega, beta, m) = (-0.3, 0.3, 1.0, 5.0, 8usize);
    let (u, g) = (0.1, 0.1);
    let reference = ed_ring(1, 0.0, u, g, omega, mu, m);
    let v = thermal_values(&ThermalState::new(&reference, beta), &reference);
    let n_ed = v.density[0] + v.density[1];
    let n_mine = shared_oscillator_density(1, 0.0, u, g, omega, mu, beta, m);
    eprintln!(
        "H14: one site: the shared-oscillator reference {n_mine:.12} against ed_ring {n_ed:.12}"
    );
    assert!(
        (n_mine - n_ed).abs() <= 1e-12,
        "one site: {n_mine:.12} against {n_ed:.12}"
    );
    let exact = |u: f64, g: f64| shared_oscillator_density(2, t, u, g, omega, mu, beta, m);
    let density = |u: f64, g: f64, cross: bool| {
        let lattice = two_site_atom(t, u, mu);
        let model = holstein(&lattice, vec![Coupling::constant(g)], vec![omega]);
        let run = LatticeRun::with_grid(&lattice, 4, 0.5, 10, 64, beta, HSTEP);
        let nt = run.contour.nt;
        let mut hh = if cross {
            KPointHubbardHolstein::with_cross(&model, nt, HSTEP)
        } else {
            KPointHubbardHolstein::new(&model, nt, HSTEP)
        };
        let (green, _) = run.solve(&mut hh);
        cell_particle_number(MATSUBARA, &lattice, &green) / 2.0
    };
    let error = |u: f64, g: f64, cross: bool| density(u, g, cross) - exact(u, g);
    let (mut worst_base, mut worst_cross) = (0.0f64, 0.0f64);
    for u in [0.1, 0.05] {
        for g in [0.1, 0.05] {
            let mixed = |cross: bool| {
                (error(u, g, cross) - error(u, 0.0, cross) - error(0.0, g, cross)
                    + error(0.0, 0.0, cross))
                    / (u * g * g)
            };
            let (base, cross) = (mixed(false), mixed(true));
            eprintln!(
                "H14: two sites U {u:.2} g {g:.2}: E / (U g^2) base {base:+.3e} cross {cross:+.3e}"
            );
            worst_base = worst_base.max(base.abs());
            worst_cross = worst_cross.max(cross.abs());
        }
    }
    eprintln!("H14: two sites: worst |E / (U g^2)| base {worst_base:.3e} cross {worst_cross:.3e}");
    // measured on 2026-12-05: the base 3.740e-1, with the diagram 4.170e-2
    // (the hopping leaves the Matsubara quadrature error of the mixed
    // difference, as the dimer of H11); the threshold of the diagram is
    // one half of the base
    assert!(
        worst_base > 1.0e-1,
        "the baseline misses the term ({worst_base:.3e})"
    );
    assert!(
        worst_cross < 0.5 * worst_base,
        "the cross diagram leaves {worst_cross:.3e}"
    );
}

/// Case H15: the limits of the cross diagram on the two-site cell of
/// H14: `U = 0` leaves the Migdal run and `g = 0` the second Born run,
/// the cross diagram changes nothing in either; one and two threads
/// agree.
#[test]
fn h15_cross_diagram_limits_and_threads_on_the_cell() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let gq = Coupling::driven(0.2, 0.4, Drive::step(0.0));
    // U = 0: the Migdal run
    let free = folded_cell(Coupling::constant(0.0), 1.0);
    let run = LatticeRun::with_grid(&free, 2, 0.5, nt, ntau, beta, hstep);
    let model = holstein(&free, vec![gq; 2], vec![1.0; 2]);
    let (gm, sm) = run.solve(&mut KPointMigdal::new(&model, nt, hstep));
    let (gh, sh) = run.solve(&mut KPointHubbardHolstein::with_cross(&model, nt, hstep));
    let (dgm, dsm) = (set_difference(&gh, &gm), set_difference(&sh, &sm));
    // g = 0: the second Born run
    let u = Coupling::driven(1.0, 2.0, Drive::step(0.0));
    let born_lattice = folded_cell(u, 1.0);
    let model_b = holstein(
        &born_lattice,
        vec![Coupling::constant(0.0); 2],
        vec![1.0; 2],
    );
    let (gb, sb) = run.solve(&mut KPointSecondBorn::new(&born_lattice, nt, hstep));
    let (ghb, shb) = run.solve(&mut KPointHubbardHolstein::with_cross(&model_b, nt, hstep));
    let (dgb, dsb) = (set_difference(&ghb, &gb), set_difference(&shb, &sb));
    eprintln!("H15: limits U = 0: G {dgm:.3e} Sigma {dsm:.3e}; g = 0: G {dgb:.3e} Sigma {dsb:.3e}");
    assert!(
        dgm <= 1e-14 && dsm <= 1e-14,
        "U = 0: G {dgm:.3e}, Sigma {dsm:.3e}"
    );
    assert!(
        dgb <= 1e-14 && dsb <= 1e-14,
        "g = 0: G {dgb:.3e}, Sigma {dsb:.3e}"
    );
    // one and two threads
    let model_c = holstein(
        &born_lattice,
        vec![Coupling::constant(0.4); 2],
        vec![1.0; 2],
    );
    let solve = |threads: usize| {
        let mut run = LatticeRun::with_grid(&born_lattice, 4, 0.5, 10, 24, 5.0, HSTEP);
        run.solver.threads = threads;
        let nt = run.contour.nt;
        let (g, s) = run.solve(&mut KPointHubbardHolstein::with_cross(&model_c, nt, HSTEP));
        (cell_particle_number(MATSUBARA, &born_lattice, &g), g, s)
    };
    let (n1, g1, s1) = solve(1);
    let (n2, g2, s2) = solve(2);
    let (dg, ds) = (set_difference(&g1, &g2), set_difference(&s1, &s2));
    eprintln!("H15: threads: n {n1:.9} against {n2:.9}, G {dg:.3e} Sigma {ds:.3e}");
    assert!(
        dg <= 1e-13 && ds <= 1e-13,
        "threads: G {dg:.3e}, Sigma {ds:.3e}"
    );
}

/// Case H16: the conservation of the Hubbard-Holstein run with the cross
/// diagram on the two-site cell of H14 after the quench `U: 1 -> 2` at
/// the constant `g = 0.4`: `N` and `E_0 + E_U + E_ep + E_ph` per cell,
/// the drift is that of the plain `2b + migdal` run.
#[test]
fn h16_cross_diagram_conserves_the_energy_on_the_cell() {
    let (beta, gc) = (5.0, 0.4f64);
    let lattice = folded_cell(Coupling::driven(1.0, 2.0, Drive::step(0.0)), 1.0);
    let model = holstein(&lattice, vec![Coupling::constant(gc); 2], vec![1.0; 2]);
    let run = LatticeRun::with_grid(
        &lattice,
        profile_order(),
        0.5,
        20,
        profile_ntau(),
        beta,
        HSTEP,
    );
    let nt = run.contour.nt;
    let mut drifts = [(0.0f64, 0.0f64); 2];
    for cross in [false, true] {
        let mut hh = if cross {
            KPointHubbardHolstein::with_cross(&model, nt, HSTEP)
        } else {
            KPointHubbardHolstein::new(&model, nt, HSTEP)
        };
        let (g, _) = run.solve(&mut hh);
        let s = phonon_series(&run, &g, hh.migdal());
        let etot: Vec<f64> = (0..=nt)
            .map(|tstp| {
                let e_u = hh_potential_energy(&hh, tstp, &run, &g);
                s.e0[tstp as usize] + e_u + s.e_ep[tstp as usize] + s.e_ph[tstp as usize]
            })
            .collect();
        let (dn, de) = (drift(&s.n, 0, s.n[0]), drift(&etot, 0, s.n[0]));
        eprintln!("H16: cross {cross}: quench: |dN|/N {dn:.3e}, |dE|/N {de:.3e}");
        drifts[cross as usize] = (dn, de);
    }
    // measured on 2026-12-05 with the fixes of H17 and H18 (the
    // polarization and the gauge of the Migdal part on a split cell):
    // release (the solver order 4) plain 1.32e-5 / 3.42e-5; quick plain
    // 8.065e-4 / 1.843e-3, with the diagram 7.694e-4 / 1.747e-3
    let (tol_n, tol_e) = if is_release() {
        (5.0e-5, 1.5e-4)
    } else {
        (4.0e-3, 3.0e-3)
    };
    for (name, (dn, de)) in [("plain", drifts[0]), ("cross", drifts[1])] {
        assert!(dn <= tol_n, "{name}: |dN|/N {dn:.3e}");
        assert!(de <= tol_e, "{name}: |dE|/N {de:.3e}");
    }
    // the drift with the diagram is that of the plain run
    let ratio = drifts[1].1 / drifts[0].1;
    eprintln!("H16: |dE|/N with the diagram against the plain run: {ratio:.3}");
    assert!(
        ratio <= 2.0,
        "|dE|/N with the diagram {ratio:.3} times the plain run"
    );
}

/// Case H17: the total self-energy of the plain Hubbard-Holstein
/// combination (`2b + migdal`) on the split cell of H16 (the quench `U:
/// 1 -> 2` at `t = 0`, `g = 0.4`, the solver order 2) is the second Born
/// part and the Migdal part of the same `G`, each evaluated alone,
/// element by element. Until the fix of 2026-12-05 the Migdal part was
/// accumulated into the total in the cell-periodic gauge and the whole
/// step was transformed back: the second Born part, in the gauge of the
/// solver already, was transformed twice and its off-diagonal
/// site-orbital elements carried wrong phases on a split basis
/// (`src/sigma/migdal.rs`, `KPointMigdal::write`). With the cross diagram
/// the Migdal part is screened by the total polarization and differs from
/// the Migdal approximation alone; H14 and H16 cover that combination.
#[test]
fn h17_combination_is_the_sum_of_its_parts_on_a_split_cell() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let lattice = folded_cell(Coupling::driven(1.0, 2.0, Drive::step(0.0)), 1.0);
    let model = holstein(&lattice, vec![Coupling::constant(0.4); 2], vec![1.0; 2]);
    let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
    let (g, total) = run.solve(&mut KPointHubbardHolstein::new(&model, nt, hstep));
    let ctx = run.ctx();
    let born = fixed(&ctx, &mut KPointSecondBorn::new(&lattice, nt, hstep), &g);
    let migdal = fixed(&ctx, &mut KPointMigdal::new(&model, nt, hstep), &g);
    let mut worst = 0.0f64;
    for k in 0..lattice.nk() {
        for spin in 0..SPIN {
            let i = KPointIdx(k);
            let (t, b, m) = (total.get(i, spin), born.get(i, spin), migdal.get(i, spin));
            let part = |t: &[Complex], b: &[Complex], m: &[Complex]| {
                t.iter()
                    .zip(b)
                    .zip(m)
                    .map(|((t, b), m)| (*t - *b - *m).abs())
                    .fold(0.0, f64::max)
            };
            worst = part(t.mat.raw(), b.mat.raw(), m.mat.raw())
                .max(part(t.ret.raw(), b.ret.raw(), m.ret.raw()))
                .max(part(t.less.raw(), b.less.raw(), m.less.raw()))
                .max(part(t.lmix.raw(), b.lmix.raw(), m.lmix.raw()));
        }
    }
    eprintln!("H17: Sigma against Sigma^2B + Sigma^M {worst:.3e}");
    assert!(
        worst <= 1e-10,
        "the total self-energy against its parts: {worst:.3e}"
    );
}

/// Case H18: the polarization of the Migdal approximation on the split
/// cell of H16 (`U = 0`, the quench `g: 0.2 -> 0.4`, the solver order 2)
/// is the bubble of the total density of the cell: the Matsubara
/// component of `Pi_q` of every mode equals `- g^2 / N` times the sum
/// over the spins and over every pair of sites `i, j` of
/// `e^{- i q (R_i - R_j)} G_{i j} (tau) G_{j i} (beta - tau)` of the
/// Fourier transform of `G`, `R` the cells (`g` the initial coupling).
/// Until the fix of 2026-12-05 the diagonal site-orbitals alone entered
/// the bubble (`src/sigma/migdal.rs`, `KPointMigdal::new`).
#[test]
fn h18_polarization_on_a_split_cell_is_the_bubble_of_the_total_density() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    let (g0, g1) = (0.2f64, 0.4f64);
    let lattice = folded_cell(Coupling::constant(0.0), 1.0);
    let model = holstein(
        &lattice,
        vec![Coupling::driven(g0, g1, Drive::step(0.0)); 2],
        vec![1.0; 2],
    );
    let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
    let mut migdal = KPointMigdal::new(&model, nt, hstep);
    let (g, _) = run.solve(&mut migdal);
    let real = fourier_to_cluster_general(&run, &g);
    let (d, nk, sites) = (real.size2, lattice.nk(), 2 * lattice.nk());
    let grid = lattice.grid();
    let cells: Vec<Vec<f64>> = (0..nk)
        .map(|c| lattice.cartesian(&grid.multi(KPointIdx(c))))
        .collect();
    let mut worst = 0.0f64;
    for q in 0..nk {
        let kq = lattice.k_point(KPointIdx(q));
        let p = migdal.polarization_at(q);
        for m in 0..=ntau as usize {
            let mut sum = Complex::ZERO;
            for spin in 0..SPIN {
                for i in 0..sites {
                    for j in 0..sites {
                        let (ri, rj) = (&cells[i / 2], &cells[j / 2]);
                        let theta: f64 = kq
                            .iter()
                            .zip(ri.iter().zip(rj.iter()))
                            .map(|(x, (a, b))| x * (a - b))
                            .sum();
                        let phase = Complex::new(theta.cos(), -theta.sin());
                        let (x, y) = (i * SPIN + spin, j * SPIN + spin);
                        let a = real.mat.block(m)[x * d + y];
                        let b = real.mat.block(ntau as usize - m)[y * d + x];
                        sum += phase * a * b;
                    }
                }
            }
            let want = Complex::new(-g0 * g0 / nk as f64, 0.0) * sum;
            let got = p.mat.block(m)[0];
            worst = worst.max((got - want).abs());
        }
    }
    eprintln!("H18: Pi_q against the bubble of the total density {worst:.3e}");
    assert!(
        worst <= 1e-12,
        "the polarization against the bubble of the total density: {worst:.3e}"
    );
}

/// The ring of `2 n` sites as `n` cells of two sites on the same position
/// (the gauge of the solver is the cell-periodic gauge): the uniform
/// hopping `- 1`, the on-site `u` and `mu`. The two site-orbitals of a
/// cell are related by the translation of one site, `G^{01}_k = e^{i k}
/// G^{10}_k`, so the bubble `P_q` is not symmetric in the site-orbitals
/// unless `q` is `0` or `pi`: `P^{10}_q = e^{- i q} P^{01}_q`.
fn coincident_cells(n: usize, u: Coupling, mu: f64) -> Lattice {
    let c = Coupling::constant;
    Lattice::new(
        vec![n],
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
                c: c(-1.0),
            },
        ],
        vec![u; 2],
        vec![],
        c(mu),
    )
    .unwrap()
}

/// The k point `k (a) + sign k (b)` of the lattice, `sign` being `- 1`
/// or `1`, componentwise modulo the grid.
fn shifted(lattice: &Lattice, a: usize, sign: i64, b: usize) -> usize {
    let grid = lattice.grid();
    let sum: Vec<i64> = grid
        .multi(KPointIdx(a))
        .iter()
        .zip(grid.multi(KPointIdx(b)))
        .map(|(x, y)| x + sign * y)
        .collect();
    grid.index(&sum).raw()
}

/// The k point `- k (q)` of the lattice.
fn opposite(lattice: &Lattice, q: usize) -> usize {
    let grid = lattice.grid();
    let minus: Vec<i64> = grid.multi(KPointIdx(q)).iter().map(|m| -m).collect();
    grid.index(&minus).raw()
}

/// The Hubbard-Holstein model of the ring of six sites as three cells of
/// two sites on the same position (`coincident_cells`) under the Peierls
/// pulse `E0 = 3`, `omega = 8`, centered at `0.15` of the width `0.07`
/// (`g = 0.4`, `Omega = 1`, `mu = 1`, the solver order 2 on a short
/// grid): under the pulse the state has no inversion symmetry, `D_q`
/// differs from `D_{-q}`, while the bubbles of the three-cell lattice
/// are not symmetric in the site-orbitals; the cases H19 and H20 need
/// both.
fn pulsed_ring(u: Coupling) -> (Holstein, LatticeRun) {
    let pulse = Pulse::new(3.0, 8.0, 0.15, 0.07);
    let lattice = coincident_cells(3, u, 1.0).with_pulse(pulse);
    let nk = lattice.nk();
    let model = holstein(&lattice, vec![Coupling::constant(0.4); nk], vec![1.0; nk]);
    let run = LatticeRun::with_grid(&lattice, 2, 0.5, 6, 16, 5.0, 0.05);
    (model, run)
}

/// `factor` times the phonon propagators `D_q` of the Migdal part on
/// every stored element: the screened propagators, one `1 x 1` bosonic
/// block per mode.
fn screened(migdal: &KPointMigdal, run: &LatticeRun, factor: f64) -> GreenSet {
    let nk = migdal.model().lattice().nk();
    let mut set = GreenSet::from_fn(
        &run.contour,
        SpinLayout::Bosonic { n_orb: 1 },
        nk,
        |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
    );
    let z = Complex::new(factor, 0.0);
    let (nt, ntau) = (run.contour.nt, run.contour.ntau as usize);
    for q in 0..nk {
        let d = migdal.phonon_at(q);
        let o = set.get_mut(KPointIdx(q), 0);
        for m in 0..=ntau {
            o.mat.block_mut(m)[0] = z * d.mat.block(m)[0];
        }
        for t in 0..=nt as usize {
            for m in 0..=t {
                let b = d.ret.idx(t as i64, m as i64);
                o.ret.block_mut(b)[0] = z * d.ret.block(b)[0];
                let b = d.less.idx(m as i64, t as i64);
                o.less.block_mut(b)[0] = z * d.less.block(b)[0];
            }
            for m in 0..=ntau {
                let b = d.lmix.idx(t as i64, m as i64);
                o.lmix.block_mut(b)[0] = z * d.lmix.block(b)[0];
            }
        }
    }
    set
}

/// Case H19: the Migdal self-energy pairs the electron line with the
/// phonon mode consistently with the polarization. The vertex at the
/// first argument of `D_q` carries the density `n_q`, so the line
/// `G_{k + q}` goes with `S_q = g^2 D_q` and the line `G_{k - q}` with
/// `S_{-q}`; until the review of 2026-12-05 the line `G_{k - q}` took
/// `S_q`, the same on a state of inversion symmetry (`D_q = D_{-q}`) and
/// wrong under the Peierls pulse of `pulsed_ring`. The self-energy of a
/// fixed `G` against `i sum_q w_q S_q G_{k + q}` and against
/// `i sum_q w_q S_q G_{k - q}`, both through the kernel of the
/// contraction.
#[test]
fn h19_migdal_self_energy_pairs_the_line_with_the_opposite_mode() {
    let (model, run) = pulsed_ring(Coupling::driven(1.0, 2.0, Drive::step(0.0)));
    let (ctx, lattice) = (run.ctx(), model.lattice());
    let (nt, hstep) = (run.contour.nt, 0.05f64);
    let (nk, s) = (lattice.nk(), lattice.n_site_orbitals());
    let mut migdal = KPointMigdal::new(&model, nt, hstep);
    let (g, _) = run.solve(&mut migdal);
    let mut mg = KPointMigdal::new(&model, nt, hstep);
    let sigma = fixed(&ctx, &mut mg, &g);
    let mut asym = 0.0f64;
    for q in 0..nk {
        let d = mg.phonon_at(q);
        asym = asym.max(max_abs_difference(d, mg.phonon_at(opposite(lattice, q))));
    }
    let scr = screened(&mg, &run, 0.16);
    let pairs: Vec<Pair> = (0..s)
        .flat_map(|a| {
            (0..s).map(move |b| Pair {
                c1: a,
                c2: b,
                a1: 0,
                a2: 0,
                b1: a,
                b2: b,
            })
        })
        .collect();
    let reference = |sign: i64| {
        let mut out = GreenSet::zeros(&run.contour, sigma.layout(), sigma.n_points());
        let weight = Complex::new(lattice.weight(), 0.0);
        for tstp in std::iter::once(MATSUBARA).chain(0..=nt) {
            for k in 0..nk {
                for spin in 0..SPIN {
                    let o = out.get_mut(KPointIdx(k), spin);
                    for q in 0..nk {
                        let sc = scr.get(KPointIdx(q), 0);
                        let gb = g.get(KPointIdx(shifted(lattice, k, sign, q)), spin);
                        bubble2_lines_step(tstp, o, sc, sc, gb, gb, &pairs, weight);
                    }
                }
            }
        }
        out
    };
    let (plus, minus) = (reference(1), reference(-1));
    let (dp, dm) = (
        set_difference(&plus, &sigma),
        set_difference(&minus, &sigma),
    );
    eprintln!(
        "H19: D_q against D_-q {asym:.3e}; Sigma^M against i sum_q S_q G_k+q {dp:.3e}, against i sum_q S_q G_k-q {dm:.3e}"
    );
    assert!(
        asym > 1.0e-8,
        "the pulse does not break the symmetry: D_q against D_-q {asym:.3e}"
    );
    assert!(dp <= 1.0e-12, "Sigma^M against i sum_q S_q G_k+q: {dp:.3e}");
    assert!(
        dm > 1.0e-10,
        "the old pairing is not distinguished: {dm:.3e}"
    );
}

/// Case H20: the cross self-energy is its formula on the lattice of H19
/// (`U = 1` constant),
///
/// ```text
/// Sigma^{cross, a b}_k = i sum_q w_q G^{a b}_{k - q}
///     [ sum_c ( P^{-sigma, a c}_q * S_{-q} ) + sum_c ( S_{-q} * P^{-sigma, c b}_q ) ],
/// ```
///
/// the row of the first bubble and the column of the second, both with
/// the mode `-q`: the self-energy of a fixed `G` against the formula
/// evaluated through the kernels of the library (the bubbles by
/// `bubble1_step`, the convolutions by `conv_mat` and
/// `convolution_timestep`, the contraction by `bubble2_lines_step`) with
/// the phonon propagators of the same evaluation. Until the review of
/// 2026-12-05 the second term took the row `b` of the second bubble and
/// both terms the mode `q`; the two variants are evaluated too and must
/// differ from the self-energy.
#[test]
fn h20_cross_self_energy_is_its_formula_without_inversion_symmetry() {
    let (model, run) = pulsed_ring(Coupling::constant(1.0));
    let ctx = run.ctx();
    let (nt, hstep) = (run.contour.nt, 0.05f64);
    let lattice = model.lattice();
    let (nk, s) = (lattice.nk(), lattice.n_site_orbitals());
    let mut hh = KPointHubbardHolstein::with_cross(&model, nt, hstep);
    let (g, _) = run.solve(&mut hh);
    let mut evaluation = KPointHubbardHolstein::with_cross(&model, nt, hstep);
    let _ = fixed(&ctx, &mut evaluation, &g);
    let sigma = evaluation.sigma_cross().unwrap();
    let steps: Vec<i64> = std::iter::once(MATSUBARA).chain(0..=nt).collect();
    let pairs: Vec<Pair> = (0..s)
        .flat_map(|a| {
            (0..s).map(move |b| Pair {
                c1: a,
                c2: b,
                a1: a,
                a2: b,
                b1: a,
                b2: b,
            })
        })
        .collect();
    let reference = |column: bool, opposite_mode: bool| {
        let empty = |n_orb: usize| {
            GreenSet::from_fn(
                &run.contour,
                SpinLayout::Bosonic { n_orb },
                nk,
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        let (ntau, w) = (run.contour.ntau as usize, lattice.weight());
        // the bubbles P_q of both spins on every step
        let mut bubble = [empty(s), empty(s)];
        for &tstp in &steps {
            for (spin, set) in bubble.iter_mut().enumerate() {
                for q in 0..nk {
                    let p = set.get_mut(KPointIdx(q), 0);
                    clear_step(tstp, p);
                    for k in 0..nk {
                        let (first, second) = (
                            g.get(KPointIdx(k), spin),
                            g.get(KPointIdx(shifted(lattice, k, -1, q)), spin),
                        );
                        bubble1_step(
                            tstp,
                            p,
                            first,
                            first,
                            second,
                            second,
                            &pairs,
                            Complex::new(-w, 0.0),
                        );
                    }
                }
            }
        }
        // the screened propagators S = g^2 D on the diagonal
        let g2 = Complex::new(0.16, 0.0);
        let mut scr = empty(s);
        for q in 0..nk {
            let mode = if opposite_mode {
                opposite(lattice, q)
            } else {
                q
            };
            let d = evaluation.migdal().phonon_at(mode);
            let o = scr.get_mut(KPointIdx(q), 0);
            for m in 0..=ntau {
                let v = g2 * d.mat.block(m)[0];
                for a in 0..s {
                    o.mat.block_mut(m)[a * s + a] = v;
                }
            }
            for t in 0..=nt as usize {
                for m in 0..=t {
                    let b = d.ret.idx(t as i64, m as i64);
                    let v = g2 * d.ret.block(b)[0];
                    for a in 0..s {
                        o.ret.block_mut(b)[a * s + a] = v;
                    }
                    let b = d.less.idx(m as i64, t as i64);
                    let v = g2 * d.less.block(b)[0];
                    for a in 0..s {
                        o.less.block_mut(b)[a * s + a] = v;
                    }
                }
                for m in 0..=ntau {
                    let b = d.lmix.idx(t as i64, m as i64);
                    let v = g2 * d.lmix.block(b)[0];
                    for a in 0..s {
                        o.lmix.block_mut(b)[a * s + a] = v;
                    }
                }
            }
        }
        // the two convolutions and the bracket of U = 1
        let (beta, h, integ) = (ctx.solver.beta, ctx.hstep(), ctx.integ);
        let mut ws = ConvWorkspace::new(s, s, s, s);
        let mut convolve = |tstp: i64, a: &ContourGreen, b: &ContourGreen, c: &mut ContourGreen| {
            if tstp == MATSUBARA {
                conv_mat(&mut c.mat, &a.mat, &b.mat, integ, beta, Sign::Bose);
            } else {
                clear_step(tstp, c);
                convolution_timestep(tstp, c, a, a, None, b, b, integ, beta, h, Some(&mut ws));
            }
        };
        let sums = |f: &[Complex], b: &[Complex], o: &mut [Complex]| {
            for a in 0..s {
                let forward = (0..s).fold(Complex::ZERO, |acc, x| acc + f[a * s + x]);
                for d in 0..s {
                    let backward = (0..s).fold(Complex::ZERO, |acc, x| {
                        acc + if column { b[x * s + d] } else { b[d * s + x] }
                    });
                    o[a * s + d] = forward + backward;
                }
            }
        };
        let mut forward = [empty(s), empty(s)];
        let mut backward = [empty(s), empty(s)];
        let mut bracket = [empty(s), empty(s)];
        for &tstp in &steps {
            for spin in 0..SPIN {
                for q in 0..nk {
                    let i = KPointIdx(q);
                    let (p, sc) = (bubble[spin].get(i, 0), scr.get(i, 0));
                    let f = forward[spin].get_mut(i, 0);
                    convolve(tstp, p, sc, f);
                    let b = backward[spin].get_mut(i, 0);
                    convolve(tstp, sc, p, b);
                    let c = bracket[spin].get_mut(i, 0);
                    for m in 0..=ntau {
                        sums(f.mat.block(m), b.mat.block(m), c.mat.block_mut(m));
                    }
                    for t in 0..=nt as usize {
                        for m in 0..=t {
                            let j = f.ret.idx(t as i64, m as i64);
                            sums(f.ret.block(j), b.ret.block(j), c.ret.block_mut(j));
                            let j = f.less.idx(m as i64, t as i64);
                            sums(f.less.block(j), b.less.block(j), c.less.block_mut(j));
                        }
                        for m in 0..=ntau {
                            let j = f.lmix.idx(t as i64, m as i64);
                            sums(f.lmix.block(j), b.lmix.block(j), c.lmix.block_mut(j));
                        }
                    }
                }
            }
        }
        // the contraction with the line G_{k - q}
        let mut out = GreenSet::zeros(&run.contour, sigma.layout(), sigma.n_points());
        for &tstp in &steps {
            for spin in 0..SPIN {
                for k in 0..nk {
                    let o = out.get_mut(KPointIdx(k), spin);
                    for q in 0..nk {
                        let c = bracket[SPIN - 1 - spin].get(KPointIdx(q), 0);
                        let gb = g.get(KPointIdx(shifted(lattice, k, -1, q)), spin);
                        bubble2_lines_step(tstp, o, c, c, gb, gb, &pairs, Complex::new(w, 0.0));
                    }
                }
            }
        }
        out
    };
    let (formula, rows, mode) = (
        reference(true, true),
        reference(false, true),
        reference(true, false),
    );
    let (df, dr, dm) = (
        set_difference(&formula, sigma),
        set_difference(&rows, sigma),
        set_difference(&mode, sigma),
    );
    eprintln!(
        "H20: Sigma^cross against its formula {df:.3e}; against the row of the second term {dr:.3e}; against the mode q {dm:.3e}"
    );
    assert!(df <= 1.0e-12, "Sigma^cross against its formula: {df:.3e}");
    assert!(
        dr > 1.0e-10 && dm > 1.0e-10,
        "the variants are not distinguished: the row {dr:.3e}, the mode q {dm:.3e}"
    );
}

/// The ring of four cells with the nearest-neighbour bond `V` after the
/// quench `U: 1 -> 2`, or at the constant `U = 1` without a drive.
fn bonded_ring(quench: bool) -> Lattice {
    let u = if quench {
        Coupling::driven(1.0, 2.0, Drive::step(0.0))
    } else {
        Coupling::constant(1.0)
    };
    ring_with_bonds(4, -1.0, u, Coupling::constant(0.5), 1.0)
}

/// The run of `2b+migdal` on `lattice` at `g = 0.4`, with the cross
/// diagram or without it, on the grid of the profile and `threads`
/// threads: the run, the approximation and the phonon observables of the
/// steps with the Green's function.
fn bonded_solve(
    lattice: &Lattice,
    cross: bool,
    threads: usize,
) -> (LatticeRun, KPointHubbardHolstein, GreenSet, PhononSeries) {
    let n = lattice.nk();
    let model = holstein(lattice, vec![Coupling::constant(0.4); n], vec![1.0; n]);
    let mut run = LatticeRun::with_grid(
        lattice,
        profile_order(),
        0.5,
        40,
        profile_ntau(),
        5.0,
        HSTEP,
    );
    run.solver.threads = threads;
    let nt = run.contour.nt;
    let mut hh = if cross {
        KPointHubbardHolstein::with_cross(&model, nt, HSTEP)
    } else {
        KPointHubbardHolstein::new(&model, nt, HSTEP)
    };
    let (g, _) = run.solve(&mut hh);
    let series = phonon_series(&run, &g, hh.migdal());
    (run, hh, g, series)
}

/// The total energy per cell of every step of a bonded run:
/// `E_0 + E_U + E_ep + E_ph`.
fn bonded_energy(
    run: &LatticeRun,
    hh: &KPointHubbardHolstein,
    g: &GreenSet,
    series: &PhononSeries,
) -> Vec<f64> {
    (0..=run.contour.nt)
        .map(|tstp| {
            let e_u = hh_potential_energy(hh, tstp, run, g);
            let i = tstp as usize;
            series.e0[i] + e_u + series.e_ep[i] + series.e_ph[i]
        })
        .collect()
}

/// Case H24 (V21b of the v5 plan): `2b+migdal+cross` takes the non-local
/// bonds through the whole mixed order (`docs/theory/migdal.md`, section
/// 4.2). On the ring of `N = 4` with the nearest-neighbour bond `V`, at
/// `g = 0` the cross self-energy is zero and the run is the second Born
/// run with the bond (short grid), and after the quench `U: 1 -> 2` at
/// the constant `g` the particle number and `E_0 + E_U + E_ep + E_ph` per
/// cell stay at their values at the quench, with the diagram as without
/// it.
#[test]
fn h24_cross_diagram_with_bonds() {
    let (beta, nt, ntau, hstep) = (5.0, 5, 8, 5.0e-2);
    let lattice = bonded_ring(true);
    // g = 0: the second Born run with the bond
    let model = holstein(&lattice, vec![Coupling::constant(0.0); 4], vec![1.0; 4]);
    let run = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
    let (gb, sb) = run.solve(&mut KPointSecondBorn::new(&lattice, nt, hstep));
    let mut hh = KPointHubbardHolstein::with_cross(&model, nt, hstep);
    let (gh, sh) = run.solve(&mut hh);
    let dc = set_norm(hh.sigma_cross().expect("the cross diagram is present"));
    let (dg, ds) = (set_difference(&gh, &gb), set_difference(&sh, &sb));
    eprintln!("H24: limit g = 0 with the bond: G {dg:.3e} Sigma {ds:.3e} cross {dc:.3e}");
    assert!(
        dg <= 1e-14 && ds <= 1e-14 && dc == 0.0,
        "g = 0: G {dg:.3e}, Sigma {ds:.3e}, cross {dc:.3e}"
    );
    // the conservation after the quench, with and without the diagram
    let mut drifts = Vec::new();
    for cross in [false, true] {
        let (run, hh, g, series) = bonded_solve(&lattice, cross, 1);
        let etot = bonded_energy(&run, &hh, &g, &series);
        let (dn, de) = (
            drift(&series.n, 0, series.n[0]),
            drift(&etot, 0, series.n[0]),
        );
        eprintln!("H24: quench with the bond, cross {cross}: |dN|/N {dn:.3e}, |dE|/N {de:.3e}");
        drifts.push((dn, de));
    }
    // measured: quick 8.169e-4 / 2.228e-3 (the solver order 2), release
    // 8.986e-6 / 5.050e-5 (the order 4) with the diagram, 8.649e-4 / 2.418e-3
    // and 1.000e-5 / 5.460e-5 without it; the thresholds are three times the
    // measured values, rounded up
    let (tol_n, tol_e) = if is_release() {
        (2.7e-5, 1.6e-4)
    } else {
        (2.5e-3, 6.7e-3)
    };
    let (dn, de) = drifts[1];
    assert!(dn <= tol_n, "|dN|/N {dn:.3e}");
    assert!(de <= tol_e, "|dE|/N {de:.3e}");
}

/// Case H25 (V21b of the v5 plan): in thermal equilibrium, without a
/// drive, the bonded cross diagram keeps the state stationary: the
/// particle number, the phonon number and the total energy per cell stay
/// at their Matsubara values, with the diagram as without it.
#[test]
fn h25_cross_diagram_with_bonds_equilibrium() {
    let lattice = bonded_ring(false);
    let mut drifts = Vec::new();
    for cross in [false, true] {
        let (run, hh, g, series) = bonded_solve(&lattice, cross, 1);
        let etot = bonded_energy(&run, &hh, &g, &series);
        let (dn, dph, de) = (
            drift(&series.n, 0, series.n[0]),
            drift(&series.n_ph, 0, series.n_ph[0]),
            drift(&etot, 0, series.n[0]),
        );
        eprintln!(
            "H25: equilibrium, cross {cross}: |dN|/N {dn:.3e}, |dn_ph| {dph:.3e}, |dE|/N {de:.3e}"
        );
        drifts.push((dn, dph, de));
    }
    // measured: quick 1.407e-3 / 1.110e-3 / 2.174e-3 (the solver order 2),
    // release 1.048e-5 / 4.246e-5 / 2.311e-5 (the order 4) with the diagram,
    // 1.483e-3 / 1.245e-3 / 2.285e-3 and 1.184e-5 / 5.242e-5 / 2.546e-5
    // without it; the thresholds are three times the measured values, rounded
    // up
    let (tol_n, tol_ph, tol_e) = if is_release() {
        (3.2e-5, 1.3e-4, 7.0e-5)
    } else {
        (4.3e-3, 3.4e-3, 6.6e-3)
    };
    let (dn, dph, de) = drifts[1];
    assert!(dn <= tol_n, "|dN|/N {dn:.3e}");
    assert!(dph <= tol_ph, "|dn_ph| {dph:.3e}");
    assert!(de <= tol_e, "|dE|/N {de:.3e}");
}

/// Case H26 (V21b of the v5 plan): the bonded cross diagram on one and on
/// four threads gives the same `G`, `Sigma` and cross self-energy.
#[test]
fn h26_cross_diagram_with_bonds_threads() {
    let lattice = bonded_ring(true);
    let model = holstein(&lattice, vec![Coupling::constant(0.4); 4], vec![1.0; 4]);
    let solve = |threads: usize| {
        let mut run = LatticeRun::with_grid(&lattice, 2, 0.5, 10, 64, 5.0, HSTEP);
        run.solver.threads = threads;
        let nt = run.contour.nt;
        let mut hh = KPointHubbardHolstein::with_cross(&model, nt, HSTEP);
        let (g, sigma) = run.solve(&mut hh);
        (hh, g, sigma)
    };
    let (first, g1, s1) = solve(1);
    let (second, g2, s2) = solve(4);
    let (dg, ds) = (set_difference(&g1, &g2), set_difference(&s1, &s2));
    let dc = set_difference(
        first.sigma_cross().expect("the cross diagram is present"),
        second.sigma_cross().expect("the cross diagram is present"),
    );
    eprintln!("H26: threads: G {dg:.3e} Sigma {ds:.3e} cross {dc:.3e}");
    assert!(
        dg <= 1e-13 && ds <= 1e-13 && dc <= 1e-13,
        "threads: G {dg:.3e}, Sigma {ds:.3e}, cross {dc:.3e}"
    );
}

/// The names of the combination of V25 of the v5 plan: an electronic
/// approximation of the lattice and the Migdal part, with and without the
/// cross diagram (`docs/theory/migdal.md`, section 9).
const COMBINATIONS: [&str; 6] = [
    "gw+migdal",
    "tpp+migdal",
    "tph+migdal",
    "gw+migdal+cross",
    "tpp+migdal+cross",
    "tph+migdal+cross",
];

/// The electronic approximation `x` of the lattice behind the trait
/// (`gw`, `tpp`, `tph`).
fn lattice_approximation(x: &str, lattice: &Lattice, nt: i64, hstep: f64) -> Box<dyn SelfEnergy> {
    match x {
        "gw" => Box::new(KPointGW::new(lattice, nt, hstep)),
        "tpp" => Box::new(KPointTPP::new(lattice, nt, hstep)),
        "tph" => Box::new(KPointTPH::new(lattice, nt, hstep)),
        other => panic!("no lattice approximation `{other}`"),
    }
}

/// The combination of the name `name` of `[hubbard-holstein]` for `model`.
fn combination(name: &str, model: &Holstein, nt: i64, hstep: f64) -> KPointHubbardHolstein {
    KPointHubbardHolstein::from_name(name, model, nt, hstep)
        .unwrap_or_else(|| panic!("no combination `{name}`"))
}

/// The density per site of the Hubbard-Holstein ring of `n` sites in the
/// Matsubara slot of an undriven run under the name `name` of the
/// combination, on `threads` threads.
#[allow(clippy::too_many_arguments)]
fn combination_density(
    n: usize,
    t: f64,
    u: f64,
    g: f64,
    mu: f64,
    name: &str,
    threads: usize,
) -> (f64, GreenSet, GreenSet) {
    let lattice = ring(n, t, Coupling::constant(u), mu);
    let model = holstein(&lattice, vec![Coupling::constant(g); n], vec![1.0; n]);
    let mut run = LatticeRun::with_grid(&lattice, 4, 0.5, 10, 64, 5.0, HSTEP);
    run.solver.threads = threads;
    let nt = run.contour.nt;
    let mut hh = combination(name, &model, nt, HSTEP);
    let (g, sigma) = run.solve(&mut hh);
    (cell_particle_number(MATSUBARA, &lattice, &g), g, sigma)
}

/// Case H27 (V25 of the v5 plan): the limits of the combinations on the
/// ring of `N = 4`: `U = 0` leaves the Migdal run and `g = 0` the run of
/// the electronic approximation alone, for the six names.
#[test]
fn h27_combination_limits() {
    let (nt, ntau, beta, hstep) = (5, 8, 5.0, 0.05);
    for name in COMBINATIONS {
        let x = name.strip_suffix("+cross").unwrap_or(name);
        let x = x.strip_suffix("+migdal").unwrap();
        // U = 0: the Migdal run
        let free = ring(4, -1.0, Coupling::constant(0.0), 1.0);
        let run = LatticeRun::with_grid(&free, 2, 0.5, nt, ntau, beta, hstep);
        let model = holstein(&free, vec![Coupling::constant(0.4); 4], vec![1.0; 4]);
        let (gm, sm) = run.solve(&mut KPointMigdal::new(&model, nt, hstep));
        let (gh, sh) = run.solve(&mut combination(name, &model, nt, hstep));
        let (dgm, dsm) = (set_difference(&gh, &gm), set_difference(&sh, &sm));
        // g = 0: the electronic approximation alone
        let lattice = ring(4, -1.0, Coupling::driven(1.0, 2.0, Drive::step(0.0)), 1.0);
        let run_x = LatticeRun::with_grid(&lattice, 2, 0.5, nt, ntau, beta, hstep);
        let model_x = holstein(&lattice, vec![Coupling::constant(0.0); 4], vec![1.0; 4]);
        let (gx, sx) = run_x.solve(lattice_approximation(x, &lattice, nt, hstep).as_mut());
        let (ghx, shx) = run_x.solve(&mut combination(name, &model_x, nt, hstep));
        let (dgx, dsx) = (set_difference(&ghx, &gx), set_difference(&shx, &sx));
        eprintln!(
            "H27: {name}: U = 0: G {dgm:.3e} Sigma {dsm:.3e}; g = 0: G {dgx:.3e} Sigma {dsx:.3e}"
        );
        assert!(
            dgm <= 1e-13 && dsm <= 1e-13,
            "{name}: U = 0: G {dgm:.3e}, Sigma {dsm:.3e}"
        );
        assert!(
            dgx <= 1e-13 && dsx <= 1e-13,
            "{name}: g = 0: G {dgx:.3e}, Sigma {dsx:.3e}"
        );
    }
}

/// Case H28 (V25 of the v5 plan): the conservation of the combinations on
/// the ring of `N = 4` after the quench `U: 1 -> 2` at the constant
/// `g = 0.4`: `N` and `E_0 + E_U + E_ep + E_ph` per cell stay at their
/// values at the quench for the six names, at the level of `2b+migdal`
/// and `2b+migdal+cross`; the same quench from a
/// polarized state (a Zeeman field switched off with the quench)
/// conserves `S^z`, which the spin-symmetric quench cannot see.
#[test]
fn h28_combination_conserves_the_energy() {
    let (beta, gc) = (5.0, 0.4f64);
    for polarized in [false, true] {
        let zeeman = if polarized {
            Coupling::driven(0.3, 0.0, Drive::step(0.0))
        } else {
            Coupling::constant(0.0)
        };
        let lattice = ring(4, -1.0, Coupling::driven(1.0, 2.0, Drive::step(0.0)), 1.0)
            .with_zeeman(vec![zeeman])
            .unwrap();
        let model = holstein(&lattice, vec![Coupling::constant(gc); 4], vec![1.0; 4]);
        let run = LatticeRun::with_grid(
            &lattice,
            profile_order(),
            0.5,
            40,
            profile_ntau(),
            beta,
            HSTEP,
        );
        let nt = run.contour.nt;
        for name in COMBINATIONS
            .into_iter()
            .chain(["2b+migdal", "2b+migdal+cross"])
        {
            let mut hh = combination(name, &model, nt, HSTEP);
            let (g, _) = run.solve(&mut hh);
            let s = phonon_series(&run, &g, hh.migdal());
            let etot: Vec<f64> = (0..=nt)
                .map(|tstp| {
                    let e_u = hh_potential_energy(&hh, tstp, &run, &g);
                    s.e0[tstp as usize] + e_u + s.e_ep[tstp as usize] + s.e_ph[tstp as usize]
                })
                .collect();
            let (dn, de) = (drift(&s.n, 0, s.n[0]), drift(&etot, 0, s.n[0]));
            let sz: Vec<f64> = (0..=nt).map(|tstp| cell_spin(tstp, &lattice, &g)).collect();
            let dsz = drift(&sz, 0, s.n[0]);
            // the polarized state carries a spin: the drift of `S^z` is
            // measured on a non-zero value
            if polarized {
                assert!(
                    sz[0].abs() > 1.0e-2,
                    "{name}: S^z {:+.3e} at the quench",
                    sz[0]
                );
            }
            eprintln!(
                "H28: {name}, polarized {polarized}: |dN|/N {dn:.3e}, |dE|/N {de:.3e}, |dS^z|/N {dsz:.3e}"
            );
            // measured: quick |dN|/N at most 1.19e-3, |dE|/N 3.16e-3,
            // |dS^z|/N 9.4e-5; release 1.81e-5, 5.76e-5, 1.16e-6 (`2b+migdal`:
            // 9.0e-6, 5.0e-5, 6.6e-7); the thresholds are three times the
            // measured values, rounded up
            let (tol_n, tol_e, tol_sz) = if is_release() {
                (5.5e-5, 1.75e-4, 3.5e-6)
            } else {
                (3.6e-3, 9.5e-3, 3.0e-4)
            };
            assert!(dn <= tol_n, "{name}: |dN|/N {dn:.3e}");
            assert!(de <= tol_e, "{name}: |dE|/N {de:.3e}");
            assert!(dsz <= tol_sz, "{name}: |dS^z|/N {dsz:.3e}");
        }
    }
}

/// Case H29 (V25 of the v5 plan): the cross diagram is the term of the
/// order `U g^2` under GW and under the ladders too. On the atom and on
/// the dimer at `mu = 0.3` the mixed difference of the density error
/// against the exact diagonalization per `U g^2` has the baseline of H11
/// without the cross diagram and loses the order `U g^2` with it.
#[test]
fn h29_combination_mixed_term() {
    let (mu, m) = (0.3, 8usize);
    for x in ["gw", "tpp", "tph"] {
        let plain = format!("{x}+migdal");
        let with = format!("{x}+migdal+cross");
        for (geometry, n, t) in [("atom", 1usize, 0.0), ("dimer", 2, -0.3)] {
            let error = |u: f64, g: f64, cross: bool| {
                let name = if cross { &with } else { &plain };
                combination_density(n, t, u, g, mu, name, 1).0 - hh_exact_density(n, t, u, g, mu, m)
            };
            let (mut worst_base, mut worst_cross) = (0.0f64, 0.0f64);
            for u in [0.1, 0.05] {
                for g in [0.1, 0.05] {
                    let mixed = |cross: bool| {
                        (error(u, g, cross) - error(u, 0.0, cross) - error(0.0, g, cross)
                            + error(0.0, 0.0, cross))
                            / (u * g * g)
                    };
                    let (base, cross) = (mixed(false), mixed(true));
                    eprintln!(
                        "H29: {x} {geometry} U {u:.2} g {g:.2}: E / (U g^2) base {base:+.3e} cross {cross:+.3e}"
                    );
                    worst_base = worst_base.max(base.abs());
                    worst_cross = worst_cross.max(cross.abs());
                }
            }
            eprintln!(
                "H29: {x} {geometry}: worst |E / (U g^2)| base {worst_base:.3e} cross {worst_cross:.3e}"
            );
            // measured (quick and release alike): the atom base 1.570, 1.567,
            // 1.532 and cross 3.6e-2, 3.4e-2, 6.6e-2 for `gw`, `tpp`, `tph`;
            // the dimer base 3.3e-2 and cross 9.4e-3, 1.03e-2, 9.4e-3 (H11:
            // 1.58 and 2.3e-2, 3.3e-2 and 9.8e-3); the thresholds are those
            // of H11, the atom's cross bound at three times the measured
            let (base_min, cross_max) = if n == 1 {
                (1.0, 0.2)
            } else {
                (1.0e-2, 0.5 * worst_base)
            };
            assert!(
                worst_base > base_min,
                "{x} {geometry}: the baseline misses the term ({worst_base:.3e})"
            );
            assert!(
                worst_cross < cross_max,
                "{x} {geometry}: the cross diagram leaves {worst_cross:.3e}"
            );
        }
    }
}

/// Case H30 (V25 of the v5 plan): one and four threads give the same `G`
/// and `Sigma` for the combination with the cross diagram of GW and of
/// each ladder.
#[test]
fn h30_combination_threads() {
    for x in ["gw", "tpp", "tph"] {
        let name = format!("{x}+migdal+cross");
        let (n1, g1, s1) = combination_density(4, -1.0, 1.0, 0.4, 1.0, &name, 1);
        let (n4, g4, s4) = combination_density(4, -1.0, 1.0, 0.4, 1.0, &name, 4);
        let (dg, ds) = (set_difference(&g1, &g4), set_difference(&s1, &s4));
        eprintln!("H30: {name}: n {n1:.9} against {n4:.9}, G {dg:.3e} Sigma {ds:.3e}");
        assert!(
            dg <= 1e-13 && ds <= 1e-13,
            "{name}: threads: G {dg:.3e}, Sigma {ds:.3e}"
        );
    }
}
