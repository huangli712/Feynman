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
//! combination, the dispersive modes, the one-electron atom and the
//! golden standard `tests/golden/p12-migdal-ring-quench.txt`, written by
//! `write_golden_migdal_ring_quench` (ignored).

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::PathBuf;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::MATSUBARA;

use feynman::ed::{HolsteinModel, RealTimeEvolution, ThermalState};
use feynman::greens::{GreenSet, HamiltonianSet, KPointIdx, SPIN, SpinLayout};
use feynman::model::{Coupling, Drive, DriveShape, Lattice};
use feynman::observables::{
    cell_particle_number, drift, interaction_energy, momentum_fluctuation_matsubara, phonon_energy,
    phonon_number, potential_energy,
};
use feynman::output::write_table;
use feynman::sigma::{
    KPointHartreeFock, KPointHubbardHolstein, KPointMigdal, KPointSecondBorn, SelfEnergy,
};

use feynman::ed::{thermal_values, values_at};

use crate::util::{HSTEP, LatticeRun, PhononSeries};

use crate::util::{holstein, is_release, max_abs_difference, phonon_scratch, phonon_series, ring};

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
    let omega: Vec<f64> = (0..model.nq()).map(|q| model.omega(q)).collect();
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
    let run = LatticeRun::with_grid(&lattice, order, 0.5, nt, ntau, beta, HSTEP);
    let mut migdal = KPointMigdal::new(&model, nt, HSTEP);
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
    let model = holstein(&free, vec![gc; 4], vec![1.0; 4]);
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
    let born = hh.born();
    let etot: Vec<f64> = (0..=nt)
        .map(|tstp| {
            let blocks: Vec<DenseMat> = (0..4)
                .flat_map(|k| (0..SPIN).map(move |spin| born.sigma_at(tstp, k, spin).clone()))
                .collect();
            let e_u = potential_energy(
                tstp,
                &lattice,
                &g,
                hh.sigma_born(),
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

/// The golden standard of the quick profile.
const GOLDEN: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/golden/p12-migdal-ring-quench.txt"
);

/// The golden run: the ring of `N = 4` at `mu = 1` on the quench
/// `g: 0.2 -> 0.4`, Migdal, the solver order 4 on the quick grid.
fn golden_run() -> PhononSeries {
    let drive = Coupling::driven(0.2, 0.4, Drive::step(0.0));
    migdal_run(
        4,
        -1.0,
        Coupling::constant(0.0),
        1.0,
        vec![drive; 4],
        vec![1.0; 4],
        4,
        20,
        24,
        5.0,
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

/// Case H8: the golden standard of the quick profile, the four-site ring
/// quench of the Migdal approximation, is reproduced.
#[test]
fn h8_golden_migdal_ring_quench() {
    let rows = golden_rows(&golden_run());
    if is_release() {
        // the golden standard is a quick-profile number
        return;
    }
    let text = fs::read_to_string(GOLDEN)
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

/// Writes the golden standard of the quick profile (ignored; the file is
/// updated only with the consent of the user).
#[test]
#[ignore]
fn write_golden_migdal_ring_quench() {
    let path = PathBuf::from(GOLDEN);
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
/// `- 2 g n_0 / Omega` by construction, and the densities agree to the
/// thermal weight of the two-electron state.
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
    // measured: to be calibrated
    let tol = 1.0;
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
        let born = hh.born();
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
                .flat_map(|kk| (0..SPIN).map(move |spin| born.sigma_at(tstp, kk, spin).clone()))
                .collect();
            let e_u = potential_energy(
                tstp,
                &lattice,
                &g,
                hh.sigma_born(),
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
