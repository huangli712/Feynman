//
// Project : QuYuan (曲院)
// File    : tests/spectrum.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the spectral function and the bond current
//

//! The acceptance cases of the time-resolved spectral function and of
//! the bond current (`docs/acceptance/p14-cases.md`): the peaks and the
//! sum rule of a free run, the golden standards of the spectrum of the
//! dimer and of the Migdal phonon, the integrated bond current of a
//! dimer with the quench of an on-site energy against the exact
//! density difference and against the densities of the run.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;

use feynman::ed::{HubbardModel, RealTimeEvolution};
use feynman::greens::{GreenSet, KPointIdx, cluster_index};
use feynman::model::{Cluster, Coupling, Drive, gregory_integral};
use feynman::observables::{Spectrum, bond_currents, frequencies, spectral_function};

use feynman::output::write_table;
use feynman::sigma::{HartreeFock, KPointMigdal, SecondBorn};

use kadanoffbaym::observables::density_matrix;

use crate::util::{HSTEP, LatticeRun, Run, holstein, ring};

/// The index of the only k point of a cluster.
const K: KPointIdx = KPointIdx(0);

/// The golden standards (the spectrum grid is the same in both test
/// profiles).
const GOLDEN_DIMER: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/golden/p14-spectrum-dimer.txt"
);

const GOLDEN_PHONON: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/golden/p14-spectrum-phonon.txt"
);

/// The error curve of the bond current (report).
const ERROR_DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/docs/acceptance/approximation-error/p14"
);

/// The spectrum grid: the run of `NT = 100` steps, the average step
/// `T = 50`, the window `S = 40` and the padded length `N = 256`.
const NT: i64 = 100;

const T_AVG: i64 = 50;

const WINDOW: usize = 40;

const NFFT: usize = 256;

/// The spectrum of the block of a cluster on the spectrum grid.
fn spectrum_of(g: &GreenSet) -> Spectrum {
    spectral_function(g.get(K, 0), T_AVG, WINDOW, NFFT, HSTEP)
}

/// The atom with the on-site energy `eps` and the on-site `u` at `mu`,
/// no hopping.
fn atom(eps: Coupling, u: Coupling, mu: Coupling) -> Cluster {
    Cluster::new(1, 1, vec![eps], vec![], vec![u], vec![], mu).unwrap()
}

/// The Hubbard dimer: the on-site energies `eps`, the hopping `t`, the
/// on-site `u` on both sites, `mu`, no `V`.
fn dimer(eps: Vec<Coupling>, t: Coupling, u: Coupling, mu: Coupling) -> Cluster {
    Cluster::new(2, 1, eps, vec![(0, 1, t)], vec![u; 2], vec![], mu).unwrap()
}

/// The spectrum of the free run of `cluster` on the spectrum grid.
fn free_spectrum(cluster: &Cluster) -> (Run, GreenSet, Spectrum) {
    let run = Run::with_grid(cluster, 4, 0.5, NT, 24, 5.0, HSTEP);
    let mut hf = HartreeFock::new(cluster, NT);
    let (g, _) = run.solve(&mut hf);
    let s = spectrum_of(&g);
    (run, g, s)
}

/// The frequency of the largest diagonal element `a` of the spectrum on
/// the positive (`sign` 1) or negative (`sign` -1) half of the grid, and
/// the integral of the element over that half.
fn half_peak(s: &Spectrum, a: usize, sign: i64) -> (f64, f64) {
    let (mut best, mut value, mut sum) = (f64::NAN, f64::NEG_INFINITY, 0.0);
    for (omega, mat) in s.omega.iter().zip(&s.a) {
        if *omega * sign as f64 >= 0.0 {
            let x = mat.get(a, a).re;
            sum += x * s.domega;
            if x > value {
                value = x;
                best = *omega;
            }
        }
    }
    (best, sum)
}

/// The golden rows of a spectrum: every fourth frequency from the first
/// non-negative one, `omega` and the requested elements `(a, b)`.
fn golden_rows(s: &Spectrum, elements: &[(usize, usize)]) -> Vec<Vec<f64>> {
    s.omega
        .iter()
        .zip(&s.a)
        .enumerate()
        .filter(|(i, _)| *i >= NFFT / 2 && (*i - NFFT / 2).is_multiple_of(4))
        .map(|(_, (omega, mat))| {
            let mut row = vec![*omega];
            row.extend(elements.iter().map(|&(a, b)| mat.get(a, b).re));
            row
        })
        .collect()
}

/// Compares the rows of a table with its golden standard.
fn check_golden(path: &str, rows: &[Vec<f64>]) {
    let text = fs::read_to_string(path).expect("the golden standard is missing: run write_golden");
    let expected: Vec<Vec<f64>> = text
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), expected.len(), "the number of rows of {path}");
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!(
        "golden standard {}: reproduced to {worst:.3e}",
        Path::new(path).file_name().unwrap().display()
    );
    assert!(worst <= 1e-12, "{path}: {worst:.3e}");
}

/// Case S1: the free atom `eps = 1` at `mu = 0`: the peak of the
/// spectrum of the site lies at `omega = 1` within half a frequency
/// spacing and the sum rule holds.
#[test]
fn s1_free_atom_peak_and_sum_rule() {
    let cluster = atom(
        Coupling::constant(1.0),
        Coupling::constant(0.0),
        Coupling::constant(0.0),
    );
    let (_, _, s) = free_spectrum(&cluster);
    let peak = s.peak(cluster_index(0, 0, 1, 0), -1.0);
    let sum = s.moment(cluster_index(0, 0, 1, 0), cluster_index(0, 0, 1, 0), -1.0);
    eprintln!(
        "S1: peak {peak:.4} (eps 1, the spacing {:.4}), sum rule {sum:.3e}",
        s.domega
    );
    assert!((peak - 1.0).abs() <= 0.5 * s.domega, "{peak:.4}");
    assert!((sum - 1.0).abs() <= 1e-6, "{sum:.3e}");
}

/// Case S2: the free dimer `t = 2` (`eps = +-2`) at `mu = 0`: the local
/// spectrum has two peaks at `+-2` with the weight `1 / 2` each, the
/// eigenbasis spectra have the weight 1, and the sum rule holds.
#[test]
fn s2_free_dimer_peaks_and_weights() {
    let cluster = dimer(
        vec![Coupling::constant(0.0); 2],
        Coupling::constant(2.0),
        Coupling::constant(0.0),
        Coupling::constant(0.0),
    );
    let (_, _, s) = free_spectrum(&cluster);
    let (a0, a1) = (cluster_index(0, 0, 1, 0), cluster_index(1, 0, 1, 0));
    let (peak_plus, weight_plus) = half_peak(&s, a0, 1);
    let (peak_minus, weight_minus) = half_peak(&s, a0, -1);
    let (mut sum, mut eigen) = (0.0, [0.0; 2]);
    for mat in &s.a {
        let (x00, x11, x01) = (mat.get(a0, a0).re, mat.get(a1, a1).re, mat.get(a0, a1).re);
        sum += x00 * s.domega;
        eigen[0] += 0.5 * (x00 + x11 - 2.0 * x01) * s.domega;
        eigen[1] += 0.5 * (x00 + x11 + 2.0 * x01) * s.domega;
    }
    eprintln!(
        "S2: peaks {peak_minus:.4} / {peak_plus:.4} (eps -2 / +2), weights {weight_minus:.6} / {weight_plus:.6}, eigenbasis weights {} / {}, sum rule {sum:.3e}",
        eigen[0], eigen[1]
    );
    assert!((peak_plus - 2.0).abs() <= 0.5 * s.domega, "{peak_plus:.4}");
    assert!(
        (peak_minus + 2.0).abs() <= 0.5 * s.domega,
        "{peak_minus:.4}"
    );
    assert!((weight_plus - 0.5).abs() <= 1e-2 && (weight_minus - 0.5).abs() <= 1e-2);
    assert!((eigen[0] - 1.0).abs() <= 1e-6 && (eigen[1] - 1.0).abs() <= 1e-6);
    assert!((sum - 1.0).abs() <= 1e-6, "{sum:.3e}");
}

/// Case S6 (W7, `docs/acceptance/v3-index.md`): the spectral function of
/// the free run against the Lehmann poles of the exact solution: the
/// dimer at `U = 0` with the on-site energies `0.3` and `- 0.2`, the
/// hopping `2` and `mu = 0.1` (stationary; the two poles are four units
/// apart, resolved by the window); every exact pole of a site with a
/// merged weight above `0.01` carries a peak of the run within half a
/// frequency spacing, and the weights of each site sum to one.
#[test]
fn s6_free_peaks_at_the_lehmann_poles() {
    let cluster = dimer(
        vec![Coupling::constant(0.3), Coupling::constant(-0.2)],
        Coupling::constant(2.0),
        Coupling::constant(0.0),
        Coupling::constant(0.1),
    );
    let (_, _, s) = free_spectrum(&cluster);
    let model = HubbardModel::new(2, vec![0.3, -0.2], vec![(0, 1, 2.0)], vec![0.0; 2], 0.1);
    let evolution = RealTimeEvolution::new(&model, &model, 5.0);
    // the one-particle levels of the dimer, `0.05 +- sqrt (0.0625 + 4)`, less `mu`
    let levels = [0.05 - 4.0625f64.sqrt() - 0.1, 0.05 + 4.0625f64.sqrt() - 0.1];
    for a in [cluster_index(0, 0, 1, 0), cluster_index(1, 0, 1, 0)] {
        let mut poles = evolution.poles(&model, a);
        let total: f64 = poles.iter().map(|p| p.1).sum();
        assert!(
            (total - 1.0).abs() < 1e-12,
            "the weights sum to {total:.12}"
        );
        // merge the degenerate poles (the two transitions to the same level)
        poles.sort_by(|x, y| x.0.partial_cmp(&y.0).expect("ordered"));
        let mut merged: Vec<(f64, f64)> = Vec::new();
        for (energy, weight) in poles {
            match merged.last_mut() {
                Some(last) if (last.0 - energy).abs() < 1e-9 => last.1 += weight,
                _ => merged.push((energy, weight)),
            }
        }
        let strong: Vec<(f64, f64)> = merged.iter().copied().filter(|p| p.1 > 0.01).collect();
        assert_eq!(strong.len(), 2, "two resolved poles per site");
        for &(energy, weight) in &strong {
            let exact_level = levels
                .iter()
                .copied()
                .min_by(|x, y| (x - energy).abs().partial_cmp(&(y - energy).abs()).unwrap())
                .expect("the nearest level");
            assert!((energy - exact_level).abs() < 1e-10, "pole {energy}");
            // the largest element of the run within three spacings of the pole
            let (mut best, mut value) = (f64::NAN, f64::NEG_INFINITY);
            for (omega, mat) in s.omega.iter().zip(&s.a) {
                let x = mat.get(a, a).re;
                if (omega - energy).abs() <= 3.0 * s.domega && x > value {
                    value = x;
                    best = *omega;
                }
            }
            eprintln!(
                "S6: site {a}: exact pole {energy:.4} (weight {weight:.6}), peak of the run {best:.4}"
            );
            assert!(
                (best - energy).abs() <= 0.5 * s.domega + 1e-12,
                "pole {energy}: peak {best}"
            );
        }
    }
}

/// The golden run of the Migdal phonon: the ring of `N = 4` k points,
/// `g = 0.3`, `Omega = 1`, on the spectrum grid, order 4.
fn phonon_spectrum() -> Spectrum {
    let lattice = ring(4, -1.0, Coupling::constant(0.0), 1.0);
    let model = holstein(&lattice, vec![Coupling::constant(0.3); 4], vec![1.0; 4]);
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, NT, 24, 5.0, HSTEP);
    let mut migdal = KPointMigdal::new(&model, NT, HSTEP);
    run.solve(&mut migdal);
    spectral_function(migdal.phonon_at(0), T_AVG, WINDOW, NFFT, HSTEP)
}

/// Case S3: the golden standards of the spectrum of the free dimer of S2
/// and of the Migdal phonon are reproduced (the spectrum grid is the same
/// in both test profiles).
#[test]
fn s3_golden_spectra() {
    let cluster = dimer(
        vec![Coupling::constant(0.0); 2],
        Coupling::constant(2.0),
        Coupling::constant(0.0),
        Coupling::constant(0.0),
    );
    let (_, _, s) = free_spectrum(&cluster);
    let (a0, a1) = (cluster_index(0, 0, 1, 0), cluster_index(1, 0, 1, 0));
    check_golden(
        GOLDEN_DIMER,
        &golden_rows(&s, &[(a0, a0), (a1, a1), (a0, a1)]),
    );
    let p = phonon_spectrum();
    check_golden(GOLDEN_PHONON, &golden_rows(&p, &[(0, 0)]));
}

/// The dimer with the quench of the on-site energy of the site `0`,
/// `0 -> 0.5` at `t = 0`, the hopping `1`, the on-site `u` and the
/// chemical potential `mu`.
fn quench_dimer(u: f64, mu: f64) -> Cluster {
    dimer(
        vec![
            Coupling::driven(0.0, 0.5, Drive::step(0.0)),
            Coupling::constant(0.0),
        ],
        Coupling::constant(1.0),
        Coupling::constant(u),
        Coupling::constant(mu),
    )
}

/// The exact-diagonalization evolution of the dimer of `quench_dimer`:
/// the quenched model and the evolution from the thermal state of the
/// initial one at `beta`.
fn ed_evolution(u: f64, mu: f64, beta: f64) -> (HubbardModel, RealTimeEvolution) {
    let hopping = vec![(0, 1, 1.0)];
    let model0 = HubbardModel::new(2, vec![0.0; 2], hopping.clone(), vec![u; 2], mu);
    let model1 = HubbardModel::new(2, vec![0.5, 0.0], hopping, vec![u; 2], mu);
    let evolution = RealTimeEvolution::new(&model0, &model1, beta);
    (model1, evolution)
}

/// The density `n_i (t)` of the site `i` of the run (the spin sum).
fn site_density(g: &GreenSet, tstp: i64, i: usize) -> f64 {
    let rho = density_matrix(g.get(K, 0), tstp);
    (0..2)
        .map(|s| {
            rho.get(cluster_index(i, 0, 1, s), cluster_index(i, 0, 1, s))
                .re
        })
        .sum()
}

/// The bond-current case of the dimer with the quench of the on-site
/// energy: the run of the second Born on `nt = 40` steps (order 4), the
/// integrated current into the site `0` against the density change of
/// the run and of the exact evolution; the error curve is written to
/// `name`. Returns the two worst deviations.
fn bond_case(u: f64, name: &str) -> (f64, f64) {
    let (nt, beta, mu) = (40i64, 5.0, u / 2.0);
    let cluster = quench_dimer(u, mu);
    let run = Run::with_grid(&cluster, 4, 0.5, nt, 24, beta, HSTEP);
    let mut born = SecondBorn::new(&cluster, nt, HSTEP);
    let (g, _) = run.solve(&mut born);
    let h = cluster.one_particle(&run.contour);
    // the current into the site 0 on the KB steps: the opposite of the
    // current `J_{0 -> 1}` of the only bond
    let mut e = vec![0.0; nt as usize + 2];
    let mut currents = vec![0.0; nt as usize + 1];
    for tstp in 0..=nt {
        let bonds = bond_currents(&g, &h, 2, 1, tstp);
        assert_eq!(bonds.len(), 1, "one bond");
        assert_eq!((bonds[0].0, bonds[0].1), (0, 1));
        currents[tstp as usize] = bonds[0].2;
        e[tstp as usize + 1] = -bonds[0].2;
    }
    let integrated = gregory_integral(&e, HSTEP, nt, 4);
    let (model, evolution) = ed_evolution(u, mu, beta);
    let n0_exact = |t: f64| {
        (0..2)
            .map(|s| evolution.density(&model, 0, s, t))
            .sum::<f64>()
    };
    let n0_start = n0_exact(0.0);
    let mut text = String::from("# case t observable approximation reference difference\n");
    let (mut worst_run, mut worst_exact) = (0.0f64, 0.0f64);
    for tstp in 0..=nt {
        let t = tstp as f64 * HSTEP;
        let change = site_density(&g, tstp, 0) - site_density(&g, 0, 0);
        let reference = n0_exact(t) - n0_start;
        let value = integrated[tstp as usize + 1];
        worst_run = worst_run.max((value - change).abs());
        worst_exact = worst_exact.max((value - reference).abs());
        text.push_str(&format!(
            "{name} {t:.2} integrated_current_0 {value:.12} {reference:.12} {:.12}\n",
            value - reference
        ));
        text.push_str(&format!(
            "{name} {t:.2} current_0 {:.12} {:.12} {:.12}\n",
            currents[tstp as usize], 0.0, 0.0
        ));
    }
    fs::create_dir_all(ERROR_DIR).unwrap();
    fs::write(Path::new(ERROR_DIR).join(format!("{name}.txt")), text).unwrap();
    (worst_run, worst_exact)
}

/// Case S4: the dimer at `U = 0` with the quench of the on-site energy:
/// the integrated bond current equals the density change of the run and
/// the exact one.
#[test]
fn s4_bond_current_free_dimer() {
    let (worst_run, worst_exact) = bond_case(0.0, "dimer-eps-quench-u0");
    eprintln!("S4: |integrated - run| {worst_run:.3e}, |integrated - exact| {worst_exact:.3e}");
    // measured: 3.597e-8 / 6.760e-8 in both profiles
    assert!(worst_run <= 1e-6, "{worst_run:.3e}");
    assert!(worst_exact <= 1e-4, "{worst_exact:.3e}");
}

/// Case S5: the dimer at `U = 2`: the continuity equation of the run; the
/// error against the exact density difference is asserted at 1.5 times the
/// documented value, its curve is written for the report.
#[test]
fn s5_bond_current_correlated_dimer() {
    let (worst_run, worst_exact) = bond_case(2.0, "dimer-eps-quench-u2");
    eprintln!(
        "S5: |integrated - run| {worst_run:.3e}, |integrated - exact| {worst_exact:.3e} (report)"
    );
    // measured: 9.776e-6 / 4.059e-2 in both profiles (the truncation
    // error of the correlated propagation; the approximation error of the
    // second Born against the exact evolution)
    assert!(worst_run <= 2e-5, "{worst_run:.3e}");
    // measured: 4.059e-2 in both profiles (docs/acceptance/p14-cases.md, S5)
    assert!(worst_exact <= 1.5 * 4.059e-2, "{worst_exact:.3e}");
}

/// Writes the golden standards (ignored; the files are updated only with
/// the consent of the user).
#[test]
#[ignore]
fn write_golden() {
    let cluster = dimer(
        vec![Coupling::constant(0.0); 2],
        Coupling::constant(2.0),
        Coupling::constant(0.0),
        Coupling::constant(0.0),
    );
    let (_, _, s) = free_spectrum(&cluster);
    let (a0, a1) = (cluster_index(0, 0, 1, 0), cluster_index(1, 0, 1, 0));
    let dir = Path::new(GOLDEN_DIMER).parent().unwrap();
    fs::create_dir_all(dir).unwrap();
    write_table(
        Path::new(GOLDEN_DIMER),
        &["omega", "a00", "a11", "a01"],
        &golden_rows(&s, &[(a0, a0), (a1, a1), (a0, a1)]),
    )
    .unwrap();
    let p = phonon_spectrum();
    write_table(
        Path::new(GOLDEN_PHONON),
        &["omega", "a_d"],
        &golden_rows(&p, &[(0, 0)]),
    )
    .unwrap();
    // the frequency grid is a convention of the module: it is checked
    // here once against its closed form
    let f = frequencies(NFFT, HSTEP);
    assert_eq!(f.len(), NFFT);
    assert!(
        (f[0] + std::f64::consts::PI / (2.0 * HSTEP)
            - std::f64::consts::PI / (NFFT as f64 * HSTEP))
            .abs()
            < 1e-12
    );
}
