//
// Project : QuYuan (曲院)
// File    : tests/tr_pes.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the photoemission intensity
//

//! The acceptance cases of the photoemission intensity (W2 of
//! `.omo/plans/feynman-v3-capabilities.md`;
//! `docs/acceptance/v2-contracts.md`, section 6): `tr_pes.txt` is the
//! probe-weighted correlation function of the lesser component, integrated
//! over the two arguments independently with the Hann probe envelope.
//! In equilibrium it is the occupied spectrum convolved with the window
//! kernel; its frequency integral is the probe-weighted mean of the
//! occupation `n_k (t)` on the window, which reduces to `n_k` in the
//! stationary case.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::f64::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};

use kadanoffbaym::complex::Complex;

use feynman::config::{Config, Diag, Model, Overrides, Preset};

use feynman::config::{parse, resolve};
use feynman::run::execute;

use crate::util::{golden_path, read_table, scratch};

/// The free ring of two cells with the hopping `- 0.25` at `mu = 0` (the
/// poles `- 1 / 2` and `1 / 2`, unsaturated at `beta = 5`) on the spectrum
/// grid of `tests/spectrum.rs` (100 steps of `0.05`, 128 Matsubara
/// intervals, the order 4), with the intensity at the probe step `T = 50`
/// on the window `S = 20` (the padded length `256 >= 4 S + 2`, the
/// spacing `0.49`, a grid point within `0.01` of each pole) and the
/// occupations.
const FREE_RING: &str = "[lattice]\nnk = [2]\n\
                         hopping = [{ oi = 0, oj = 0, r = [1], t = -0.25 }]\nmu = 0.0\n\
                         [solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\norder = 4\n\
                         threads = 2\n[observables]\nlist = [\"tr_pes\", \"momentum_density\"]\n\
                         [observables.tr_pes]\nt = [50]\nwindow = 20\nnfft = 256\n";

/// Resolves `text` as `model` with the output directory `dir`.
fn config_model(text: &str, dir: &Path, model: Model) -> Result<Config, Vec<Diag>> {
    resolve(
        &parse(text).unwrap(),
        model,
        Preset::Default,
        &Overrides {
            threads: None,
            output_dir: Some(dir.display().to_string()),
        },
    )
}

/// Runs `text` as `model` into a fresh directory and returns the
/// directory with the files written.
fn run_into(model: Model, text: &str, name: &str) -> PathBuf {
    let dir = scratch(name);
    execute(&config_model(text, &dir, model).unwrap(), &mut |_| {}).unwrap();
    dir
}

/// The Hann envelope of the half-length `window` at the step offset `a`.
fn envelope(a: i64, window: i64) -> f64 {
    0.5 * (1.0 + (PI * a.unsigned_abs() as f64 / window as f64).cos())
}

/// The discrete window kernel of the Hann envelope of the half-length
/// `window` on the steps `hstep`:
/// `K (omega) = hstep | sum_a w_a e^{i omega a hstep} |^2 / (2 pi sum_a w_a^2)`.
fn kernel(omega: f64, window: i64, hstep: f64) -> f64 {
    let mut fourier = Complex::ZERO;
    let mut norm = 0.0;
    for a in -window..=window {
        let theta = omega * a as f64 * hstep;
        fourier += Complex::new(theta.cos(), theta.sin()).scale(envelope(a, window));
        norm += envelope(a, window).powi(2);
    }
    hstep * fourier.abs_sqr() / (2.0 * PI * norm)
}

/// The spin-summed occupation `n_k (t)` of the k point `k` at the library
/// step `tstp` from `momentum_density.txt` of a lattice of `nk` k points.
fn n_k(momentum: &[Vec<f64>], nk: usize, tstp: i64, k: usize) -> f64 {
    let first = tstp as usize * nk * 2 + 2 * k;
    momentum[first][3] + momentum[first + 1][3]
}

/// The probe-weighted mean of the occupation `n_k (t)` on the window of
/// the half-length `window` about the probe step `t`:
/// `sum_a w_a^2 n_k (t + a) / sum_a w_a^2`.
fn probe_mean(momentum: &[Vec<f64>], nk: usize, t: i64, window: i64, k: usize) -> f64 {
    let (mut sum, mut norm) = (0.0f64, 0.0f64);
    for a in -window..=window {
        let weight = envelope(a, window).powi(2);
        sum += weight * n_k(momentum, nk, t + a, k);
        norm += weight;
    }
    sum / norm
}

/// Case P1 (equilibrium): on the free ring the intensity of a k point is
/// its occupation times the window kernel about its pole,
/// `I (k, omega) = 2 f (xi_k) K (omega - xi_k)` with
/// `xi_k = - 1 / 2, 1 / 2`, and its maximum lies at the grid point
/// nearest to the pole (the frequency axis is the one of the step,
/// `2 pi k / (nfft h)`).
#[test]
fn p1_free_ring_is_the_occupied_kernel() {
    let dir = run_into(Model::Lattice, FREE_RING, "p1-free-ring");
    let text = fs::read_to_string(dir.join("tr_pes.txt")).unwrap();
    assert_eq!(text.lines().next(), Some("# t k orb omega I"));
    let rows = read_table(&dir.join("tr_pes.txt"));
    assert_eq!(rows.len(), 2 * 256);
    let domega = 2.0 * PI / (256.0 * 0.05);
    let poles = [-0.5, 0.5];
    let f = |eps: f64| 1.0 / (1.0 + (5.0 * eps).exp());
    let (mut worst, mut nearest) = (0.0f64, 0.0f64);
    for (k, &pole) in poles.iter().enumerate() {
        let block = &rows[256 * k..256 * (k + 1)];
        assert!(
            block
                .iter()
                .all(|r| r[0] == 2.5 && r[1] == k as f64 && r.len() == 5)
        );
        // the ascending axis, one spacing apart
        assert!(block.windows(2).all(|w| w[0][3] < w[1][3]));
        let mut peak = (f64::NAN, f64::NEG_INFINITY);
        for (p, row) in block.iter().enumerate() {
            assert!(
                (row[3] - domega * (p as f64 - 127.0)).abs() <= 1e-12,
                "{}",
                row[3]
            );
            let expected = 2.0 * f(pole) * kernel(row[3] - pole, 20, 0.05);
            worst = worst.max((row[4] - expected).abs());
            assert!(row[4] >= -1e-15, "{}", row[4]);
            if row[4] > peak.1 {
                peak = (row[3], row[4]);
            }
        }
        eprintln!(
            "P1: k {k}: the pole {pole}, the maximum at omega {} with I {}",
            peak.0, peak.1
        );
        nearest = nearest.max((peak.0 - pole).abs());
    }
    eprintln!(
        "P1: |I - 2 f K| {worst:.3e}, the maximum within {nearest:.3e} of the pole (half a spacing {:.3e})",
        0.5 * domega
    );
    assert!(worst <= 1e-8, "{worst:.3e}");
    assert!(nearest <= 0.5 * domega + 1e-12, "{nearest:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case P2 (sum rule): the frequency integral of the intensity of a k
/// point is the probe-weighted mean of `n_k (t)` on the window, and on
/// the stationary free ring that mean is `n_k (T)` itself to the accuracy
/// of the run.
#[test]
fn p2_integral_is_the_probe_weighted_occupation() {
    let dir = run_into(Model::Lattice, FREE_RING, "p2-sum-rule");
    let rows = read_table(&dir.join("tr_pes.txt"));
    let momentum = read_table(&dir.join("momentum_density.txt"));
    assert_eq!(momentum.len(), 101 * 2 * 2);
    let domega = 2.0 * PI / (256.0 * 0.05);
    let (mut worst, mut stationary) = (0.0f64, 0.0f64);
    for k in 0..2 {
        let integral: f64 = rows[256 * k..256 * (k + 1)]
            .iter()
            .map(|r| r[4] * domega)
            .sum();
        let mean = probe_mean(&momentum, 2, 50, 20, k);
        let now = n_k(&momentum, 2, 50, k);
        worst = worst.max((integral - mean).abs());
        stationary = stationary.max((mean - now).abs());
        eprintln!(
            "P2: k {k}: integral {integral:.15}, probe-weighted mean {mean:.15}, n_k (T) {now:.15}"
        );
    }
    eprintln!("P2: |integral - mean| {worst:.3e}, |mean - n_k (T)| {stationary:.3e}");
    assert!(worst <= 1e-13, "{worst:.3e}");
    assert!(stationary <= 1e-6, "{stationary:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// The interaction quench `U: 0 -> 2` at `t = 0` in the `4 x 4` square
/// lattice at half filling, in the second Born approximation (the example
/// `configs/lattice-tr-arpes.toml`), with the intensity of four k points
/// at the probe step `T = 10` on the window `S = 4`.
const QUENCH: &str = "[lattice]\napproximation = \"2b\"\nnk = [4, 4]\n\
                      hopping = [{ oi = 0, oj = 0, r = [1, 0], t = -1.0 }, \
                      { oi = 0, oj = 0, r = [0, 1], t = -1.0 }]\nu = [0.0]\nmu = 0.0\n\
                      [[lattice.drive]]\ntarget = \"u.0\"\nv1 = 2.0\nt0 = 0.0\n\
                      [solver]\nnt = 20\nntau = 32\ntmax = 1.0\nbeta = 10.0\norder = 4\n\
                      threads = 2\n[observables]\nlist = [\"tr_pes\", \"momentum_density\"]\n\
                      [observables.tr_pes]\nt = [10]\nwindow = 4\nnfft = 64\nk = [0, 5, 10, 15]\n";

/// Case P3 (after a drive): the sum rule still holds with the
/// probe-weighted mean of `n_k (t)`; the difference between the
/// frequency integral and the instantaneous occupation `n_k (T)` is
/// recorded, not asserted.
#[test]
fn p3_quenched_ring_keeps_the_sum_rule() {
    let dir = run_into(Model::Lattice, QUENCH, "p3-quench");
    let rows = read_table(&dir.join("tr_pes.txt"));
    let momentum = read_table(&dir.join("momentum_density.txt"));
    assert_eq!(momentum.len(), 21 * 16 * 2);
    let selected = [0usize, 5, 10, 15];
    let domega = 2.0 * PI / (64.0 * 0.05);
    let (mut worst, mut lag) = (0.0f64, 0.0f64);
    for (n, &k) in selected.iter().enumerate() {
        let block = &rows[64 * n..64 * (n + 1)];
        assert!(block.iter().all(|r| r[1] == k as f64 && r[0] == 0.5));
        let integral: f64 = block.iter().map(|r| r[4] * domega).sum();
        let mean = probe_mean(&momentum, 16, 10, 4, k);
        let now = n_k(&momentum, 16, 10, k);
        worst = worst.max((integral - mean).abs());
        lag = lag.max((integral - now).abs());
        eprintln!(
            "P3: k {k}: integral {integral:.12}, probe-weighted mean {mean:.12}, n_k (T) {now:.12}"
        );
    }
    eprintln!("P3: |integral - mean| {worst:.3e}, max |integral - n_k (T)| {lag:.3e} (recorded)");
    assert!(worst <= 1e-13, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// The path of the golden standard `stem` of a fixed grid: the same file
/// in both profiles.
fn golden_of(stem: &str) -> PathBuf {
    golden_path("placeholder").with_file_name(format!("{stem}.txt"))
}

/// The free atom (V20 of the v5 plan): one site with the on-site energy
/// `- 0.5` at `mu = 0` (the pole `- 1 / 2`, unsaturated at `beta = 5`),
/// on the grid of `FREE_RING`, with the intensity at the probe step
/// `T = 50` on the window `S = 20`.
const FREE_ATOM: &str = "[cluster]\nsites = 1\nonsite = [-0.5]\nmu = 0.0\n\
                         [solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\norder = 4\n\
                         threads = 2\n[observables]\nlist = [\"tr_pes\"]\n\
                         [observables.tr_pes]\nt = [50]\nwindow = 20\nnfft = 256\n";

/// Case P4 (V20, a cluster): `tr_pes.txt` of the free atom is the golden
/// standard `v5-tr-pes-atom` (a fixed grid: the same file in both
/// profiles), `# t site orb omega I`; its intensity is
/// `2 f (xi) K (omega - xi)` about the pole `xi = - 1 / 2` with the
/// window kernel of P1, and its frequency integral is the occupation
/// `n_i (T)` of the site-orbital: the moment of the intensity is the
/// occupation.
#[test]
fn p4_free_atom_is_the_occupied_kernel() {
    let dir = run_into(Model::Cluster, FREE_ATOM, "p4-free-atom");
    let text = fs::read_to_string(dir.join("tr_pes.txt")).unwrap();
    assert_eq!(text.lines().next(), Some("# t site orb omega I"));
    let rows = read_table(&dir.join("tr_pes.txt"));
    assert_eq!(rows.len(), 256);
    assert!(
        rows.iter()
            .all(|r| r.len() == 5 && r[0] == 2.5 && r[1] == 0.0 && r[2] == 0.0)
    );
    let domega = 2.0 * PI / (256.0 * 0.05);
    let pole = -0.5f64;
    let f = 1.0 / (1.0 + (5.0 * pole).exp());
    let mut worst = 0.0f64;
    let mut peak = (f64::NAN, f64::NEG_INFINITY);
    for row in &rows {
        let expected = 2.0 * f * kernel(row[3] - pole, 20, 0.05);
        worst = worst.max((row[4] - expected).abs());
        if row[4] > peak.1 {
            peak = (row[3], row[4]);
        }
    }
    let nearest = (peak.0 - pole).abs();
    let integral: f64 = rows.iter().map(|r| r[4] * domega).sum();
    let density = read_table(&dir.join("density.txt"));
    let now = density[50][1];
    eprintln!(
        "P4: |I - 2 f K| {worst:.3e}, the maximum at omega {} (within {nearest:.3e} of the pole, half a spacing {:.3e}), the integral {integral:.15} against n_i (T) {now:.15}",
        peak.0,
        0.5 * domega
    );
    let golden = fs::read_to_string(golden_of("v5-tr-pes-atom")).unwrap();
    assert_eq!(text, golden);
    assert!(worst <= 1e-8, "{worst:.3e}");
    assert!(nearest <= 0.5 * domega + 1e-12, "{nearest:.3e}");
    assert!(
        (integral - now).abs() <= 1e-13,
        "{:.3e}",
        (integral - now).abs()
    );
    let _ = fs::remove_dir_all(&dir);
}

/// Writes the golden standard of the free atom (ignored): `cargo test
/// --test tr_pes write_golden_tr_pes_atom -- --ignored`.
#[test]
#[ignore]
fn write_golden_tr_pes_atom() {
    let dir = run_into(Model::Cluster, FREE_ATOM, "p4-golden");
    fs::copy(dir.join("tr_pes.txt"), golden_of("v5-tr-pes-atom")).unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// Case P5 (V20, a Kanamori table): the two-orbital atom of the Kanamori
/// example (`configs/kanamori-2b.toml`) under the second Born, a
/// stationary run: `# t site orb omega I` with one block of frequencies
/// per site-orbital, and the frequency integral of a block is the
/// probe-weighted mean of the occupation `n_i (t)` of `density.txt` on
/// the window (the sum rule of P2); `orbs` selects the site-orbitals;
/// and `k` is refused on the cluster tables.
#[test]
fn p5_kanamori_atom_sum_rule() {
    let text = String::from(
        "[kanamori]\napproximation = \"2b\"\nsites = 1\norbitals = 2\n\
         onsite = [0.0, 0.0]\nu = [2.0, 2.0]\nup = [1.2, 1.2]\nj = [0.3, 0.3]\n\
         mu = 1.5\n[solver]\nnt = 20\nntau = 48\ntmax = 1.0\nbeta = 10.0\norder = 4\n\
         threads = 2\n[observables]\nlist = [\"tr_pes\"]\n\
         [observables.tr_pes]\nt = [10]\nwindow = 4\nnfft = 128\n",
    );
    let dir = run_into(Model::Kanamori, &text, "p5-kanamori");
    let rows = read_table(&dir.join("tr_pes.txt"));
    let density = read_table(&dir.join("density.txt"));
    assert_eq!(rows.len(), 2 * 128);
    assert!(
        rows.iter()
            .all(|r| r.len() == 5 && r[0] == 0.5 && r[1] == 0.0)
    );
    assert!(rows[..128].iter().all(|r| r[2] == 0.0));
    assert!(rows[128..].iter().all(|r| r[2] == 1.0));
    let domega = 2.0 * PI / (128.0 * 0.05);
    let mut worst = 0.0f64;
    for (i, block) in rows.chunks(128).enumerate() {
        let integral: f64 = block.iter().map(|r| r[4] * domega).sum();
        // the probe-weighted mean of n_i (t) on the window
        let (mut sum, mut norm) = (0.0f64, 0.0f64);
        for a in -4..=4 {
            let weight = envelope(a, 4).powi(2);
            sum += weight * density[(10 + a) as usize][1 + i];
            norm += weight;
        }
        let mean = sum / norm;
        eprintln!(
            "P5: site-orbital {i}: the integral {integral:.15}, the probe-weighted mean {mean:.15}"
        );
        worst = worst.max((integral - mean).abs());
    }
    eprintln!("P5: |integral - mean| {worst:.3e}");
    assert!(worst <= 1e-13, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
    // `orbs` selects the site-orbitals
    let selected = text.replacen("nfft = 128\n", "nfft = 128\norbs = [1]\n", 1);
    let dir = run_into(Model::Kanamori, &selected, "p5-orbs");
    let rows = read_table(&dir.join("tr_pes.txt"));
    assert_eq!(rows.len(), 128);
    assert!(rows.iter().all(|r| r[2] == 1.0));
    let _ = fs::remove_dir_all(&dir);
    // `k` is not taken on the cluster tables
    for (model, table) in [
        (Model::Cluster, FREE_ATOM),
        (Model::Kanamori, text.as_str()),
    ] {
        let with_k = table.replacen("window = ", "k = [0]\nwindow = ", 1);
        let diags = resolve(
            &parse(&with_k).unwrap(),
            model,
            Preset::Default,
            &Overrides::default(),
        )
        .unwrap_err();
        assert!(
            diags
                .iter()
                .any(|d| d.path == "observables.tr_pes.k"
                    && d.message == "a cluster has no k points"),
            "{with_k}"
        );
    }
}
