//
// Project : QuYuan (曲院)
// File    : tests/optical.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the optical conductivity
//

//! The acceptance cases of the optical conductivity of the v2 contract
//! (`docs/acceptance/v2-contracts.md`, section 9; S14): a free ring of
//! eight cells and the same ring under the interaction quench
//! `U: 0 -> 1`, on the spectrum grid of `tests/tr_arpes.rs`. The kernel
//! itself, its free limit, the reverse test without the diamagnetic term
//! and the current operator are the unit tests of
//! `src/observables/optical.rs` (S13).
//!
//! V11 of the v4 plan (`docs/theory/optical.md`, sections 6, 9 and 10):
//! the column of the axis and the second axis (S14-6), the reference
//! cell with coupled bands and its unverified Drude estimate (S14-7),
//! the cluster against the lattice of its Gamma point (S14-8), a key
//! vector along `y` (S14-9) and the f-sum of the Hartree ring (S14-10).
//!
//! V14 of the v4 plan (`docs/theory/optical.md`, section 12): the
//! conserving response by finite differences of a probe of the vector
//! potential against the bubble file at `U = 0` (S14-11), the
//! weak-coupling order against the exact Lehmann kernel of the Hubbard
//! dimer (S14-12), the cluster against the lattice of its Gamma point
//! (S14-13), the threads (S14-14), the analytic kernel of the stationary
//! free reference and the Kanamori table.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use std::path::PathBuf;

use kadanoffbaym::complex::Complex;

use feynman::config::Config;
use feynman::config::Diag;
use feynman::config::Model;
use feynman::config::{Overrides, Preset};
use feynman::ed::{HubbardModel, SectorModel, ThermalState};
use feynman::observables::WindowShape;
use feynman::run::RunReport;

use feynman::config::{parse, resolve};
use feynman::run::execute;

use feynman::ed::eigh_symmetric;
use feynman::observables::conductivity_shaped;

use util::{read_table, scratch};

/// The directory of the golden standards.
const GOLDEN_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/golden");

/// The real-time step of the grids.
const H: f64 = 0.05;

/// The padded length of the transforms.
const NFFT: usize = 256;

/// The time `T h = 2.5` of the probe step `T = 50`.
const T0_TIME: f64 = 2.5;

/// A free ring of eight cells with the hopping `- 0.5` at `mu = 0`
/// (`eps_k = - cos (2 pi k / 8)`) on the spectrum grid of
/// `tests/tr_arpes.rs` (100 steps of `0.05`, the order 4, 128 Matsubara
/// intervals, `beta = 5`); lines 1-11, the `[solver]` table is the open
/// table afterwards.
const RING: &str = "[lattice]\nnk = [8]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -0.5 }]\n\
                    mu = 0.0\n[solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\n\
                    order = 4\nthreads = 2\n";

/// The ring under the interaction quench `U: 0 -> u` at `t = 0`, the
/// second Born approximation in momentum space, on the grid of `RING`.
fn quench(u: f64) -> String {
    format!(
        "[lattice]\napproximation = \"2b\"\nnk = [8]\n\
         hopping = [{{ oi = 0, oj = 0, r = [1], t = -0.5 }}]\nu = [0.0]\nmu = 0.0\n\
         [[lattice.drive]]\ntarget = \"u.0\"\nv1 = {u}\nt0 = 0.0\n\
         [solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\norder = 4\nthreads = 2\n"
    )
}

/// The `[observables]` tables: the optical conductivity at the probe
/// step `T = 50` with the window `window` and the padded length `N = 256`,
/// and the momentum density of the run for the diamagnetic term.
fn tables(window: usize) -> String {
    format!(
        "[observables]\nlist = [\"momentum_density\", \"optical_conductivity\"]\n\
         [observables.optical_conductivity]\nt = [50]\nwindow = {window}\nnfft = 256\n"
    )
}

/// Resolves `text` as the `model` with the output directory `dir` and
/// `threads` threads.
fn config_of(
    model: Model,
    text: &str,
    dir: &Path,
    threads: Option<usize>,
) -> Result<Config, Vec<Diag>> {
    resolve(
        &parse(text).unwrap(),
        model,
        Preset::Default,
        &Overrides {
            threads: threads.map(|n| n.to_string()),
            output_dir: Some(dir.display().to_string()),
        },
    )
}

/// Resolves `text` as the lattice model with the output directory `dir`
/// and `threads` threads.
fn config(text: &str, dir: &Path, threads: Option<usize>) -> Result<Config, Vec<Diag>> {
    config_of(Model::Lattice, text, dir, threads)
}

/// Runs `text` into `dir`.
fn run(text: &str, dir: &Path, threads: Option<usize>) {
    execute(&config(text, dir, threads).unwrap(), &mut |_| {}).unwrap();
}

/// Runs `text` into `dir` as the cluster model.
fn cluster_run(text: &str, dir: &Path) {
    execute(
        &config_of(Model::Cluster, text, dir, None).unwrap(),
        &mut |_| {},
    )
    .unwrap();
}

/// The band energy `eps_k = - cos (2 pi k / 8)` of the ring; its
/// curvature along the ring is `- eps_k`.
fn band(k: usize) -> f64 {
    -(2.0 * PI * k as f64 / 8.0).cos()
}

/// The diamagnetic term `K = sum_k w_k n_k (- eps_k)` at the time `t`
/// from the momentum density of the run (the spin sum per k point).
fn diamagnetic_term(dir: &Path, t: f64) -> f64 {
    let rows = read_table(&dir.join("momentum_density.txt"));
    (0..8)
        .map(|k| {
            let n: f64 = rows
                .iter()
                .filter(|r| r[0] == t && r[1] == k as f64)
                .map(|r| r[3])
                .sum();
            n * (-band(k)) / 8.0
        })
        .sum()
}

/// The rows `# t axis omega ReSigma ImSigma` of
/// `optical_conductivity.txt` of the probe step along the first axis, at
/// the time `2.5` with ascending frequencies.
fn optical(dir: &Path) -> Vec<Vec<f64>> {
    let rows = read_table(&dir.join("optical_conductivity.txt"));
    assert!(
        rows.iter()
            .all(|r| r[0] == T0_TIME && r.len() == 5 && r[1] == 0.0)
    );
    assert!(rows.windows(2).all(|w| w[0][2] < w[1][2]));
    rows
}

/// The one-sided f-sum integral of the rows within the band
/// `lo < omega <= hi`, `(2 / pi) int Re sigma d omega`, on the grid: the
/// sum of `Re sigma` times `d omega / pi` with the half weight of the
/// last row (the Nyquist frequency of the grid), doubled as the real
/// part is even.
fn weight(rows: &[Vec<f64>], lo: f64, hi: f64) -> f64 {
    let last = rows.last().map(|r| r[2]);
    let sum: f64 = rows
        .iter()
        .filter(|r| r[2] > lo && r[2] <= hi)
        .map(|r| {
            let half = if Some(r[2]) == last { 0.5 } else { 1.0 };
            r[3] * half
        })
        .sum();
    2.0 * sum / (NFFT as f64 * H)
}

/// Case S14-1: the stationary free ring carries the Drude row: `omega = 0`
/// with `ReSigma = 0` and `ImSigma = D = K`, the diamagnetic term of the
/// momentum density of the run, and a regular part vanishing on the
/// `128` positive frequencies (the Kubo bubble of a free band is zero;
/// what is left is the accuracy of the run).
#[test]
fn s14_1_free_ring_drude_row() {
    let dir = scratch("s14-1");
    run(&format!("{RING}{}", tables(20)), &dir, None);
    let rows = optical(&dir);
    assert_eq!(rows.len(), 129);
    let d = diamagnetic_term(&dir, T0_TIME);
    assert_eq!(rows[0][2], 0.0);
    assert_eq!(rows[0][3], 0.0);
    eprintln!("S14-1: D {} against K {d}", rows[0][4]);
    assert!((rows[0][4] - d).abs() <= 1e-13, "{} {d}", rows[0][4]);
    let most = rows[1..]
        .iter()
        .flat_map(|r| &r[3..])
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    eprintln!("S14-1: the regular part at the worst frequency {most:.3e}");
    assert!(most <= 1e-7, "{most:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case S14-2: the run under the interaction quench has no Drude row,
/// the `128` positive frequencies only; the lowest frequencies carry the
/// Drude-like peak of the metallic ring as the window kernel, nothing is
/// subtracted. The one-sided f-sum integral of the file is recorded
/// against the diamagnetic term `K (T)`: the discrete integral closes on
/// the internal full grid, where it is the zero-delay sample of the
/// kernel (the unit tests of `src/observables/optical.rs`); from the
/// positive rows alone it misses the zero-frequency row,
/// `K - (d omega / pi) Re sigma~ (0)`, which the contract writes in the
/// stationary limit only. With `drude = true` (V11, section 6 of the
/// theory) the report of the interacting run carries the unverified
/// estimate of the time grid for the probe step `T = 50`, at
/// `eta = 1 / (T h) = 0.4` and at its half; no Drude row is written.
#[test]
fn s14_2_quenched_ring_has_no_drude_row() {
    let dir = scratch("s14-2");
    let text = format!("{}{}drude = true\n", quench(1.0), tables(20));
    let estimates = report(&text, &dir, None).drude_estimates;
    let rows = optical(&dir);
    assert_eq!(rows.len(), 128);
    assert!(
        rows.iter()
            .all(|r| r[2] > 0.0 && r[3].is_finite() && r[4].is_finite())
    );
    let k_term = diamagnetic_term(&dir, T0_TIME);
    let sum = weight(&rows, 0.0, f64::INFINITY);
    let top = rows.iter().fold((0.0, f64::NEG_INFINITY), |best, r| {
        if r[3] > best.1 { (r[2], r[3]) } else { best }
    });
    eprintln!(
        "S14-2: one-sided integral {sum:.12} against K {k_term:.12} (the zero-frequency row is absent; the deficit (d omega / pi) Re sigma~ (0) is {}); Re sigma peaks at omega {} with {}",
        k_term - sum,
        top.0,
        top.1
    );
    assert_eq!(estimates.len(), 1);
    assert_eq!((estimates[0].t, estimates[0].axis), (50, 0));
    assert!(
        (estimates[0].eta - 0.4).abs() < 1e-15,
        "{}",
        estimates[0].eta
    );
    assert!(estimates[0].value.is_finite() && estimates[0].half.is_finite());
    eprintln!(
        "S14-2: the unverified Drude estimate of the quenched ring at eta = 0.4: {} and at its half: {} (the halving of eta moves it by {}); no Drude row is written",
        estimates[0].value,
        estimates[0].half,
        (estimates[0].value - estimates[0].half).abs()
    );
    assert!(sum.is_finite() && sum > 0.0, "{sum:.15e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case S14-3: the doubling of the window: the spectral weight of `Re
/// sigma` in the fixed band `0.5 < omega <= 3` at the windows `20` and
/// `40` (recorded).
#[test]
fn s14_3_window_doubling() {
    let mut weights = Vec::new();
    for window in [20usize, 40] {
        let dir = scratch(&format!("s14-3-{window}"));
        run(&format!("{}{}", quench(1.0), tables(window)), &dir, None);
        let rows = optical(&dir);
        weights.push(weight(&rows, 0.5, 3.0));
        let _ = fs::remove_dir_all(&dir);
    }
    eprintln!("S14-3: the weight in the band 0.5..3 at the windows 20 and 40: {weights:?}");
    assert!(weights.iter().all(|w| w.is_finite()));
}

/// Case S14-4: thread equivalence: one thread and four threads give the
/// same file, byte for byte.
#[test]
fn s14_4_thread_equivalence() {
    let (one, four) = (scratch("s14-4-1"), scratch("s14-4-4"));
    let text = format!("{}{}", quench(1.0), tables(20));
    run(&text, &one, Some(1));
    run(&text, &four, Some(4));
    let a = fs::read(one.join("optical_conductivity.txt")).unwrap();
    let b = fs::read(four.join("optical_conductivity.txt")).unwrap();
    assert_eq!(a, b);
    let _ = fs::remove_dir_all(&one);
    let _ = fs::remove_dir_all(&four);
}

/// The golden standard of the example `configs/lattice-optical.toml`.
fn golden() -> PathBuf {
    Path::new(GOLDEN_DIR).join("v2-optical-conductivity-lattice.txt")
}

/// The example `configs/lattice-optical.toml` (the quick preset, two
/// threads) run into `dir`.
fn run_example(dir: &Path) {
    let text = fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/configs/lattice-optical.toml"
    ))
    .unwrap();
    execute(&config(&text, dir, Some(2)).unwrap(), &mut |_| {}).unwrap();
}

/// Writes the golden standard of the optical conductivity of the example
/// (ignored; the grid of the cases).
#[test]
#[ignore]
fn write_golden_optical() {
    let dir = scratch("golden-optical");
    run_example(&dir);
    fs::copy(dir.join("optical_conductivity.txt"), golden()).unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// Case S14-5: the golden standard of the example is reproduced: the
/// probe steps `T = 8` and `T = 12` (half filling, `U: 0 -> 2`), `128`
/// positive frequencies each and no Drude row.
#[test]
fn s14_5_golden_standard() {
    let dir = scratch("golden-optical-check");
    run_example(&dir);
    let (rows, expected) = (
        read_table(&dir.join("optical_conductivity.txt")),
        read_table(&golden()),
    );
    assert_eq!(rows.len(), 256);
    // the probe times `8 h = 0.4` and `12 h = 0.6` to the rounding
    assert!((rows[0][0] - 0.4).abs() <= 1e-15);
    assert!((rows[128][0] - 0.6).abs() <= 1e-15);
    assert!(rows.iter().all(|r| r[2] > 0.0));
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!("golden standard v2-optical-conductivity-lattice.txt: reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Runs `text` into `dir` and returns the report of the run.
fn report(text: &str, dir: &Path, threads: Option<usize>) -> RunReport {
    execute(&config(text, dir, threads).unwrap(), &mut |_| {}).unwrap()
}

/// The solver table of the cases of V11: `nt` steps on `[0, 2.5]` with
/// the order 4, 64 Matsubara intervals and `beta = 5`, two threads.
fn solver(nt: usize) -> String {
    format!("[solver]\nnt = {nt}\nntau = 64\ntmax = 2.50\nbeta = 5.0\norder = 4\nthreads = 2\n")
}

/// The optical conductivity of the cases of V11: the probe step `t` with
/// the window `window` and the padded length `128`, along the `axes`;
/// `drude = true` and the window `shape` when given.
fn optics(axes: &str, t: usize, window: usize, drude: bool, shape: Option<&str>) -> String {
    let mut text = format!(
        "[observables]\nlist = [\"optical_conductivity\"]\n\
         [observables.optical_conductivity]\nt = [{t}]\nwindow = {window}\nnfft = 128\n\
         axis = {axes}\n"
    );
    if drude {
        text.push_str("drude = true\n");
    }
    if let Some(shape) = shape {
        text.push_str(&format!("window_shape = \"{shape}\"\n"));
    }
    text
}

/// The square lattice of `4 x 4` cells with the hoppings `tx` along `x`
/// and `ty` along `y` at `mu = 0`, on the grid of `nt` steps.
fn square(tx: f64, ty: f64, nt: usize) -> String {
    format!(
        "[lattice]\nnk = [4, 4]\n\
         hopping = [{{ oi = 0, oj = 0, r = [1, 0], t = {tx} }}, \
         {{ oi = 0, oj = 0, r = [0, 1], t = {ty} }}]\n\
         mu = 0.0\n{}",
        solver(nt)
    )
}

/// The reference cell of `docs/theory/optical.md` (section 6): two sites
/// of a cell at `0` and `1` with the levels `- 0.4` and `0.3`, joined by
/// the hopping `- 0.6` at `mu = 0` (the gap `1.389`), as a lattice of
/// one cell, on the grid of `nt` steps.
fn cell(nt: usize) -> String {
    format!(
        "[lattice]\nnk = [1]\nbasis = [[0.0], [1.0]]\nonsite = [-0.4, 0.3]\n\
         hopping = [{{ oi = 0, oj = 1, r = [0], t = -0.6 }}]\n\
         mu = 0.0\n{}",
        solver(nt)
    )
}

/// The cluster of the reference cell: the hopping carries the key vector
/// `r`, on the grid of `nt` steps.
fn dimer(r: &str, nt: usize) -> String {
    format!(
        "[cluster]\nsites = 2\nonsite = [-0.4, 0.3]\n\
         hopping = [{{ i = 0, j = 1, r = {r}, t = -0.6 }}]\n\
         mu = 0.0\n{}",
        solver(nt)
    )
}

/// The rows of `optical_conductivity.txt` along the axis.
fn along(dir: &Path, axis: usize) -> Vec<Vec<f64>> {
    let rows = read_table(&dir.join("optical_conductivity.txt"));
    assert!(rows.iter().all(|r| r.len() == 5));
    rows.iter()
        .filter(|r| r[1] == axis as f64)
        .cloned()
        .collect()
}

/// The largest absolute difference of two tables of the same shape, the
/// column of the axis excluded.
fn difference(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .enumerate()
        .filter(|(i, _)| i % 5 != 1)
        .map(|(_, (x, y))| (x - y).abs())
        .fold(0.0, f64::max)
}

/// The ring at the interaction `u` in the Hartree approximation, on the
/// grid of `RING`.
fn hartree(u: f64) -> String {
    format!(
        "[lattice]\napproximation = \"hf\"\nnk = [8]\n\
         hopping = [{{ oi = 0, oj = 0, r = [1], t = -0.5 }}]\nu = [{u}]\nmu = 0.0\n\
         [solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\norder = 4\nthreads = 2\n"
    )
}

/// Case S14-6 (V11, section 9): the column of the axis. The lattice is
/// the free reference with decoupled bands: the Drude row and the `64`
/// positive frequencies along each axis. On the square lattice with
/// equal hoppings the response along `y` is the response along `x`; the
/// exchange of the two hoppings exchanges the two responses, which
/// differ on the anisotropic lattice. Measured `1.9e-17` and `1.9e-16`,
/// against `3.1e-1` for the difference of the anisotropic lattice; the
/// identities are frozen at `1e-15`.
#[test]
fn s14_6_the_second_axis_of_the_square_lattice() {
    let (iso, wide, tall) = (
        scratch("s14-6-isotropic"),
        scratch("s14-6-wide"),
        scratch("s14-6-tall"),
    );
    let axes = optics("[0, 1]", 25, 12, false, None);
    run(&format!("{}{axes}", square(-0.5, -0.5, 50)), &iso, None);
    run(&format!("{}{axes}", square(-0.5, -0.3, 50)), &wide, None);
    run(&format!("{}{axes}", square(-0.3, -0.5, 50)), &tall, None);
    let (x, y) = (along(&wide, 0), along(&wide, 1));
    // the Drude row and the 64 positive frequencies along each axis
    assert_eq!(x.len(), 65);
    assert_eq!(x.len(), y.len());
    let same = difference(&along(&iso, 0), &along(&iso, 1));
    let swapped = difference(&x, &along(&tall, 1)).max(difference(&y, &along(&tall, 0)));
    let apart = difference(&x, &y);
    eprintln!(
        "S14-6: sigma_yy - sigma_xx on the isotropic lattice {same:.3e}; the exchange of the hoppings {swapped:.3e}; the two responses of the anisotropic lattice differ by {apart:.3e}"
    );
    assert!(same <= 1e-15, "{same:.3e}");
    assert!(swapped <= 1e-15, "{swapped:.3e}");
    assert!(apart > 1e-3, "{apart:.3e}");
    for dir in [iso, wide, tall] {
        let _ = fs::remove_dir_all(&dir);
    }
}

/// Case S14-7 (V11, section 6): the reference cell, two coupled bands, is
/// stationary and free but carries no Drude row: its Drude weight is zero
/// and the file has the positive frequencies only. With `drude = true`
/// the report carries one unverified estimate per probe step and axis, at
/// the damping `eta = 1 / (T h)` and at its half. The estimate is the
/// damped Abel integral of the history `T h` of the theory, its
/// analytic value `I (eta, T h)` of the cell (`K = 0.9723793659867590`,
/// `amp = - 1.3508725878467762`, `Delta = 1.3892443989449805`: two spins,
/// `mu = 0`, `beta = 5`): `0.3503984017647612` at `eta` and
/// `0.1392395671650625` at its half, far from the exact Drude weight `0`
/// of the cell because the tail beyond `T h = 1.25` and the finite-`eta`
/// bias are of the order of the diamagnetic term (hence unverified).
/// Measured: `4.9e-9` and `4.7e-10` against the analytic integral on the
/// grid of `h`, `4.7e-9` and `5.0e-10` between the grids of `h` and
/// `h / 2` (the rectangular window of the same length in time); frozen
/// at their triple.
#[test]
fn s14_7_the_reference_cell_and_its_drude_estimate() {
    let (plain, coarse, fine) = (
        scratch("s14-7-plain"),
        scratch("s14-7-h"),
        scratch("s14-7-h2"),
    );
    run(
        &format!("{}{}", cell(50), optics("[0]", 25, 12, false, None)),
        &plain,
        None,
    );
    let rows = along(&plain, 0);
    assert_eq!(rows.len(), 64);
    assert!(rows.iter().all(|r| r[2] > 0.0));
    let a = report(
        &format!("{}{}", cell(50), optics("[0]", 25, 12, true, Some("rect"))),
        &coarse,
        None,
    )
    .drude_estimates;
    let b = report(
        &format!("{}{}", cell(100), optics("[0]", 50, 24, true, Some("rect"))),
        &fine,
        None,
    )
    .drude_estimates;
    assert_eq!((a.len(), b.len()), (1, 1));
    assert_eq!((a[0].t, a[0].axis, b[0].t, b[0].axis), (25, 0, 50, 0));
    assert!((a[0].eta - 0.8).abs() < 1e-15, "{}", a[0].eta);
    assert!((b[0].eta - 0.8).abs() < 1e-15, "{}", b[0].eta);
    let (value, half) = (
        (a[0].value - b[0].value).abs(),
        (a[0].half - b[0].half).abs(),
    );
    eprintln!(
        "S14-7: the unverified Drude estimate of the reference cell at T h = 1.25: {} and {} on h, {} and {} on h / 2 (the Drude weight of the cell is 0)",
        a[0].value, a[0].half, b[0].value, b[0].half
    );
    eprintln!("S14-7: the estimate under the halving of the step: {value:.3e} and {half:.3e}");
    // the analytic Abel integral I (eta, T h) of the cell
    const ANALYTIC: [f64; 2] = [0.3503984017647612, 0.1392395671650625];
    let miss = (a[0].value - ANALYTIC[0])
        .abs()
        .max((a[0].half - ANALYTIC[1]).abs());
    eprintln!("S14-7: the estimate against the analytic integral I (eta, T h): {miss:.3e}");
    assert!(value <= 1.5e-8, "{value:.3e}");
    assert!(half <= 1.5e-9, "{half:.3e}");
    assert!(miss <= 1.5e-8, "{miss:.3e}");
    for dir in [plain, coarse, fine] {
        let _ = fs::remove_dir_all(&dir);
    }
}

/// Case S14-8 (V11, section 10): the optical response of a cluster is the
/// response of the lattice of its Gamma point: the free dimer cluster,
/// whose hopping carries the key vector `1`, and the reference cell of
/// one cell give the same rows. Measured `5.6e-17` on the `64` rows;
/// frozen at `1e-14`, the level of the rounding of the two solves.
#[test]
fn s14_8_the_cluster_is_the_lattice_of_its_gamma_point() {
    let (cluster, lattice) = (scratch("s14-8-cluster"), scratch("s14-8-lattice"));
    let axes = optics("[0]", 25, 12, false, None);
    cluster_run(&format!("{}{axes}", dimer("[1]", 50)), &cluster);
    run(&format!("{}{axes}", cell(50)), &lattice, None);
    let (a, b) = (along(&cluster, 0), along(&lattice, 0));
    let worst = difference(&a, &b);
    eprintln!(
        "S14-8: the cluster against the lattice of its Gamma point, {worst:.3e} on {} rows",
        a.len()
    );
    assert_eq!(a.len(), 64);
    assert!(worst <= 1e-14, "{worst:.3e}");
    for dir in [cluster, lattice] {
        let _ = fs::remove_dir_all(&dir);
    }
}

/// Case S14-9 (V11, section 10): the key vector of the hopping turns with
/// the cluster: the response along `y` of the dimer whose hopping points
/// along `y` is the response along `x` of the dimer whose hopping points
/// along `x`. Measured `0`, bit for bit; frozen at `1e-14`.
#[test]
fn s14_9_a_key_vector_along_y() {
    let (x, y) = (scratch("s14-9-x"), scratch("s14-9-y"));
    cluster_run(
        &format!("{}{}", dimer("[1]", 50), optics("[0]", 25, 12, false, None)),
        &x,
    );
    cluster_run(
        &format!(
            "{}{}",
            dimer("[0, 1]", 50),
            optics("[1]", 25, 12, false, None)
        ),
        &y,
    );
    let worst = difference(&along(&x, 0), &along(&y, 1));
    eprintln!("S14-9: the key vector along y against x, {worst:.3e}");
    assert!(worst <= 1e-14, "{worst:.3e}");
    for dir in [x, y] {
        let _ = fs::remove_dir_all(&dir);
    }
}

/// Case S14-10 (V11): the f-sum of the file in the Hartree ring at
/// `U = 1` (recorded): a stationary metal that is not the free reference,
/// without the Drude row; the one-sided integral of the positive
/// frequencies against the diamagnetic term `K (T)`.
#[test]
fn s14_10_the_f_sum_of_the_hartree_ring_is_recorded() {
    let dir = scratch("s14-10");
    run(&format!("{}{}", hartree(1.0), tables(20)), &dir, None);
    let rows = optical(&dir);
    assert_eq!(rows.len(), 128);
    assert!(rows.iter().all(|r| r[2] > 0.0));
    let (k_term, sum) = (
        diamagnetic_term(&dir, T0_TIME),
        weight(&rows, 0.0, f64::INFINITY),
    );
    eprintln!(
        "S14-10: the one-sided integral {sum:.12} against K {k_term:.12} in the Hartree ring at U = 1"
    );
    assert!(sum.is_finite() && sum > 0.0, "{sum:.15e}");
    let _ = fs::remove_dir_all(&dir);
}

// --- V14 of the v4 plan: the conserving response ---

/// The optical conductivity at the conserving level (V14 of the v4 plan):
/// the probe step `t` with the window `window` and the padded length
/// `128`, along the first axis, the step of the probe of the amplitude
/// `eps` when given.
fn conserving(t: usize, window: usize, eps: Option<f64>) -> String {
    let mut text = format!(
        "[observables]\nlist = [\"optical_conductivity\"]\n\
         [observables.optical_conductivity]\nt = [{t}]\nwindow = {window}\nnfft = 128\n\
         axis = [0]\nresponse = \"conserving\"\n"
    );
    if let Some(eps) = eps {
        text.push_str(&format!("eps = {eps}\n"));
    }
    text
}

/// Runs `text` into `dir` as the model `model` and returns the report of
/// the run.
fn report_as(model: Model, text: &str, dir: &Path) -> RunReport {
    execute(&config_of(model, text, dir, None).unwrap(), &mut |_| {}).unwrap()
}

/// The rows of `optical_conductivity.txt` along the first axis without the
/// column of the axis: `(t, omega, Re sigma, Im sigma)`.
fn plain(dir: &Path) -> Vec<Vec<f64>> {
    along(dir, 0)
        .iter()
        .map(|r| vec![r[0], r[2], r[3], r[4]])
        .collect()
}

/// The largest absolute difference of two tables of the same shape.
fn gap(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max)
}

/// The elementwise difference of two tables of the same shape.
fn minus(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    a.iter()
        .zip(b)
        .map(|(x, y)| x.iter().zip(y).map(|(p, q)| p - q).collect())
        .collect()
}

/// Case S14-11 (V14, section 12.4, item 1): at `U = 0` the conserving
/// file of the free reference cell, two coupled bands, stands against its
/// bubble file: a check of convergence on the time grid, not an exact one.
/// On the probe time `1.25` with the window `0.6` in time, on `h = 0.05`
/// and on `h / 2`. Measured `1.7e-4` on `h` and `4.3e-5` on `h / 2`, the
/// ratio `4.0`: the second order of the combined kernel. Frozen: the
/// difference on `h / 2` below a third of that on `h`, and at most `5e-4`
/// on `h`.
#[test]
fn s14_11_conserving_against_the_bubble_at_u0() {
    let mut gaps = Vec::new();
    for (nt, t, window) in [(50, 25, 12), (100, 50, 24)] {
        let (bubble, probed) = (
            scratch(&format!("s14-11-bubble-{nt}")),
            scratch(&format!("s14-11-probed-{nt}")),
        );
        run(
            &format!("{}{}", cell(nt), optics("[0]", t, window, false, None)),
            &bubble,
            None,
        );
        let report = report_as(
            Model::Lattice,
            &format!("{}{}", cell(nt), conserving(t, window, None)),
            &probed,
        );
        let (a, b) = (along(&bubble, 0), &along(&probed, 0));
        gaps.push(difference(&a, b));
        eprintln!(
            "S14-11: on nt = {nt} the conserving file against the bubble file of the free reference cell: {:.3e} on {} rows; {} probe solves",
            gaps[nt / 50 - 1],
            a.len(),
            report.probe_solves
        );
        assert_eq!(report.probe_solves, 2 * (window + 1));
        assert_eq!(a.len(), b.len());
        for dir in [bubble, probed] {
            let _ = fs::remove_dir_all(&dir);
        }
    }
    eprintln!(
        "S14-11: the difference on h against h / 2: ratio {:.2}",
        gaps[0] / gaps[1]
    );
    assert!(gaps.iter().all(|g| g.is_finite() && *g > 0.0), "{gaps:?}");
    assert!(gaps[1] < gaps[0] / 3.0, "{gaps:?}");
    assert!(gaps[0] <= 5e-4, "{gaps:?}");
}

/// The stationary free reference with decoupled bands takes the analytic
/// kernel at the conserving level (V14, section 12.1): the free ring of
/// `RING` solves nothing and keeps its Drude row, the diamagnetic term of
/// the bubble file. The constant `K (t)` is not exactly stationary: its
/// variation over the window, at the accuracy of the run, is the regular
/// part of the file (`8.6e-9` at the worst frequency, as the regular part of
/// the bubble file in the case S14-1), and the bubble file stands next to it
/// within `3.3e-9`; frozen at `1e-7`, the bound of the case S14-1.
#[test]
fn s14_11b_the_free_reference_takes_the_analytic_kernel() {
    let (bubble, probed) = (scratch("v14-free-bubble"), scratch("v14-free-probed"));
    run(&format!("{RING}{}", tables(20)), &bubble, None);
    let text = format!(
        "{RING}[observables]\nlist = [\"momentum_density\", \"optical_conductivity\"]\n\
         [observables.optical_conductivity]\nt = [50]\nwindow = 20\nnfft = 256\n\
         response = \"conserving\"\n"
    );
    let report = report_as(Model::Lattice, &text, &probed);
    let (a, b) = (optical(&bubble), optical(&probed));
    assert_eq!(report.probe_solves, 0);
    assert_eq!(a.len(), 129);
    assert_eq!(a[0], b[0]);
    let most = b[1..]
        .iter()
        .flat_map(|r| &r[3..])
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    eprintln!(
        "S14-11b: the regular part of the analytic kernel at the worst frequency {most:.3e}; the bubble file against it {:.3e}",
        difference(&a, &b)
    );
    assert!(most <= 1e-7, "{most:.3e}");
    assert!(difference(&a, &b) <= 1e-7, "{:.3e}", difference(&a, &b));
    for dir in [bubble, probed] {
        let _ = fs::remove_dir_all(&dir);
    }
}

/// The exact response kernel of the Hubbard dimer at equilibrium
/// (`docs/theory/optical.md`, section 12.4, item 2): the diamagnetic term
/// `K` and the Lehmann terms `a (cos (omega tau) - 1)` of the transitions
/// between the eigenstates of a particle-number sector,
/// `a = 2 (p_m - p_n) | J_mn |^2 / omega` at `omega = E_n - E_m`, with `J`
/// the current operator and `p` the Boltzmann weights.
struct Lehmann {
    /// The diamagnetic term `K`.
    k: f64,

    /// The amplitudes and the frequencies of the terms.
    terms: Vec<(f64, f64)>,
}

impl Lehmann {
    /// The kernel `sigma (t, s) = K + int_s^t chi^R (t, u) d u` at the
    /// delay `tau`.
    fn sigma(&self, tau: f64) -> f64 {
        self.k
            + self
                .terms
                .iter()
                .map(|&(a, omega)| a * ((omega * tau).cos() - 1.0))
                .sum::<f64>()
    }
}

/// The exact kernel of the Hubbard dimer (the hopping `- 1` of the key
/// vector `1`, `mu = U / 2`) at the inverse temperature `beta`, by the
/// exact diagonalization: the eigen-decomposition of every particle
/// sector, the current operator
/// `J = i D t sum_sigma ( c^dag_0sigma c_1sigma - c^dag_1sigma c_0sigma )`
/// built from the annihilation matrices of the sector below and rotated
/// into the eigenbasis, and the diamagnetic term
/// `K = - D^2 t sum_sigma ( rho_0sigma,1sigma + rho_1sigma,0sigma )` from
/// the exact density matrix.
fn exact_dimer(u: f64, beta: f64) -> Lehmann {
    const D: f64 = 1.0;
    let t = -1.0;
    let model = HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, t)], vec![u; 2], u / 2.0);
    let n = model.n_spin_orbitals();
    // the eigen-decomposition of every sector and the Boltzmann weights
    let sectors = model.sectors();
    let diag: Vec<(Vec<f64>, Vec<f64>)> = (0..=n)
        .map(|p| eigh_symmetric(&model.sector_matrix(&sectors[p]), model.sector_dim(p)))
        .collect();
    let emin = diag
        .iter()
        .flat_map(|(e, _)| e.iter())
        .copied()
        .fold(f64::INFINITY, f64::min);
    let raw: Vec<Vec<f64>> = diag
        .iter()
        .map(|(e, _)| e.iter().map(|x| (-beta * (x - emin)).exp()).collect())
        .collect();
    let z: f64 = raw.iter().flatten().sum();
    let weights: Vec<Vec<f64>> = raw
        .iter()
        .map(|w| w.iter().map(|x| x / z).collect())
        .collect();
    let mut terms = Vec::new();
    for particles in 1..n {
        let (lower, this) = (model.sector_dim(particles - 1), model.sector_dim(particles));
        let (values, vectors) = &diag[particles];
        // `X = D t sum_sigma ( c^dag_0sigma c_1sigma - c^dag_1sigma c_0sigma )`
        // in the basis of the patterns, from the sector below: `J = i X`
        let mut x = vec![0.0; this * this];
        for sigma in 0..2 {
            let (c0, c1) = (
                model.annihilation_matrix(particles - 1, sigma),
                model.annihilation_matrix(particles - 1, 2 + sigma),
            );
            for m in 0..this {
                for j in 0..this {
                    let mut acc = 0.0;
                    for q in 0..lower {
                        acc += c0[q * this + m] * c1[q * this + j]
                            - c1[q * this + m] * c0[q * this + j];
                    }
                    x[m * this + j] += D * t * acc;
                }
            }
        }
        // rotated into the eigenbasis, `V^T X V`
        for a in 0..this {
            for b in (a + 1)..this {
                let mut j = 0.0;
                for m in 0..this {
                    for l in 0..this {
                        j += vectors[m * this + a] * x[m * this + l] * vectors[l * this + b];
                    }
                }
                let omega = values[b] - values[a];
                if omega.abs() > 1e-12 {
                    terms.push((
                        2.0 * (weights[particles][a] - weights[particles][b]) * j * j / omega,
                        omega,
                    ));
                }
            }
        }
    }
    let rho = ThermalState::new(&model, beta).density_matrix(&model);
    let k = (0..2)
        .map(|sigma| -(D * D * t) * (rho[sigma * n + 2 + sigma] + rho[(2 + sigma) * n + sigma]))
        .sum();
    Lehmann { k, terms }
}

/// The windowed rows `(t, omega, Re sigma, Im sigma)` of a kernel on the
/// grid of the step `h`: the probe step `t`, the window `window`, the Hann
/// window and the padded length `128`, the parameters of the files of the
/// cases.
fn kernel_rows(
    kernel: &impl Fn(i64, i64) -> f64,
    t: usize,
    window: usize,
    h: f64,
) -> Vec<Vec<f64>> {
    conductivity_shaped(WindowShape::Hann, t as i64, window, 128, h, None, |x, s| {
        Complex::new(kernel(x, s), 0.0)
    })
    .rows(h)
}

/// The Hubbard dimer of the exact diagonalization: the hopping `- 1` of
/// the key vector `1`, `U` at half filling `mu = U / 2`, the approximation
/// `name`, on the grid `grid`.
fn hubbard_dimer(name: &str, u: f64, grid: &str) -> String {
    format!(
        "[cluster]\nsites = 2\napproximation = \"{name}\"\nonsite = [0.0, 0.0]\n\
         hopping = [{{ i = 0, j = 1, r = [1], t = -1.0 }}]\nu = [{u}, {u}]\nmu = {}\n{grid}",
        u / 2.0
    )
}

/// The linear combination `a x + b y + c z` of three tables of the same
/// shape.
fn combine(
    a: f64,
    x: &[Vec<f64>],
    b: f64,
    y: &[Vec<f64>],
    c: f64,
    z: &[Vec<f64>],
) -> Vec<Vec<f64>> {
    x.iter()
        .zip(y)
        .zip(z)
        .map(|((p, q), r)| {
            p.iter()
                .zip(q)
                .zip(r)
                .map(|((u, v), w)| a * u + b * v + c * w)
                .collect()
        })
        .collect()
}

/// Case S14-12 (V14, section 12.4, item 2): the weak-coupling order against
/// the exact diagonalization. On the Hubbard dimer in equilibrium, with
/// the exact kernel of the Lehmann sum of the current passed through the
/// window of the observable, the distances `d (U)` between the parts of
/// the rows that depend on `U` (the rows at `U` without the rows at
/// `U = 0`) and their exponents `log2 (d (U) / d (U / 2))` between the
/// couplings `1/32`, `1/16` and `1/8`:
///
/// * the bubble of the `hf` run does not depend on `U` (`Sigma^HF = U / 2`
///   is a shift of `mu`), so it misses the exact part as `U`;
/// * the conserving response under `hf` is the time-dependent Hartree
///   response, exact to the first order: it misses the exact part as
///   `U^2`.
///
/// Measured on the grid of `50` steps on `[0, 1.25]` with the probe step
/// `25` and the window `4`: `2.03` and `2.02` under `hf`, `1.20` and
/// `1.33` for the
/// bubble, frozen within `0.5` of `2` and of `1`; the Lehmann kernel at
/// `U = 0` is the bubble file of the free dimer to `1.6e-10`.
///
/// The conserving response under `2b` is exact through the second order.
/// Its third order is not resolved by the exponent on this grid: the part
/// of the discretization error of the kernel that is linear in `U`
/// (`2.4e-5 U` on `h = 0.025`) covers `U^3` below `U = 0.3`, where the
/// higher orders take over (measured exponents `0.90`, `0.42`, `2.00` and
/// `4.26` from `U = 1/16` to `1/2`). The exactness through the second
/// order is checked by the second difference in `U` instead,
/// `[K (U) - 2 K (0) + K (- U)] / U^2`, in which the part of the error
/// that is linear in `U` cancels: the conserving `2b` reproduces the
/// second-order coefficient of the exact kernel, where the conserving `hf`
/// misses it. Measured: the coefficient `1.1e-2` at the worst; the
/// conserving `hf` misses it by `1.1e-2`, the conserving `2b` by `4.8e-6`
/// (`4.3e-4` of it); frozen: the conserving `2b` within `2` per cent of
/// the miss of `hf`.
#[test]
fn s14_12_weak_coupling_order_against_the_exact_kernel() {
    const BETA: f64 = 5.0;
    let (t, window) = (25, 4);
    let grid = "[solver]\nnt = 50\nntau = 64\ntmax = 1.25\nbeta = 5.0\norder = 4\nthreads = 2\n";
    let h = 1.25 / 50.0;
    let started = std::time::Instant::now();
    let exact = |u: f64| {
        let kernel = exact_dimer(u, BETA);
        kernel_rows(&|x, s| kernel.sigma((x - s) as f64 * h), t, window, h)
    };
    // the levels: the approximation, whether the response is conserving,
    // and the couplings of the runs
    let levels: [(&str, bool, Vec<f64>); 3] = [
        ("hf", true, vec![-0.0625, 0.0, 0.03125, 0.0625, 0.125]),
        ("2b", true, vec![-0.0625, 0.0, 0.0625]),
        ("hf", false, vec![0.0, 0.03125, 0.0625, 0.125]),
    ];
    let names = [
        "the conserving response under hf",
        "the conserving response under 2b",
        "the bubble of the hf run",
    ];
    let mut tables = Vec::new();
    for (name, probed, couplings) in &levels {
        let mut rows = Vec::new();
        for (i, &u) in couplings.iter().enumerate() {
            let dir = scratch(&format!("s14-12-{name}-{probed}-{i}"));
            let optics = if *probed {
                conserving(t, window, None)
            } else {
                optics("[0]", t, window, false, None)
            };
            cluster_run(&format!("{}{}", hubbard_dimer(name, u, grid), optics), &dir);
            rows.push(plain(&dir));
            let _ = fs::remove_dir_all(&dir);
        }
        tables.push((couplings, rows));
    }
    // the rows of the level at the coupling `u`
    let at = |level: usize, u: f64| -> Vec<Vec<f64>> {
        let (couplings, rows) = &tables[level];
        rows[couplings.iter().position(|&x| x == u).unwrap()].clone()
    };
    // the exponent of the conserving response under hf and of the bubble
    for level in [0, 2] {
        let distance = |u: f64| {
            gap(
                &combine(
                    1.0,
                    &at(level, u),
                    -1.0,
                    &at(level, 0.0),
                    0.0,
                    &at(level, 0.0),
                ),
                &combine(1.0, &exact(u), -1.0, &exact(0.0), 0.0, &exact(0.0)),
            )
        };
        let (a, b, c) = (distance(0.03125), distance(0.0625), distance(0.125));
        let exponents = [(b / a).log2(), (c / b).log2()];
        eprintln!(
            "S14-12: {}: the distances at U = 1/32, 1/16, 1/8: {a:.3e} {b:.3e} {c:.3e}; the exponents log2 (d (U) / d (U / 2)) from U = 1/16 and 1/8: {:.3} {:.3}",
            names[level], exponents[0], exponents[1]
        );
        let (low, high) = if level == 0 { (1.5, 2.5) } else { (0.5, 1.5) };
        assert!(
            exponents.iter().all(|e| (low..high).contains(e)),
            "{exponents:?}"
        );
    }
    // the second difference in U at U = 1/16: the second-order coefficient
    let u = 0.0625;
    let second = |level: usize| {
        combine(
            1.0 / (u * u),
            &at(level, u),
            -2.0 / (u * u),
            &at(level, 0.0),
            1.0 / (u * u),
            &at(level, -u),
        )
    };
    let reference = combine(
        1.0 / (u * u),
        &exact(u),
        -2.0 / (u * u),
        &exact(0.0),
        1.0 / (u * u),
        &exact(-u),
    );
    let size = reference
        .iter()
        .flatten()
        .map(|x| x.abs())
        .fold(0.0, f64::max);
    let (hartree, born) = (gap(&second(0), &reference), gap(&second(1), &reference));
    eprintln!(
        "S14-12: the second-order coefficient [K (U) - 2 K (0) + K (- U)] / U^2 at U = 1/16, {size:.3e} at the worst: the conserving hf misses it by {hartree:.3e}, the conserving 2b by {born:.3e}"
    );
    assert!(hartree > 1e-3 * size, "{hartree:.3e} {size:.3e}");
    assert!(born <= 0.02 * hartree, "{born:.3e} {hartree:.3e}");
    // the Lehmann kernel at U = 0 is the bubble file of the free dimer
    let free = gap(&exact(0.0), &at(2, 0.0));
    eprintln!(
        "S14-12: the Lehmann kernel at U = 0 against the bubble file of the free dimer {free:.3e}, against its conserving file {:.3e}",
        gap(&exact(0.0), &at(0, 0.0))
    );
    assert!(free <= 1e-8, "{free:.3e}");
    eprintln!("S14-12: {:.1} s", started.elapsed().as_secs_f64());
}

/// The golden standard of the conserving response of the free dimer
/// cluster at the probe step `T = 25` with the window `12`: one file for
/// both test profiles, whose runs agree byte for byte.
fn conserving_golden() -> PathBuf {
    Path::new(GOLDEN_DIR).join("v4-optical-conserving-dimer.txt")
}

/// Writes the golden standard of the conserving optical conductivity of
/// the free dimer cluster (ignored; the grid of the case S14-13).
#[test]
#[ignore]
fn write_golden_optical_conserving() {
    let dir = scratch("golden-optical-conserving");
    cluster_run(
        &format!("{}{}", dimer("[1]", 50), conserving(25, 12, None)),
        &dir,
    );
    fs::copy(dir.join("optical_conductivity.txt"), conserving_golden()).unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// Case S14-13 (V14, section 12.4, item 3): the conserving response of a
/// cluster is the response of the lattice of its Gamma point: the free
/// dimer cluster, whose hopping carries the key vector `1`, and the
/// reference cell of one cell give the same rows, and the cluster
/// reproduces its golden standard. Measured `0`, bit for bit, on the `64`
/// rows with `26` probe solves, and the golden standard reproduced to `0`;
/// frozen at `1e-14`.
#[test]
fn s14_13_the_conserving_cluster_is_the_lattice_of_its_gamma_point() {
    let (cluster, lattice) = (scratch("s14-13-cluster"), scratch("s14-13-lattice"));
    let report = report_as(
        Model::Cluster,
        &format!("{}{}", dimer("[1]", 50), conserving(25, 12, None)),
        &cluster,
    );
    run(
        &format!("{}{}", cell(50), conserving(25, 12, None)),
        &lattice,
        None,
    );
    let (a, b) = (along(&cluster, 0), &along(&lattice, 0));
    let worst = difference(&a, b);
    let drift = gap(&a, &read_table(&conserving_golden()));
    eprintln!(
        "S14-13: the conserving cluster against the lattice of its Gamma point {worst:.3e} on {} rows with {} probe solves; the golden standard v4-optical-conserving-dimer reproduced to {drift:.3e}",
        a.len(),
        report.probe_solves
    );
    assert_eq!(report.probe_solves, 26);
    assert_eq!(a.len(), 64);
    assert!(worst <= 1e-14, "{worst:.3e}");
    assert!(drift <= 1e-12, "{drift:.3e}");
    for dir in [cluster, lattice] {
        let _ = fs::remove_dir_all(&dir);
    }
}

/// Case S14-14 (V14, section 12.4, item 4): thread equivalence: one thread
/// and two threads give the same conserving file, byte for byte.
#[test]
fn s14_14_conserving_thread_equivalence() {
    let (one, two) = (scratch("s14-14-1"), scratch("s14-14-2"));
    let text = format!("{}{}", dimer("[1]", 50), conserving(25, 12, None));
    for (dir, threads) in [(&one, 1), (&two, 2)] {
        execute(
            &config_of(Model::Cluster, &text, dir, Some(threads)).unwrap(),
            &mut |_| {},
        )
        .unwrap();
    }
    let a = fs::read(one.join("optical_conductivity.txt")).unwrap();
    let b = fs::read(two.join("optical_conductivity.txt")).unwrap();
    assert_eq!(a, b);
    for dir in [one, two] {
        let _ = fs::remove_dir_all(&dir);
    }
}

/// The Kanamori table takes the conserving response: a dimer of one
/// orbital with the Kanamori interaction under the second Born
/// approximation writes finite rows at the probe step `T = 25` with the
/// window `8`, from `18` probe solves.
#[test]
fn the_kanamori_table_takes_the_conserving_response() {
    let dir = scratch("v14-kanamori");
    let text = format!(
        "[kanamori]\napproximation = \"2b\"\nsites = 2\norbitals = 1\nonsite = [0.0, 0.0]\n\
         hopping = [{{ i = 0, j = 1, r = [1], t = -1.0 }}]\nu = [1.0, 1.0]\n\
         up = [0.8, 0.8]\nj = [0.1, 0.1]\nmu = 1.0\n{}{}",
        solver(50),
        conserving(25, 8, None)
    );
    let report = report_as(Model::Kanamori, &text, &dir);
    let rows = along(&dir, 0);
    assert_eq!(report.probe_solves, 18);
    assert_eq!(rows.len(), 64);
    assert!(rows.iter().all(|r| r[3].is_finite() && r[4].is_finite()));
    let _ = fs::remove_dir_all(&dir);
}
