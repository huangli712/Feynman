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

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use std::path::PathBuf;

use feynman::config::Config;
use feynman::config::Diag;
use feynman::config::Model;
use feynman::config::{Overrides, Preset};
use feynman::run::RunReport;

use feynman::config::{parse, resolve};
use feynman::run::execute;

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
