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

/// Resolves `text` as the lattice model with the output directory `dir`
/// and `threads` threads.
fn config(text: &str, dir: &Path, threads: Option<usize>) -> Result<Config, Vec<Diag>> {
    resolve(
        &parse(text).unwrap(),
        Model::Lattice,
        Preset::Default,
        &Overrides {
            threads: threads.map(|n| n.to_string()),
            output_dir: Some(dir.display().to_string()),
        },
    )
}

/// Runs `text` into `dir`.
fn run(text: &str, dir: &Path, threads: Option<usize>) {
    execute(&config(text, dir, threads).unwrap(), &mut |_| {}).unwrap();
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

/// The rows `# t omega ReSigma ImSigma` of `optical_conductivity.txt`
/// of the probe step, at the time `2.5` with ascending frequencies.
fn optical(dir: &Path) -> Vec<Vec<f64>> {
    let rows = read_table(&dir.join("optical_conductivity.txt"));
    assert!(rows.iter().all(|r| r[0] == T0_TIME && r.len() == 4));
    assert!(rows.windows(2).all(|w| w[0][1] < w[1][1]));
    rows
}

/// The one-sided f-sum integral of the rows within the band
/// `lo < omega <= hi`, `(2 / pi) int Re sigma d omega`, on the grid: the
/// sum of `Re sigma` times `d omega / pi` with the half weight of the
/// last row (the Nyquist frequency of the grid), doubled as the real
/// part is even.
fn weight(rows: &[Vec<f64>], lo: f64, hi: f64) -> f64 {
    let last = rows.last().map(|r| r[1]);
    let sum: f64 = rows
        .iter()
        .filter(|r| r[1] > lo && r[1] <= hi)
        .map(|r| {
            let half = if Some(r[1]) == last { 0.5 } else { 1.0 };
            r[2] * half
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
    assert_eq!(rows[0][1], 0.0);
    assert_eq!(rows[0][2], 0.0);
    eprintln!("S14-1: D {} against K {d}", rows[0][3]);
    assert!((rows[0][3] - d).abs() <= 1e-13, "{} {d}", rows[0][3]);
    let most = rows[1..]
        .iter()
        .flat_map(|r| &r[2..])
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
/// stationary limit only.
#[test]
fn s14_2_quenched_ring_has_no_drude_row() {
    let dir = scratch("s14-2");
    run(&format!("{}{}", quench(1.0), tables(20)), &dir, None);
    let rows = optical(&dir);
    assert_eq!(rows.len(), 128);
    assert!(
        rows.iter()
            .all(|r| r[1] > 0.0 && r[2].is_finite() && r[3].is_finite())
    );
    let k_term = diamagnetic_term(&dir, T0_TIME);
    let sum = weight(&rows, 0.0, f64::INFINITY);
    let top = rows.iter().fold((0.0, f64::NEG_INFINITY), |best, r| {
        if r[2] > best.1 { (r[1], r[2]) } else { best }
    });
    eprintln!(
        "S14-2: one-sided integral {sum:.12} against K {k_term:.12} (the zero-frequency row is absent; the deficit (d omega / pi) Re sigma~ (0) is {}); Re sigma peaks at omega {} with {}",
        k_term - sum,
        top.0,
        top.1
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
    assert!(rows.iter().all(|r| r[1] > 0.0));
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
