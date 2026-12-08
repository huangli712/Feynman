//
// Project : QuYuan (曲院)
// File    : tests/tr_arpes.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the time-resolved spectral function
//

//! The acceptance cases of the time-resolved spectral function
//! `A (k, omega, t)` (`docs/acceptance/v2-contracts.md`, section 6): a
//! free ring of two cells with the poles at `+- 0.5` on the spectrum
//! grid of `tests/spectrum.rs` is the model of the cases of S5 and of
//! its k sum `dos_t.txt` of S6.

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

/// The frequency spacing of the spectrum grid, `pi / (256 * 0.05)`.
const DOMEGA: f64 = PI / (256.0 * 0.05);

/// A free ring of two cells with the hopping `- 0.25` at `mu = 0` (the
/// pole at `- 0.5` for the k point `0` and at `+ 0.5` for the k point
/// `1`: `eps_k = 2 t cos k`) on the spectrum grid of `tests/spectrum.rs` (100 steps of
/// `0.05`, the order 4, 128 Matsubara intervals, `beta = 5`); lines
/// 1-9, the `[solver]` table is the open table afterwards.
const RING: &str = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -0.25 }]\n\
                    mu = 0.0\n[solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\n\
                    order = 4\nthreads = 2\n";

/// The `tr_arpes` sub-table of the probe step `T = 50` with the window
/// `window`, the padded length `N = 256` and the k points `k` (every k
/// point when `None`).
fn table(window: usize, k: Option<&[usize]>) -> String {
    let k = k.map_or(String::new(), |k| format!("k = {k:?}\n"));
    format!(
        "[observables]\nlist = [\"tr_arpes\"]\n[observables.tr_arpes]\nt = [50]\n\
         window = {window}\nnfft = 256\n{k}"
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

/// The free ring with the `tr_arpes` table `extra`, run into `dir`.
fn run(extra: &str, dir: &Path, threads: Option<usize>) {
    execute(
        &config(&format!("{RING}{extra}"), dir, threads).unwrap(),
        &mut |_| {},
    )
    .unwrap();
}

/// The frequency and the value of the largest `A` of the k point `k`.
fn peak(rows: &[Vec<f64>], k: f64) -> (f64, f64) {
    rows.iter()
        .filter(|r| r[1] == k)
        .fold((f64::NAN, f64::NEG_INFINITY), |best, r| {
            if r[4] > best.1 { (r[3], r[4]) } else { best }
        })
}

/// The golden standard of the time-resolved spectrum of the ring.
fn golden() -> PathBuf {
    Path::new(GOLDEN_DIR).join("v2-tr-arpes-ring.txt")
}

/// Case S5-1: the free lattice peaks at `eps_k - mu` (`+ 0.5` and
/// `- 0.5`, within one frequency spacing), every k point carries the
/// spin sum in the sum rule `sum A domega = 2`, and the rows carry the
/// probe time `T h = 2.5`.
#[test]
fn s5_1_free_peaks_and_the_sum_rule() {
    let dir = scratch("s5-1");
    run(&table(40, None), &dir, None);
    let rows = read_table(&dir.join("tr_arpes.txt"));
    assert_eq!(rows.len(), 2 * 256);
    for (k, eps) in [(0.0, -0.5), (1.0, 0.5)] {
        let (omega, _) = peak(&rows, k);
        let sum: f64 = rows
            .iter()
            .filter(|r| r[1] == k)
            .map(|r| r[4] * DOMEGA)
            .sum();
        eprintln!("S5-1: k {k}: peak {omega:.4} (eps_k - mu {eps}), sum rule {sum:.6}");
        assert!((omega - eps).abs() <= DOMEGA, "{omega}");
        assert!((sum - 2.0).abs() <= 1e-6, "{sum}");
        assert!(rows.iter().filter(|r| r[1] == k).all(|r| r[0] == 2.5));
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Case S5-2: the k points are selected: `k = [1]` writes the k point
/// `1` only.
#[test]
fn s5_2_selected_k_points() {
    let dir = scratch("s5-2");
    run(&table(40, Some(&[1])), &dir, None);
    let rows = read_table(&dir.join("tr_arpes.txt"));
    assert_eq!(rows.len(), 256);
    assert!(rows.iter().all(|r| r[1] == 1.0 && r[0] == 2.5));
    let _ = fs::remove_dir_all(&dir);
}

/// Case S5-3: the peak position is stable under the doubling of the
/// probe window (recorded: the window `20` against `40`).
#[test]
fn s5_3_peak_stable_under_window_doubling() {
    let mut peaks = Vec::new();
    for window in [20usize, 40] {
        let dir = scratch(&format!("s5-3-{window}"));
        run(&table(window, None), &dir, None);
        let rows = read_table(&dir.join("tr_arpes.txt"));
        peaks.push([peak(&rows, 0.0).0, peak(&rows, 1.0).0]);
        let _ = fs::remove_dir_all(&dir);
    }
    eprintln!("S5-3: peaks at the windows 20 and 40: {peaks:?}");
    for k in 0..2 {
        assert!((peaks[0][k] - peaks[1][k]).abs() <= DOMEGA, "{peaks:?}");
    }
}

/// Case S5-4: thread equivalence: one thread and four threads give the
/// same file, byte for byte.
#[test]
fn s5_4_thread_equivalence() {
    let (one, four) = (scratch("s5-4-1"), scratch("s5-4-4"));
    let extra = table(40, None);
    run(&extra, &one, Some(1));
    run(&extra, &four, Some(4));
    let a = fs::read(one.join("tr_arpes.txt")).unwrap();
    let b = fs::read(four.join("tr_arpes.txt")).unwrap();
    assert_eq!(a, b);
    let _ = fs::remove_dir_all(&one);
    let _ = fs::remove_dir_all(&four);
}

/// Case S7 (W6 of the v3 plan): the sidebands of a periodic drive. The
/// hopping of the free ring is driven from `- 0.25` to `- 1.0` by the
/// periodic train of the period `T = 2` from `t = 1`: the level
/// `eps_0 = 2 t` oscillates around `- 1.25` with the amplitude `0.75`,
/// `Omega = 2 pi / T`; the spectrum of the k point `0` on the window
/// `S = 120` at `T = 9` shows the main peak at `- 1.25` and the first
/// replicas at `- 1.25 -+ Omega`, absent without the drive.
#[test]
fn s7_sidebands_of_a_periodic_drive() {
    let base =
        "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -0.25 }]\nmu = 0.0\n";
    let drive = "[[lattice.drive]]\ntarget = \"hopping.0\"\nv1 = -1.0\nt0 = 1.0\nt1 = 3.0\nshape = \"periodic\"\n";
    let tail = "[solver]\nnt = 300\nntau = 128\ntmax = 15.0\nbeta = 5.0\norder = 4\nthreads = 2\n\
                [observables]\nlist = [\"tr_arpes\"]\n[observables.tr_arpes]\nt = [180]\nwindow = 120\nnfft = 256\nk = [0]\n";
    let (dir, free_dir) = (scratch("s7-driven"), scratch("s7-free"));
    for (text, out) in [
        (format!("{base}{drive}{tail}"), &dir),
        (format!("{base}{tail}"), &free_dir),
    ] {
        execute(&config(&text, out, None).unwrap(), &mut |_| {}).unwrap();
    }
    let rows = read_table(&dir.join("tr_arpes.txt"));
    let free = read_table(&free_dir.join("tr_arpes.txt"));
    // the frequency and the value of the largest `A` within two spacings of `omega`
    let near = |rows: &[Vec<f64>], omega: f64| -> (f64, f64) {
        rows.iter()
            .filter(|r| (r[3] - omega).abs() <= 2.0 * DOMEGA)
            .fold((f64::NAN, f64::NEG_INFINITY), |best, r| {
                if r[4] > best.1 { (r[3], r[4]) } else { best }
            })
    };
    let (center, omega) = (-1.25, PI);
    let (main_omega, main) = near(&rows, center);
    let (mut lowest, mut highest) = (f64::INFINITY, 0.0f64);
    for target in [center - omega, center + omega] {
        let (pos, height) = near(&rows, target);
        let (_, background) = near(&free, target);
        eprintln!(
            "S7: replica at {target:.4}: peak {pos:.4}, height {height:.4e}, undriven {background:.4e}, main {main:.4e}"
        );
        assert!((pos - target).abs() <= DOMEGA, "{pos}");
        lowest = lowest.min(height / main);
        highest = highest.max(background / main);
    }
    let sum: f64 = rows.iter().map(|r| r[4] * DOMEGA).sum();
    eprintln!(
        "S7: main peak {main_omega:.4}, sum rule {sum:.6}, replicas {lowest:.4e} and undriven {highest:.4e} of the main peak"
    );
    assert!((main_omega - center).abs() <= DOMEGA, "{main_omega}");
    // measured: the replicas at 2.8e-2 of the main peak (heights 0.106 and
    // 0.100 against 3.59), the undriven ring at 8.0e-4 at most
    assert!(
        lowest >= 1e-2 && highest <= 4e-3,
        "{lowest:.3e} {highest:.3e}"
    );
    assert!((sum - 2.0).abs() <= 1e-6, "{sum}");
    let _ = fs::remove_dir_all(&dir);
    let _ = fs::remove_dir_all(&free_dir);
}

/// Writes the golden standard of the time-resolved spectrum of the ring
/// (ignored; the grid of the cases).
#[test]
#[ignore]
fn write_golden_tr_arpes() {
    let dir = scratch("golden-tr-arpes");
    run(&table(40, None), &dir, None);
    fs::copy(dir.join("tr_arpes.txt"), golden()).unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// Case S5-5: the golden standard is reproduced.
#[test]
fn s5_5_golden_standard() {
    let dir = scratch("golden-tr-arpes-check");
    run(&table(40, None), &dir, None);
    let (rows, expected) = (read_table(&dir.join("tr_arpes.txt")), read_table(&golden()));
    assert_eq!(rows.len(), expected.len());
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!("golden standard v2-tr-arpes-ring.txt: reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// The `dos_t` sub-table of the probe steps `t` with the window
/// `window` and the padded length `N = 256`.
fn dos_table(window: usize, t: &[i64]) -> String {
    format!(
        "[observables]\nlist = [\"dos_t\"]\n[observables.dos_t]\nt = {t:?}\n\
         window = {window}\nnfft = 256\n"
    )
}

/// The `tr_arpes` and `dos_t` sub-tables of the probe step `T = 50` with
/// the same window `40` and the padded length `N = 256`.
fn both_tables() -> String {
    "[observables]\nlist = [\"tr_arpes\", \"dos_t\"]\n\
     [observables.tr_arpes]\nt = [50]\nwindow = 40\nnfft = 256\n\
     [observables.dos_t]\nt = [50]\nwindow = 40\nnfft = 256\n"
        .to_string()
}

/// The golden standard of the k-summed spectrum of the ring.
fn dos_golden() -> PathBuf {
    Path::new(GOLDEN_DIR).join("v2-dos-t-ring.txt")
}

/// Case S6-1: `dos_t.txt` is the k sum of the spectra of the same run,
/// `A_dos (omega) = sum_k w_k A (k, omega)` with `w_k = 1 / 2` at every
/// frequency, computed from the same `Spectrum` values.
#[test]
fn s6_1_dos_t_is_the_k_sum() {
    let dir = scratch("s6-1");
    run(&both_tables(), &dir, None);
    let spectra = read_table(&dir.join("tr_arpes.txt"));
    let dos = read_table(&dir.join("dos_t.txt"));
    assert_eq!((spectra.len(), dos.len()), (512, 256));
    let mut worst = 0.0f64;
    for (p, row) in dos.iter().enumerate() {
        assert_eq!(row[0], 2.5);
        assert_eq!(row[1], spectra[p][3]);
        let sum = 0.5 * (spectra[p][4] + spectra[256 + p][4]);
        worst = worst.max((row[2] - sum).abs());
    }
    eprintln!("S6-1: |A_dos - sum_k w_k A(k)| at the worst frequency: {worst:.3e}");
    assert!(worst <= 1e-14, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// The real part `Re V (delta)` of the window kernel of the spectrum of
/// a free pole at the distance `delta` from the frequency,
/// `V = h [ 1 + 2 sum_{s = 1}^{S} w_s cos ( 2 s delta h ) ]` with the
/// Hann weights `w_s` of the window `S = 40` and the step `h = 0.05`.
fn kernel(delta: f64) -> f64 {
    let h = 0.05;
    let sum: f64 = (1..=40)
        .map(|s| {
            let w = 0.5 * (1.0 + (PI * s as f64 / 40.0).cos());
            2.0 * w * (2.0 * s as f64 * delta * h).cos()
        })
        .sum();
    h * (1.0 + sum)
}

/// Case S6-2: the free limit against the analytic density of states: the
/// k-summed spectrum of the ring is the window kernel centered at the two
/// poles `- 0.5` and `+ 0.5` at every frequency (their separation is
/// below the resolution of the window, so the sum has one maximum at the
/// zero), and it carries the sum rule `sum A domega = 2`.
#[test]
fn s6_2_free_limit_against_the_analytic_dos() {
    let dir = scratch("s6-2");
    run(&dos_table(40, &[50]), &dir, None);
    let dos = read_table(&dir.join("dos_t.txt"));
    assert_eq!(dos.len(), 256);
    let mut worst = 0.0f64;
    let mut top = (f64::NAN, f64::NEG_INFINITY);
    for row in &dos {
        assert_eq!(row[0], 2.5);
        // the k average of the two poles, two spins: A = ( V_+ + V_- ) / pi
        let exact = (kernel(row[1] + 0.5) + kernel(row[1] - 0.5)) / PI;
        worst = worst.max((row[2] - exact).abs());
        if row[2] > top.1 {
            top = (row[1], row[2]);
        }
    }
    let sum: f64 = dos.iter().map(|r| r[2] * DOMEGA).sum();
    eprintln!(
        "S6-2: |A_dos - analytic| at the worst frequency {worst:.3e}; the maximum at omega {}; sum rule {sum:.6}",
        top.0
    );
    assert!(worst <= 1e-5, "{worst:.3e}");
    assert_eq!(top.0, 0.0);
    assert!((sum - 2.0).abs() <= 1e-6, "{sum}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case S6-3: thread equivalence of `dos_t.txt`: one thread and four
/// threads give the same file, byte for byte.
#[test]
fn s6_3_thread_equivalence() {
    let (one, four) = (scratch("s6-3-1"), scratch("s6-3-4"));
    let extra = dos_table(40, &[50]);
    run(&extra, &one, Some(1));
    run(&extra, &four, Some(4));
    let a = fs::read(one.join("dos_t.txt")).unwrap();
    let b = fs::read(four.join("dos_t.txt")).unwrap();
    assert_eq!(a, b);
    let _ = fs::remove_dir_all(&one);
    let _ = fs::remove_dir_all(&four);
}

/// Writes the golden standard of the k-summed spectrum of the ring
/// (ignored; the grid of the cases).
#[test]
#[ignore]
fn write_golden_dos_t() {
    let dir = scratch("golden-dos-t");
    run(&dos_table(40, &[50]), &dir, None);
    fs::copy(dir.join("dos_t.txt"), dos_golden()).unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// Case S6-4: the golden standard is reproduced.
#[test]
fn s6_4_golden_standard() {
    let dir = scratch("golden-dos-t-check");
    run(&dos_table(40, &[50]), &dir, None);
    let (rows, expected) = (
        read_table(&dir.join("dos_t.txt")),
        read_table(&dos_golden()),
    );
    assert_eq!(rows.len(), expected.len());
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!("golden standard v2-dos-t-ring.txt: reproduced to {worst:.3e}");
    assert!(worst <= 1e-12, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}
