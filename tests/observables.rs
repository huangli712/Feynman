//
// Project : QuYuan (曲院)
// File    : tests/observables.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the acceptance cases of the [observables] table (v2)
//

//! The acceptance cases of the `[observables]` table
//! (`docs/acceptance/v2-contracts.md`, section 2). S1: the registry
//! skeleton, the diagnostics, the summary and the presets. A free ring
//! of two cells in momentum space, solved at Hartree-Fock, is the
//! model of the cases.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::env;
use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use std::path::PathBuf;
use std::process;
use std::process::Command;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use feynman::config::Config;
use feynman::config::Diag;
use feynman::config::Model;
use feynman::config::{Overrides, Preset};
use feynman::ed::{HubbardModel, RealTimeEvolution, ThermalState};
use feynman::observables::Spectrum;

use feynman::greens::{GreenSet, KPointIdx};

use feynman::sigma::{
    GW, HartreeFock, KPointGW, KPointHartreeFock, KPointSecondBorn, KPointTPH, KPointTPP,
    SecondBorn, SelfEnergy, TMatrixPH, TMatrixPP,
};

use util::{LatticeRun, Run, ring_with_bonds};

use feynman::config::{parse, resolve};
use feynman::driver::{Diagnostics, Phase};
use feynman::observables::{cell_occupation, phonon_number, spectrum_occupation};

use feynman::observables::{spectral_diagonal, spectral_function, tr_arpes_rows_with};

use feynman::greens::SPIN;

use feynman::greens::cluster_index;

use feynman::run::{RunReport, execute, execute_with};
use util::two_site_cell;
use util::{read_table, scratch};

use feynman::model::{Cluster, Coupling, Lattice};

use kadanoffbaym::types::{Contour, MATSUBARA};

use feynman::observables::{hf_potential_energy, hf_potential_energy_k, potential_energy};

use kadanoffbaym::observables::{correlation_energy, density_matrix};

/// A free ring of two cells with the hopping `- 1` and `mu = 0.5`, on
/// a grid of 20 steps; lines 1-11, the `[solver]` table is the open
/// table afterwards.
const RING: &str = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                    mu = 0.5\n[solver]\nnt = 20\nntau = 8\ntmax = 1.0\nbeta = 5.0\norder = 2\n\
                    threads = 2\n";

/// The files of the lattice run without observables; `summary.txt` is
/// the first file of every run (V3b of the v4 plan).
const MODEL_FILES: [&str; 4] = ["summary.txt", "density.txt", "energy.txt", "current.txt"];

/// Resolves `text` as the lattice model with the output directory `dir`.
fn config(text: &str, dir: &Path, preset: Preset) -> Result<Config, Vec<Diag>> {
    resolve(
        &parse(text).unwrap(),
        Model::Lattice,
        preset,
        &Overrides {
            threads: None,
            output_dir: Some(dir.display().to_string()),
        },
    )
}

/// Case S1-1: an empty `list` changes nothing: the same files, byte
/// for byte, and the same report as a configuration without the table;
/// `summary.txt` carries the summary of each configuration.
#[test]
fn s1_1_empty_list_leaves_the_default_output_unchanged() {
    let (plain_dir, empty_dir) = (scratch("plain"), scratch("empty"));
    let plain_config = config(RING, &plain_dir, Preset::Default).unwrap();
    let empty_config = config(
        &format!("{RING}[observables]\nlist = []\n"),
        &empty_dir,
        Preset::Default,
    )
    .unwrap();
    let plain = execute(&plain_config, &mut |_| {}).unwrap();
    let empty = execute(&empty_config, &mut |_| {}).unwrap();
    assert_eq!(plain.files, MODEL_FILES);
    assert_eq!(plain.files, empty.files);
    // `summary.txt` is the summary of its own configuration (the empty
    // `list` is echoed), the memory lines of the estimate (three lines:
    // `execute` gives no budget) and the version of the crate
    for (dir, config) in [(&plain_dir, &plain_config), (&empty_dir, &empty_config)] {
        let memory = feynman::run::memory::estimate(config).unwrap();
        let expected = format!(
            "{config}{}feynman.version = {}\n",
            memory.summary(None),
            env!("CARGO_PKG_VERSION")
        );
        assert_eq!(
            fs::read_to_string(dir.join("summary.txt")).unwrap(),
            expected
        );
    }
    for name in plain.files.iter().filter(|name| **name != "summary.txt") {
        assert_eq!(
            fs::read(plain_dir.join(name)).unwrap(),
            fs::read(empty_dir.join(name)).unwrap(),
            "{name}"
        );
    }
    assert_eq!(plain.to_string(), empty.to_string());
    let _ = fs::remove_dir_all(&plain_dir);
    let _ = fs::remove_dir_all(&empty_dir);
}

/// Case S1-1b (V3e of the v4 plan): the timing and the iteration counts
/// of the stages are in the report with `execute_with` and the equation
/// residual is reported among the events, every tenth propagation step
/// and the last one; `execute` has neither, and the rest of the two
/// reports is the same.
#[test]
fn s1_1b_statistics_only_with_the_diagnostics() {
    let (on_dir, off_dir) = (scratch("statistics-on"), scratch("statistics-off"));
    let mut events = Vec::new();
    let on = execute_with(
        &config(RING, &on_dir, Preset::Default).unwrap(),
        &mut |event| events.push(*event),
        Diagnostics { on: true },
    )
    .unwrap();
    let off = execute(
        &config(RING, &off_dir, Preset::Default).unwrap(),
        &mut |_| {},
    )
    .unwrap();
    let _ = fs::remove_dir_all(&on_dir);
    let _ = fs::remove_dir_all(&off_dir);
    let text = on.to_string();
    for key in [
        "run.time_matsubara",
        "run.time_start",
        "run.time_propagate",
        "run.iter_matsubara",
        "run.iter_start",
        "run.iter_step_max",
        "run.iter_step_mean",
    ] {
        assert!(
            text.lines()
                .any(|line| line.starts_with(&format!("{key} = "))),
            "{key} missing from {text}"
        );
    }
    let reported: Vec<i64> = events
        .iter()
        .filter(|event| event.phase == Phase::EquationResidual)
        .map(|event| event.step)
        .collect();
    assert_eq!(reported, [10, 20]);
    assert!(on.statistics.is_some() && off.statistics.is_none());
    // the rest of the two reports is the same
    let strip = |report: &RunReport| -> Vec<String> {
        report
            .to_string()
            .lines()
            .filter(|line| !(line.starts_with("run.time_") || line.starts_with("run.iter_")))
            .map(String::from)
            .collect()
    };
    assert_eq!(strip(&on), strip(&off));
    assert_eq!(on.files, off.files);
}

/// Case S1-2: an unknown name, an observable of another model, a
/// missing sub-table and a probe step outside the window are
/// configuration errors with their lines.
#[test]
fn s1_2_observable_errors_report_path_and_line() {
    let dir = scratch("errors");
    let cases = [
        (
            format!("{RING}[observables]\nlist = [\"flux\"]\n"),
            "observables.list.0 (line 13): unknown observable \"flux\"",
        ),
        (
            format!("{RING}[observables]\nlist = [\"continuity\"]\n"),
            "observables.list.0 (line 13): not defined for the lattice table",
        ),
        (
            format!("{RING}[observables]\nlist = [\"dos_t\"]\n"),
            "observables.dos_t: missing required table",
        ),
        (
            format!(
                "{RING}[observables]\nlist = [\"dos_t\"]\n[observables.dos_t]\nt = [30]\nwindow = 4\nnfft = 16\n"
            ),
            "observables.dos_t.t.0 (line 15): expected an integer in 4..=16, found 30",
        ),
    ];
    for (text, expected) in cases {
        let diags = config(&text, &dir, Preset::Default).unwrap_err();
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(texts, [expected.to_string()], "{text}");
    }
    let _ = fs::remove_dir_all(&dir);
}

/// A ring of one cell: a single pole at `- 2 - mu`, at the chemical
/// potential for `mu = - 2`; lines 1-11, the `[solver]` table is the open
/// table afterwards.
const SINGLE: &str = "[lattice]\nnk = [1]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                      mu = -2.0\n[solver]\nnt = 20\nntau = 8\ntmax = 1.0\nbeta = 5.0\n\
                      order = 2\nthreads = 2\n";

/// The observables of the run with a failed probe step: the spin
/// densities, then the FDT of the single pole (not identifiable), then the
/// density of states.
const FAILING: &str = "[observables]\nlist = [\"spin_density\", \"fdt_temperature\", \"dos_t\"]\n\
                       [observables.fdt_temperature]\nt = [10]\nwindow = 4\nnfft = 64\n\
                       [observables.dos_t]\nt = [10]\nwindow = 4\nnfft = 64\n";

/// Case S1-3 (revised on 2026-12-07 with V2d of the v4 plan): a probe
/// step of the FDT without a solution, the FDT of a single pole, does
/// not fail the run: the probe step is named in the report, `fdt.txt`
/// is left out when every probe step is, and the peaks, the files of the
/// model and the observables after it in the list are written. Until
/// that date the run failed with the diagnostic of the probe step; until
/// 2026-12-04 the case took `optical_conductivity`, the last kind
/// without an implementation.
#[test]
fn s1_3_failed_probe_step_does_not_fail_the_run() {
    let dir = scratch("failing");
    let resolved = config(&format!("{SINGLE}{FAILING}"), &dir, Preset::Default).unwrap();
    let report = execute(&resolved, &mut |_| {}).unwrap();
    assert_eq!(report.fdt_failed, [10]);
    let text = report.to_string();
    assert!(text.contains("run.fdt_failed = 10\n"), "{text}");
    assert!(!text.contains("run.file = fdt.txt\n"), "{text}");
    for name in MODEL_FILES {
        assert!(dir.join(name).is_file(), "{name}");
    }
    assert!(dir.join("spin_density.txt").is_file());
    assert!(dir.join("fdt_peaks.txt").is_file());
    assert!(!dir.join("fdt.txt").exists());
    assert!(dir.join("dos_t.txt").is_file());
    let _ = fs::remove_dir_all(&dir);
}

/// Case S1-4: a preset replaces the list and carries the sub-table;
/// the summary lists the merged observables and their parameters.
#[test]
fn s1_4_preset_merges_the_observables_table() {
    let dir = scratch("preset");
    let text = format!(
        "{RING}[observables]\nlist = [\"spin_density\"]\n\
         [profile.release.observables]\nlist = [\"ldos\"]\n\
         [profile.release.observables.ldos]\nt = [10]\nwindow = 4\nnfft = 64\n"
    );
    let base = config(&text, &dir, Preset::Default).unwrap();
    let names: Vec<&str> = base
        .observables
        .list
        .iter()
        .map(|spec| spec.kind.name())
        .collect();
    assert_eq!(names, ["spin_density"]);
    let release = config(&text, &dir, Preset::Named("release".to_string())).unwrap();
    let names: Vec<&str> = release
        .observables
        .list
        .iter()
        .map(|spec| spec.kind.name())
        .collect();
    assert_eq!(names, ["ldos"]);
    let wigner = release.observables.list[0].wigner.as_ref().unwrap();
    assert_eq!(wigner.t, [10]);
    assert_eq!(wigner.window, 4);
    assert_eq!(wigner.nfft, 64);
    assert!(release.to_string().ends_with(
        "observables = ldos\nobservables.ldos.t = 10\nobservables.ldos.window = 4\n\
         observables.ldos.nfft = 64\n"
    ));
    let _ = fs::remove_dir_all(&dir);
}

/// Case S1-5: the binary prints the enabled observables in the
/// `--dry-run` summary (the k points of `tr_arpes` included); a run
/// with a probe step of the FDT without a solution exits with code 0 and
/// names the probe step in its report (V2d of the v4 plan).
#[test]
fn s1_5_binary_summary_and_exit_code() {
    let path = env::temp_dir().join(format!("feynman-observables-{}.toml", process::id()));
    fs::write(
        &path,
        format!(
            "{RING}[observables]\nlist = [\"spin_density\", \"tr_arpes\"]\n\
             [observables.tr_arpes]\nk = [1]\nt = [10, 12]\nwindow = 4\nnfft = 64\nomega_max = 8\n"
        ),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_feynman"))
        .args(["--dry-run", "lattice", path.to_str().unwrap()])
        .output()
        .unwrap();
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert!(out.status.success(), "{stdout}");
    // the memory lines of V18 follow the lines of the observables
    assert!(stdout.contains(
        "observables = spin_density tr_arpes\nobservables.tr_arpes.k = 1\n\
         observables.tr_arpes.t = 10 12\nobservables.tr_arpes.window = 4\n\
         observables.tr_arpes.nfft = 64\nobservables.tr_arpes.omega_max = 8\nmemory.payload = "
    ));
    // a run with a probe step of the FDT without a solution (the FDT of a
    // single pole) exits with 0 and names the probe step in its report
    let path_run = env::temp_dir().join(format!("feynman-observables-run-{}.toml", process::id()));
    fs::write(&path_run, format!("{SINGLE}{FAILING}")).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_feynman"))
        .args(["lattice", path_run.to_str().unwrap(), "--threads", "2"])
        .output()
        .unwrap();
    let report = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        out.status.code(),
        Some(0),
        "{}",
        String::from_utf8(out.stderr).unwrap()
    );
    assert!(report.contains("run.fdt_failed = 10\n"), "{report}");
    assert!(!report.contains("run.file = fdt.txt\n"), "{report}");
    assert!(report.contains("run.file = dos_t.txt\n"), "{report}");
    let _ = fs::remove_dir_all("out");
    let _ = fs::remove_file(&path);
    let _ = fs::remove_file(&path_run);
}

/// The tier-one observable files of the ring.
const TIER_ONE: [&str; 3] = [
    "spin_density.txt",
    "double_occupancy.txt",
    "momentum_density.txt",
];

/// The golden standards of the ring.
const GOLDEN_DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/golden");

/// The golden standard of the observable file `name`.
fn golden_of(name: &str) -> PathBuf {
    Path::new(GOLDEN_DIR).join(format!(
        "v2-{}-ring.txt",
        name.trim_end_matches(".txt").replace('_', "-")
    ))
}

/// A free ring of two cells with the hopping `- 1` and `mu = 0.5`, on
/// a finer grid of 128 Matsubara intervals and the order 4, for the
/// comparison with the analytic Fermi function; lines 1-11.
const RING_FINE: &str = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                       mu = 0.5\n[solver]\nnt = 20\nntau = 128\ntmax = 1.0\nbeta = 5.0\norder = 4\n\
                       threads = 2\n";

/// The ring `base` with the three tier-one observables, run into
/// `dir`; the files written.
fn tier_one_of(dir: &Path, base: &str) -> Vec<String> {
    let config = config(
        &format!(
            "{base}[observables]\nlist = [\"spin_density\", \"double_occupancy\", \"momentum_density\"]\n"
        ),
        dir,
        Preset::Default,
    )
    .unwrap();
    execute(&config, &mut |_| {}).unwrap().files
}

/// The free ring with the three tier-one observables, run into `dir`;
/// the files written.
fn tier_one(dir: &Path) -> Vec<String> {
    tier_one_of(dir, RING)
}

/// Case S2-1: the spin sum of `spin_density.txt` and the k sum of
/// `momentum_density.txt` equal the cell density of `density.txt` at
/// every step, and the free double occupancy is the Wick product of
/// the cell spin densities.
#[test]
fn s2_1_spin_sums_and_wick_double_occupancy() {
    let dir = scratch("tier-one");
    let files = tier_one(&dir);
    assert_eq!(
        files,
        [MODEL_FILES.as_slice(), TIER_ONE.as_slice()].concat()
    );
    let density = read_table(&dir.join("density.txt"));
    let spin = read_table(&dir.join("spin_density.txt"));
    let momentum = read_table(&dir.join("momentum_density.txt"));
    let double = read_table(&dir.join("double_occupancy.txt"));
    let steps = density.len();
    assert_eq!(steps, 21);
    assert_eq!(spin.len(), 2 * steps);
    assert_eq!(momentum.len(), 2 * 2 * steps);
    assert_eq!(double.len(), steps);
    let nk = 2;
    for (i, row) in density.iter().enumerate() {
        let n_cell = row[3];
        let (n_up, n_down) = (spin[2 * i][2], spin[2 * i + 1][2]);
        assert!((n_up + n_down - n_cell).abs() <= 1e-12, "step {i}");
        let k_sum: f64 = momentum[i * 2 * nk..(i + 1) * 2 * nk]
            .iter()
            .map(|r| r[3])
            .sum::<f64>()
            / nk as f64;
        assert!((k_sum - n_cell).abs() <= 1e-12, "step {i}");
        assert!(
            (double[i][1] - n_up * n_down).abs() <= 1e-12,
            "step {i}: {} vs {}",
            double[i][1],
            n_up * n_down
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Case S2-2: the occupation of a free ring is the Fermi function of
/// the band, `n(k) = f(2 t cos k - mu)`, on every step and every k
/// point, up to the quadrature and the propagation error of the grid
/// (measured 1.0e-5 and 1.6e-5 on 128 Matsubara intervals of the order
/// 4: the Matsubara slot and the real-time steps use different
/// quadratures, and the free propagation changes the occupation in time
/// at the level of its own error, as the `drift_n` of the examples).
#[test]
fn s2_2_free_momentum_distribution_is_the_fermi_function() {
    let dir = scratch("fermi");
    tier_one_of(&dir, RING_FINE);
    let (t, mu, beta, nk) = (-1.0, 0.5, 5.0, 2.0);
    let rows = read_table(&dir.join("momentum_density.txt"));
    let per_step = 2 * nk as usize;
    let (mut worst, mut drift) = (0.0f64, 0.0f64);
    for (i, row) in rows.iter().enumerate() {
        let k = 2.0 * PI * row[1] / nk;
        let eps = 2.0 * t * k.cos() - mu;
        let f = 1.0 / (1.0 + (beta * eps).exp());
        worst = worst.max((row[3] - f).abs());
        // the real-time steps against the first one (the rows of the
        // Matsubara slot come first)
        if i >= per_step {
            drift = drift.max((row[3] - rows[per_step + i % per_step][3]).abs());
        }
    }
    eprintln!("S2-2: |n(k) - f| {worst:.3e}, |n(k, t) - n(k, h)| {drift:.3e}");
    assert!(worst <= 1e-4, "|n(k) - f| {worst:.3e}");
    assert!(drift <= 1e-4, "|n(k, t) - n(k, h)| {drift:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Writes the golden standards of the tier-one observables of the ring
/// (ignored; the grid of the ring is its own, the same in both
/// profiles).
#[test]
#[ignore]
fn write_golden_tier_one_ring() {
    let dir = scratch("golden-write");
    tier_one(&dir);
    for name in TIER_ONE {
        fs::copy(dir.join(name), golden_of(name)).unwrap();
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Case S2-3: the golden standards of the tier-one observables are
/// reproduced.
#[test]
fn s2_3_tier_one_golden_standards() {
    let dir = scratch("golden");
    tier_one(&dir);
    for name in TIER_ONE {
        let golden = golden_of(name);
        let expected = read_table(&golden);
        let rows = read_table(&dir.join(name));
        assert_eq!(rows.len(), expected.len(), "{}", golden.display());
        let mut worst = 0.0f64;
        for (x, y) in rows.iter().zip(&expected) {
            assert_eq!(x.len(), y.len());
            for (a, b) in x.iter().zip(y) {
                worst = worst.max((a - b).abs());
            }
        }
        eprintln!(
            "golden standard {}: reproduced to {worst:.3e}",
            golden.display()
        );
        assert!(worst <= 1e-12, "{}: {worst:.3e}", golden.display());
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Resolves `text` as `model` with the output directory `dir`.
fn config_model(text: &str, dir: &Path, model: Model, preset: Preset) -> Result<Config, Vec<Diag>> {
    resolve(
        &parse(text).unwrap(),
        model,
        preset,
        &Overrides {
            threads: None,
            output_dir: Some(dir.display().to_string()),
        },
    )
}

/// A free ring of two cells on the spectrum grid of `tests/spectrum.rs`
/// (100 steps of `0.05`, the order 4, 128 Matsubara intervals): the
/// probe step `T = 50`, the window `S = 40`, the padded length `N = 256`.
const SPECTRUM_RING: &str = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                            mu = 0.5\n[solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\n\
                            order = 4\nthreads = 2\n[observables]\n\
                            list = [\"ldos\", \"dos_t\", \"quasiparticle\"]\n\
                            [observables.ldos]\nt = [50]\nwindow = 40\nnfft = 256\n\
                            [observables.dos_t]\nt = [50]\nwindow = 40\nnfft = 256\n\
                            [observables.quasiparticle]\nt = [50]\nwindow = 40\nnfft = 256\n";

/// The Hubbard dimer `t = 2` without interaction at `mu = 0` on the
/// spectrum grid, with its local spectrum.
const DIMER: &str = "[cluster]\nsites = 2\norbitals = 1\nonsite = [0.0, 0.0]\n\
                     hopping = [{ i = 0, j = 1, t = 2.0 }]\nu = [0.0, 0.0]\nmu = 0.0\n\
                     [solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\norder = 4\n\
                     threads = 2\n[observables]\nlist = [\"ldos\"]\n\
                     [observables.ldos]\nt = [50]\nwindow = 40\nnfft = 256\n";

/// The frequency spacing of the spectrum grid, `pi / (256 * 0.05)`.
const DOMEGA: f64 = PI / (256.0 * 0.05);

/// The spectroscopic files of the ring.
const SPECTRA: [&str; 3] = ["ldos.txt", "dos_t.txt", "quasiparticle.txt"];

/// The free ring on the spectrum grid, run into `dir`.
fn spectrum_ring(dir: &Path) {
    let config = config(SPECTRUM_RING, dir, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
}

/// The frequency of the largest value in the column `column` of `rows`
/// among the rows whose frequency column (the second, after the probe
/// step) is within `1` of `target`.
fn peak_near(rows: &[Vec<f64>], column: usize, target: f64) -> f64 {
    let (mut best, mut value) = (f64::NAN, f64::NEG_INFINITY);
    for row in rows {
        if (row[1] - target).abs() <= 1.0 && row[column] > value {
            value = row[column];
            best = row[1];
        }
    }
    best
}

/// Compares the files `names` of `dir` with their golden standards.
fn assert_golden(dir: &Path, names: &[&str]) {
    for name in names {
        assert_golden_file(&dir.join(name), &golden_of(name));
    }
}

/// Compares the file `file` with the golden standard `golden` within
/// `1e-12`.
fn assert_golden_file(file: &Path, golden: &Path) {
    let expected = read_table(golden);
    let rows = read_table(file);
    assert_eq!(rows.len(), expected.len(), "{}", golden.display());
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!(
        "golden standard {}: reproduced to {worst:.3e}",
        golden.display()
    );
    assert!(worst <= 1e-12, "{}: {worst:.3e}", golden.display());
}

/// Case S3-1: the local spectrum of the free ring integrates to the spin
/// sum per orbital (2) on the full grid, equals `dos_t.txt` for the single
/// orbital to rounding, and its first moment is the spin-summed k average of the band
/// energies `eps_k - mu` (the window leaves a small error, measured).
#[test]
fn s3_1_sum_rule_and_first_moment() {
    let dir = scratch("spectra");
    spectrum_ring(&dir);
    let ldos = read_table(&dir.join("ldos.txt"));
    let dos = read_table(&dir.join("dos_t.txt"));
    assert_eq!(ldos.len(), 256);
    assert_eq!(dos.len(), 256);
    // the single orbital: the local spectrum is the density of states
    for (a, b) in ldos.iter().zip(&dos) {
        assert_eq!(a[0], b[0]);
        assert_eq!(a[1], b[1]);
        // the two sums associate differently: equal to rounding
        assert!((a[3] - b[2]).abs() <= 1e-15, "{} vs {}", a[3], b[2]);
    }
    let (mut sum, mut moment) = (0.0f64, 0.0f64);
    for row in &ldos {
        sum += row[3] * DOMEGA;
        moment += row[1] * row[3] * DOMEGA;
    }
    // 2 sum_k w_k (eps_k - mu) with eps_k = -2 cos k, k = 0, pi
    let want = 2.0 * 0.5 * ((-2.0 - 0.5) + (2.0 - 0.5));
    eprintln!("S3-1: sum rule {sum:.6}, first moment {moment:.6} (band {want})");
    assert!((sum - 2.0).abs() <= 1e-6, "{sum:.6}");
    assert!((moment - want).abs() <= 0.1, "{moment:.6} vs {want}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case S3-2: the free ring has `Z = 1` and no self-energy at every
/// peak, and the peaks of the local spectrum lie at the band energies
/// `eps_k - mu` of the two k points within one frequency spacing.
#[test]
fn s3_2_free_quasiparticles_and_peaks() {
    let dir = scratch("quasiparticle");
    spectrum_ring(&dir);
    let rows = read_table(&dir.join("quasiparticle.txt"));
    assert_eq!(rows.len(), 4);
    for row in &rows {
        assert_eq!(row[0], 2.5, "{row:?}");
        assert_eq!(row[4], 1.0, "{row:?}");
        assert_eq!(row[5], 0.0, "{row:?}");
        assert_eq!(row[6], 0.0, "{row:?}");
    }
    let ldos = read_table(&dir.join("ldos.txt"));
    let (minus, plus) = (peak_near(&ldos, 3, -2.5), peak_near(&ldos, 3, 1.5));
    eprintln!("S3-2: peaks {minus} / {plus} (-2.5 / 1.5), spacing {DOMEGA:.4}");
    assert!((minus + 2.5).abs() <= DOMEGA, "{minus}");
    assert!((plus - 1.5).abs() <= DOMEGA, "{plus}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case S3-3: the local spectrum of the free dimer peaks at `+-2` for
/// both sites, each site carrying the weight 1 per spin (2 in total).
#[test]
fn s3_3_free_dimer_local_spectrum() {
    let dir = scratch("dimer");
    let config = config_model(DIMER, &dir, Model::Cluster, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let ldos = read_table(&dir.join("ldos.txt"));
    assert_eq!(ldos.len(), 512);
    for site in 0..2 {
        let rows: Vec<Vec<f64>> = ldos
            .iter()
            .filter(|r| r[2] == site as f64)
            .cloned()
            .collect();
        let (minus, plus) = (peak_near(&rows, 4, -2.0), peak_near(&rows, 4, 2.0));
        let sum: f64 = rows.iter().map(|r| r[4] * DOMEGA).sum();
        eprintln!("S3-3: site {site}: peaks {minus} / {plus}, weight {sum:.6}");
        assert!((minus + 2.0).abs() <= DOMEGA, "{minus}");
        assert!((plus - 2.0).abs() <= DOMEGA, "{plus}");
        assert!((sum - 2.0).abs() <= 1e-6, "{sum:.6}");
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Writes the golden standards of the spectroscopic observables of the
/// ring (ignored; the grid of the ring is its own).
#[test]
#[ignore]
fn write_golden_spectra_ring() {
    let dir = scratch("golden-spectra");
    spectrum_ring(&dir);
    for name in SPECTRA {
        fs::copy(dir.join(name), golden_of(name)).unwrap();
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Case S3-4: the golden standards of the spectroscopic observables of
/// the ring are reproduced. The trace (`dos_t.txt` since V34 of the v5
/// plan) keeps its standard under the name of the v2 contract,
/// `v2-dos-ring.txt`: the rule of `golden_of` names the standard of
/// another run (`tests/tr_arpes.rs`).
#[test]
fn s3_4_spectra_golden_standards() {
    let dir = scratch("golden-spectra-check");
    spectrum_ring(&dir);
    assert_golden(&dir, &["ldos.txt", "quasiparticle.txt"]);
    assert_golden_file(
        &dir.join("dos_t.txt"),
        &Path::new(GOLDEN_DIR).join("v2-dos-ring.txt"),
    );
    let _ = fs::remove_dir_all(&dir);
}

/// A free ring of two cells with the hopping `- 0.25` at `mu = 0` (the
/// poles at `+- 0.5`, unsaturated at `beta = 5`) on the spectrum grid of
/// `tests/spectrum.rs` (100 steps of `0.05`, the order 4, 128 Matsubara
/// intervals), with the FDT at the probe steps `T = 40` and `T = 50` (the
/// window `S = 40`, the padded length `N = 256`).
const FDT_RING: &str = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -0.25 }]\n\
                        mu = 0.0\n[solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\n\
                        order = 4\nthreads = 2\n[observables]\nlist = [\"fdt_temperature\"]\n\
                        [observables.fdt_temperature]\nt = [40, 50]\nwindow = 40\nnfft = 256\n";

/// The ring of `SPECTRUM_RING` (the hopping `- 1` at `mu = 0.5`: the deep
/// pole at `- 2.5` is saturated at `beta = 5`, `1 - n = e^{- 12.5}`, and
/// the upper pole at `1.5` has `n = e^{- 7.5}`; neither is resolved at
/// ten times the particle-number drift of the run, `1.1e-4`) with the
/// FDT at `T = 50`.
const DEEP_RING: &str = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                         mu = 0.5\n[solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\n\
                         order = 4\nthreads = 2\n[observables]\nlist = [\"fdt_temperature\"]\n\
                         [observables.fdt_temperature]\nt = [50]\nwindow = 40\nnfft = 256\n";

/// A cluster of one site with one orbital: a single pole.
const ATOM: &str = "[cluster]\nsites = 1\norbitals = 1\nonsite = [0.0]\nu = [0.0]\nmu = 0.0\n\
                    [solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\norder = 4\nthreads = 2\n\
                    [observables]\nlist = [\"fdt_temperature\"]\n\
                    [observables.fdt_temperature]\nt = [50]\nwindow = 40\nnfft = 256\n";

/// Case S4-1: the free ring without a drive at `beta = 5` recovers
/// `T_eff = 0.2` within `1e-2` on the standard window at both probe
/// steps (the energies of the peaks are grid points, which biases the
/// fit slightly), with the four peaks of its `(k, spin)` blocks; the
/// energies of the spectrum carry `- mu`, so the chemical potential of
/// the fit is zero.
#[test]
fn s4_1_equilibrium_recovers_the_temperature() {
    let dir = scratch("fdt");
    let ring = config(FDT_RING, &dir, Preset::Default).unwrap();
    execute(&ring, &mut |_| {}).unwrap();
    let rows = read_table(&dir.join("fdt.txt"));
    assert_eq!(rows.len(), 2);
    for (row, t) in rows.iter().zip([2.0, 2.5]) {
        eprintln!(
            "S4-1: T {t}: T_eff {}, mu {}, n_fit {}",
            row[1], row[2], row[3]
        );
        assert!((row[0] - t).abs() <= 1e-15, "{}", row[0]);
        assert!((row[1] - 0.2).abs() <= 1e-2, "T_eff {}", row[1]);
        assert!(row[2].abs() <= 1e-2, "mu {}", row[2]);
        assert_eq!(row[3], 4.0);
    }
    let _ = fs::remove_dir_all(&dir);
}

/// Case S4-1b (revision of 2026-12-04; V2d of the v4 plan on
/// 2026-12-07): neither pole of the deep ring has an occupation resolved
/// at the accuracy of the run (`1 - n = e^{- 12.5}` at the lower pole, `n
/// = e^{- 7.5}` at the upper one, both below ten times the particle-number
/// drift `1.1e-4`): the probe step is named in the report, `fdt.txt` is
/// not written and `fdt_peaks.txt` is. Until 2026-12-07 the run failed
/// with the diagnostic of the probe step; until 2026-12-04 the saturated
/// pole entered the fit and the single informative peak returned
/// `T_eff = 0.2238`, `mu = - 0.206`.
#[test]
fn s4_1b_saturated_pole_is_not_resolved() {
    let dir = scratch("fdt-deep");
    let deep = config(DEEP_RING, &dir, Preset::Default).unwrap();
    let report = execute(&deep, &mut |_| {}).unwrap();
    assert_eq!(report.fdt_failed, [50]);
    assert!(!dir.join("fdt.txt").exists());
    assert!(dir.join("fdt_peaks.txt").is_file());
    let _ = fs::remove_dir_all(&dir);
}

/// Case S4-2 (V2d of the v4 plan on 2026-12-07): a single pole is not
/// identifiable; the run succeeds and names the probe step in its
/// report, `fdt.txt` is not written and `fdt_peaks.txt` is. Until that
/// date the run failed after the files of the model with the diagnostic
/// of the probe step.
#[test]
fn s4_2_single_pole_is_not_identifiable() {
    let dir = scratch("atom");
    let config = config_model(ATOM, &dir, Model::Cluster, Preset::Default).unwrap();
    let report = execute(&config, &mut |_| {}).unwrap();
    assert_eq!(report.fdt_failed, [50]);
    assert!(dir.join("density.txt").is_file());
    assert!(!dir.join("fdt.txt").exists());
    assert!(dir.join("fdt_peaks.txt").is_file());
    let _ = fs::remove_dir_all(&dir);
}

/// The ring of two cells with the hopping `- 0.5` (the poles at `+- 1`,
/// unsaturated at `beta = 5`) and a linear drive of the hopping to zero
/// between `t = 2.0` and `t = 2.5`, on the grid of `FDT_RING`, with the
/// FDT at `T = 16` (the window before the drive: the four poles) and at
/// `T = 84` (the window after it: one pole at `0` in every block, not
/// identifiable).
const DRIVEN_RING: &str = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -0.5 }]\n\
                        mu = 0.0\n\n[[lattice.drive]]\ntarget = \"hopping.0\"\nv1 = 0.0\n\
                        t0 = 2.0\nt1 = 2.5\nshape = \"linear\"\n\n[solver]\nnt = 100\nntau = 128\n\
                        tmax = 5.0\nbeta = 5.0\norder = 4\nthreads = 2\n[observables]\n\
                        list = [\"fdt_temperature\"]\n[observables.fdt_temperature]\n\
                        t = [16, 84]\nwindow = 16\nnfft = 128\n";

/// Case S4-5 (V2d of the v4 plan): a probe step of the FDT without a
/// solution costs its row alone. The probe step before the drive keeps
/// its row of `fdt.txt` (the temperature of the bath within `1e-2`), the
/// one after the drive is the only entry of `run.fdt_failed`, and
/// `fdt_peaks.txt` carries the peaks of both probe steps.
#[test]
fn s4_5_failed_probe_step_costs_its_row_alone() {
    let dir = scratch("fdt-driven");
    let ring = config(DRIVEN_RING, &dir, Preset::Default).unwrap();
    let report = execute(&ring, &mut |_| {}).unwrap();
    assert_eq!(report.fdt_failed, [84]);
    let rows = read_table(&dir.join("fdt.txt"));
    assert_eq!(rows.len(), 1);
    eprintln!(
        "S4-5: T 0.8: T_eff {}, mu {}, n_fit {}",
        rows[0][1], rows[0][2], rows[0][3]
    );
    assert!((rows[0][0] - 0.8).abs() <= 1e-15, "{}", rows[0][0]);
    assert!((rows[0][1] - 0.2).abs() <= 1e-2, "T_eff {}", rows[0][1]);
    assert_eq!(rows[0][3], 4.0);
    let peaks = read_table(&dir.join("fdt_peaks.txt"));
    let at = |t: f64| peaks.iter().any(|row| (row[0] - t).abs() <= 1e-12);
    assert!(at(0.8) && at(4.2), "{peaks:?}");
    let _ = fs::remove_dir_all(&dir);
}

/// The Hubbard dimer `t = 1` without interaction at `mu = 0` on a grid
/// of 40 steps of `0.05` (`beta = 5`, the order 4), with the spin-resolved
/// densities and the continuity residual; with `quench`, the on-site
/// energy of the site `0` rises from `0` to `0.5` at `t = 0`.
fn dimer_config(quench: bool) -> String {
    let drive = if quench {
        "\n[[cluster.drive]]\ntarget = \"onsite.0\"\nv1 = 0.5\nt0 = 0.0\n"
    } else {
        ""
    };
    format!(
        "[cluster]\nsites = 2\norbitals = 1\nonsite = [0.0, 0.0]\n\
         hopping = [{{ i = 0, j = 1, t = 1.0 }}]\nu = [0.0, 0.0]\nmu = 0.0\n{drive}\n\
         [solver]\nnt = 40\nntau = 24\ntmax = 2.0\nbeta = 5.0\norder = 4\nthreads = 2\n\
         [observables]\nlist = [\"spin_density\", \"continuity\"]\n"
    )
}

/// The site densities `n_i (t)` of a run from `spin_density.txt` (the
/// rows per step, site, orbital and spin): one row per step, the spin
/// sum of every site.
fn site_densities(dir: &Path, n_sites: usize) -> Vec<Vec<f64>> {
    let rows = read_table(&dir.join("spin_density.txt"));
    let mut out = vec![vec![0.0; n_sites]; rows.len() / (2 * n_sites)];
    for (k, row) in rows.iter().enumerate() {
        out[k / (2 * n_sites)][(k / 2) % n_sites] += row[4];
    }
    out
}

/// The exact site densities `n_i (t)` of the quenched dimer (the spin
/// sum) on the steps `0..=nt` of the step `h`: the exact-diagonalization
/// evolution from the thermal state of the unquenched dimer at `beta`.
fn ed_site_densities(nt: i64, h: f64, beta: f64) -> Vec<[f64; 2]> {
    let hopping = vec![(0, 1, 1.0)];
    let model0 = HubbardModel::new(2, vec![0.0; 2], hopping.clone(), vec![0.0; 2], 0.0);
    let model1 = HubbardModel::new(2, vec![0.5, 0.0], hopping, vec![0.0; 2], 0.0);
    let evolution = RealTimeEvolution::new(&model0, &model1, beta);
    (0..=nt)
        .map(|k| {
            let t = k as f64 * h;
            [
                (0..2)
                    .map(|s| evolution.density(&model1, 0, s, t))
                    .sum::<f64>(),
                (0..2)
                    .map(|s| evolution.density(&model1, 1, s, t))
                    .sum::<f64>(),
            ]
        })
        .collect()
}

/// The largest absolute continuity residual of `continuity.txt`.
fn max_residual(dir: &Path) -> f64 {
    read_table(&dir.join("continuity.txt"))
        .iter()
        .map(|r| r[2].abs())
        .fold(0.0, f64::max)
}

/// The golden standard `v2-<stem>-<case>.txt`.
fn golden_case(stem: &str, case: &str) -> PathBuf {
    Path::new(GOLDEN_DIR).join(format!("v2-{stem}-{case}.txt"))
}

/// Case S4-3: the continuity residual of the free dimer. Without a drive
/// the current vanishes and the residual stays at the propagation error
/// of the grid (measured 1.5e-7). With the
/// quench the site `0` loses particles in the run as in the exact
/// evolution (the orientation of the current: the integrated current
/// cancels the density change instead of doubling it), and the residual
/// stays far below the density change.
#[test]
fn s4_3_continuity_of_the_free_dimer() {
    let (nt, h, beta) = (40i64, 0.05, 5.0);
    let dir = scratch("still");
    let config = config_model(&dimer_config(false), &dir, Model::Cluster, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let still = max_residual(&dir);
    eprintln!("S4-3: residual without a drive {still:.3e}");
    assert!(still <= 1e-6, "{still:.3e}");
    let _ = fs::remove_dir_all(&dir);

    let dir = scratch("quench");
    let config = config_model(&dimer_config(true), &dir, Model::Cluster, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let residual = max_residual(&dir);
    let (density, exact) = (site_densities(&dir, 2), ed_site_densities(nt, h, beta));
    assert_eq!(density.len(), exact.len());
    let drop = |series: &[Vec<f64>]| {
        series
            .iter()
            .map(|n| n[0] - series[0][0])
            .fold(0.0f64, f64::min)
    };
    let drop_exact: f64 = exact.iter().map(|n| n[0] - exact[0][0]).fold(0.0, f64::min);
    let drop_run = drop(&density);
    let mut worst = 0.0f64;
    for (x, y) in density.iter().zip(&exact) {
        for i in 0..2 {
            worst = worst.max((x[i] - y[i]).abs());
        }
    }
    eprintln!(
        "S4-3: quench: residual {residual:.3e}; largest density loss of the site 0: run {drop_run:.6}, ED {drop_exact:.6}; |run - ED| {worst:.3e}"
    );
    // the site 0 loses particles after its energy rose, in the run and in
    // the exact evolution alike
    assert!(
        drop_run < -0.01 && drop_exact < -0.01,
        "{drop_run:.6} {drop_exact:.6}"
    );
    assert!(
        (drop_run - drop_exact).abs() <= 1e-3 && worst <= 1e-3,
        "{worst:.3e}"
    );
    // a wrong orientation of the current would leave twice the change
    assert!(residual <= 1e-2 * drop_run.abs(), "{residual:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Writes the golden standards of the FDT of the ring and of the
/// continuity residual of the quenched dimer (ignored; the grids are
/// those of the cases).
#[test]
#[ignore]
fn write_golden_s4() {
    let dir = scratch("golden-s4-ring");
    let config = config(FDT_RING, &dir, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    fs::copy(dir.join("fdt.txt"), golden_case("fdt", "ring")).unwrap();
    let _ = fs::remove_dir_all(&dir);
    let dir = scratch("golden-s4-dimer");
    let config = config_model(&dimer_config(true), &dir, Model::Cluster, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    fs::copy(
        dir.join("continuity.txt"),
        golden_case("continuity", "dimer"),
    )
    .unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// Case S4-4: the golden standards of the FDT of the ring and of the
/// continuity residual of the quenched dimer are reproduced.
#[test]
fn s4_4_diagnostics_golden_standards() {
    let dir = scratch("golden-s4-check");
    let config = config(FDT_RING, &dir, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    assert_golden(&dir, &["fdt.txt"]);
    let _ = fs::remove_dir_all(&dir);
    let dir = scratch("golden-s4-dimer-check");
    let config = config_model(&dimer_config(true), &dir, Model::Cluster, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let golden = golden_case("continuity", "dimer");
    let (rows, expected) = (read_table(&dir.join("continuity.txt")), read_table(&golden));
    assert_eq!(rows.len(), expected.len(), "{}", golden.display());
    let mut worst = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            worst = worst.max((a - b).abs());
        }
    }
    eprintln!(
        "golden standard {}: reproduced to {worst:.3e}",
        golden.display()
    );
    assert!(worst <= 1e-12, "{}: {worst:.3e}", golden.display());
    let _ = fs::remove_dir_all(&dir);
}

/// The free dimer `t = 1` without interaction at `mu = 0` with the
/// on-site energies `- 0.5` and `+ 0.5` (asymmetric sites) on the grid of
/// `dimer_config`, with the spin-resolved densities.
const ASYMMETRIC_DIMER: &str = "[cluster]\nsites = 2\norbitals = 1\nonsite = [-0.5, 0.5]\n\
                              hopping = [{ i = 0, j = 1, t = 1.0 }]\nu = [0.0, 0.0]\nmu = 0.0\n\
                              [solver]\nnt = 40\nntau = 24\ntmax = 2.0\nbeta = 5.0\norder = 4\n\
                              threads = 2\n[observables]\nlist = [\"spin_density\"]\n";

/// Case S2-5 (revision of 2026-12-04): `density.txt` of a cluster
/// carries the density of every site-orbital summed over its spins: at
/// every step it equals the spin sum of `spin_density.txt` and the
/// analytic densities of the free dimer,
/// `n_i = 2 sum_lambda |<i|lambda>|^2 f(eps_lambda - mu)`. Until that
/// date the file carried the spin-up component alone.
#[test]
fn s2_5_cluster_density_file_sums_the_spins() {
    let dir = scratch("asymmetric");
    let config = config_model(ASYMMETRIC_DIMER, &dir, Model::Cluster, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let density = read_table(&dir.join("density.txt"));
    let spin = read_table(&dir.join("spin_density.txt"));
    assert_eq!(density.len(), 41);
    assert_eq!(spin.len(), 164);
    let mut worst = 0.0f64;
    for (k, row) in density.iter().enumerate() {
        assert_eq!(row.len(), 3);
        // the rows of the step: the site 0 (two spins), the site 1
        let summed = |c: usize| spin[4 * k + c][4] + spin[4 * k + c + 1][4];
        worst = worst
            .max((row[1] - summed(0)).abs())
            .max((row[2] - summed(2)).abs());
    }
    let (eps, beta) = (1.25f64.sqrt(), 5.0);
    let fermi = |x: f64| 1.0 / (1.0 + (beta * x).exp());
    let weight = 0.5 * (1.0 + 0.5 / eps);
    let n0 = 2.0 * (weight * fermi(-eps) + (1.0 - weight) * fermi(eps));
    let n1 = 2.0 * (fermi(-eps) + fermi(eps)) - n0;
    eprintln!(
        "S2-5: n0 {}, n1 {} (analytic {n0}, {n1}); |file - spin sum| {worst:.3e}",
        density[0][1], density[0][2]
    );
    assert!(worst <= 1e-15, "{worst:.3e}");
    assert!((density[0][1] - n0).abs() <= 1e-6, "{} {n0}", density[0][1]);
    assert!((density[0][2] - n1).abs() <= 1e-6, "{} {n1}", density[0][2]);
    assert!((density[0][1] - density[0][2]).abs() > 0.5);
    let _ = fs::remove_dir_all(&dir);
}

/// The frequencies of the phonon modes of the ring of `N = 4` sites.
const OMEGA: [f64; 4] = [1.2, 1.0, 0.8, 1.0];

/// The free dispersive phonons of the ring of `N = 4` sites at `mu = 1`
/// (`g = 0`), Migdal, 20 steps of `0.05`, the order 4, with the phonon
/// occupation.
const FREE_PHONONS: &str = "[holstein]\napproximation = \"migdal\"\nnk = [4]\n\
                           hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [0.0]\n\
                           mu = 1.0\ng = 0.0\nomega = [1.2, 1.0, 0.8, 1.0]\n[solver]\n\
                           nt = 20\nntau = 24\ntmax = 1.0\nbeta = 5.0\norder = 4\nthreads = 2\n\
                           [observables]\nlist = [\"phonon_occupation\"]\n";

/// The same ring with the Migdal self-energy and the quench `g: 0.2 -> 0.4`
/// at `t = 0` (the example `configs/holstein-observables.toml`).
const QUENCHED_PHONONS: &str = "[holstein]\napproximation = \"migdal\"\nnk = [4]\n\
                               hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [0.0]\n\
                               mu = 1.0\ng = 0.2\nomega = [1.2, 1.0, 0.8, 1.0]\n\
                               [[holstein.drive]]\ntarget = \"g\"\nv1 = 0.4\nt0 = 0.0\n\
                               [solver]\nnt = 20\nntau = 24\ntmax = 1.0\nbeta = 5.0\norder = 4\n\
                               threads = 2\n[observables]\nlist = [\"phonon_occupation\"]\n";

/// The Hubbard-Holstein ring: `U = 1`, Einstein phonons `g = 0.3`,
/// `Omega = 1`, at `mu = 1`, undriven.
const HUBBARD_HOLSTEIN_RING: &str = "[hubbard-holstein]\napproximation = \"2b+migdal\"\nnk = [4]\n\
                                    hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [1.0]\n\
                                    mu = 1.0\ng = 0.3\nomega = 1.0\n[solver]\nnt = 20\nntau = 24\n\
                                    tmax = 1.0\nbeta = 5.0\norder = 4\nthreads = 2\n\
                                    [observables]\nlist = [\"phonon_occupation\"]\n";

/// The largest difference, over the steps, between the cell phonon number
/// of `phonon.txt` of the run in `dir` and the coherent part plus the
/// modes of its `phonon_occupation.txt` (four modes, the weight `1 / 4`).
fn cell_versus_modes(dir: &Path) -> f64 {
    let modes = read_table(&dir.join("phonon_occupation.txt"));
    let cell = read_table(&dir.join("phonon.txt"));
    assert_eq!(modes.len(), 4 * cell.len());
    cell.iter()
        .enumerate()
        .map(|(k, row)| {
            let numbers: Vec<f64> = (0..4).map(|q| modes[4 * k + q][2]).collect();
            (cell_occupation(row[1], row[2], 0.25, &numbers) - row[3]).abs()
        })
        .fold(0.0, f64::max)
}

/// Case S11-1: the free dispersive phonons give `n_B (Omega_q)` for
/// every mode at every step (the Matsubara slot is the unit test U11).
#[test]
fn s11_1_free_phonons_have_the_bose_occupation() {
    let dir = scratch("phonon-free");
    let config = config_model(FREE_PHONONS, &dir, Model::Holstein, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let text = fs::read_to_string(dir.join("phonon_occupation.txt")).unwrap();
    assert!(text.starts_with("# t q n_ph\n"));
    let rows = read_table(&dir.join("phonon_occupation.txt"));
    assert_eq!(rows.len(), 84);
    let mut worst = 0.0f64;
    for row in &rows {
        let nb = 1.0 / ((5.0 * OMEGA[row[1] as usize]).exp() - 1.0);
        worst = worst.max((row[2] - nb).abs());
    }
    eprintln!("S11-1: |n_ph(q) - n_B(Omega_q)| {worst:.3e}");
    assert!(worst <= 1e-5, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case S11-2: after the Migdal quench the cell phonon number of
/// `phonon.txt` is the coherent part `( x^2 + p^2 ) / 4` plus
/// `sum_q w_q n_ph (q)` at every step, and the golden standard of the
/// quench is reproduced.
#[test]
fn s11_2_modes_sum_to_the_cell_number() {
    let dir = scratch("phonon-quench");
    let config = config_model(QUENCHED_PHONONS, &dir, Model::Holstein, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let worst = cell_versus_modes(&dir);
    eprintln!("S11-2: |cell - (coherent + modes)| {worst:.3e}");
    assert!(worst <= 1e-15, "{worst:.3e}");
    let golden = golden_case("phonon-occupation", "ring");
    let (rows, expected) = (
        read_table(&dir.join("phonon_occupation.txt")),
        read_table(&golden),
    );
    assert_eq!(rows.len(), expected.len(), "{}", golden.display());
    let mut gap = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            gap = gap.max((a - b).abs());
        }
    }
    eprintln!(
        "golden standard {}: reproduced to {gap:.3e}",
        golden.display()
    );
    assert!(gap <= 1e-12, "{}: {gap:.3e}", golden.display());
    let _ = fs::remove_dir_all(&dir);
}

/// Case S11-3: the same decomposition in the Hubbard-Holstein run, whose
/// Migdal part is reached through the second Born part.
#[test]
fn s11_3_hubbard_holstein_modes_sum_to_the_cell_number() {
    let dir = scratch("phonon-hh");
    let config = config_model(
        HUBBARD_HOLSTEIN_RING,
        &dir,
        Model::HubbardHolstein,
        Preset::Default,
    )
    .unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let worst = cell_versus_modes(&dir);
    eprintln!("S11-3: |cell - (coherent + modes)| {worst:.3e}");
    assert!(worst <= 1e-15, "{worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Writes the golden standard of the phonon occupation of the quench
/// (ignored).
#[test]
#[ignore]
fn write_golden_s11() {
    let dir = scratch("golden-s11");
    let config = config_model(QUENCHED_PHONONS, &dir, Model::Holstein, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    fs::copy(
        dir.join("phonon_occupation.txt"),
        golden_case("phonon-occupation", "ring"),
    )
    .unwrap();
    let _ = fs::remove_dir_all(&dir);
}

/// A phonon spectrum grid of the S12 cases: the solver and observables
/// text, the inverse temperature, the probe step, the padded length and
/// the frequency spacing; every grid has `h = 0.05`, `ntau = 64`, the
/// order 4 and two threads.
struct SpectrumGrid {
    /// The solver and observables text, with the two phonon observables.
    text: &'static str,

    /// The inverse temperature.
    beta: f64,

    /// The probe step `T`.
    probe: usize,

    /// The padded length `N`.
    nfft: usize,

    /// The frequency spacing `pi / (N h)`.
    domega: f64,
}

/// The standard spectrum grid: 100 steps, `beta = 5`, the probe step 50,
/// the window `S = 40`, the padded length `N = 256`.
const NARROW: SpectrumGrid = SpectrumGrid {
    text: "[solver]\nnt = 100\nntau = 64\ntmax = 5.0\nbeta = 5.0\norder = 4\nthreads = 2\n\
           [observables]\nlist = [\"phonon_occupation\", \"phonon_spectrum\"]\n\
           [observables.phonon_spectrum]\nt = [50]\nwindow = 40\nnfft = 256\n",
    beta: 5.0,
    probe: 50,
    nfft: 256,
    domega: PI / (256.0 * 0.05),
};

/// The doubled window: 200 steps of `0.05` (`tmax = 10`), `beta = 5`, the
/// probe step 100, the window `S = 90`, the padded length `N = 512`.
const WIDE: SpectrumGrid = SpectrumGrid {
    text: "[solver]\nnt = 200\nntau = 64\ntmax = 10.0\nbeta = 5.0\norder = 4\nthreads = 2\n\
           [observables]\nlist = [\"phonon_occupation\", \"phonon_spectrum\"]\n\
           [observables.phonon_spectrum]\nt = [100]\nwindow = 90\nnfft = 512\n",
    beta: 5.0,
    probe: 100,
    nfft: 512,
    domega: PI / (512.0 * 0.05),
};

/// The outcome of a run of the ring on a spectrum grid.
struct PhononRun {
    /// The directory of the run.
    dir: PathBuf,

    /// The spectrum of every mode at the probe step.
    spectra: Vec<Spectrum>,

    /// Per mode the absolute differences `|Bose integral - n_B (Omega_q)|`
    /// and `|Bose integral - n_ph (q)|` of the same run at the probe step.
    bose: Vec<[f64; 2]>,
}

/// The Holstein ring of `N = 4` sites at `mu = 1` with the dispersive
/// modes `OMEGA` and the Migdal coupling `g`, on the spectrum grid.
fn phonon_ring(g: f64, grid: &SpectrumGrid) -> String {
    format!(
        "[holstein]\napproximation = \"migdal\"\nnk = [4]\n\
         hopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\nu = [0.0]\nmu = 1.0\n\
         g = {g:?}\nomega = [1.2, 1.0, 0.8, 1.0]\n{}",
        grid.text
    )
}

/// Runs the ring with the Migdal coupling `g` on `grid`.
fn run_ring(g: f64, grid: &SpectrumGrid, name: &str) -> PhononRun {
    let dir = scratch(name);
    let config = config_model(
        &phonon_ring(g, grid),
        &dir,
        Model::Holstein,
        Preset::Default,
    )
    .unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let text = fs::read_to_string(dir.join("phonon_spectrum.txt")).unwrap();
    assert!(text.starts_with("# t q omega A\n"));
    let rows = read_table(&dir.join("phonon_spectrum.txt"));
    let occupation = read_table(&dir.join("phonon_occupation.txt"));
    let probe = grid.probe as f64 * 0.05;
    let mut spectra = Vec::new();
    for (q, block) in rows.chunks(grid.nfft).enumerate() {
        assert_eq!(block.len(), grid.nfft);
        assert!(
            block
                .iter()
                .all(|r| (r[0] - probe).abs() <= 1e-12 && r[1] == q as f64)
        );
        let a = block
            .iter()
            .map(|r| {
                let mut mat = DenseMat::zeros(1);
                mat.set(0, 0, Complex::new(r[3], 0.0));
                mat
            })
            .collect();
        spectra.push(Spectrum {
            t_avg: grid.probe as i64,
            omega: block.iter().map(|r| r[2]).collect(),
            domega: grid.domega,
            a,
        });
    }
    let bose = spectra
        .iter()
        .enumerate()
        .map(|(q, s)| {
            let n = spectrum_occupation(s, OMEGA[q], grid.beta, None);
            let nb = 1.0 / ((grid.beta * OMEGA[q]).exp() - 1.0);
            let file = occupation[grid.probe * OMEGA.len() + q][2];
            [(n - nb).abs(), (n - file).abs()]
        })
        .collect();
    PhononRun { dir, spectra, bose }
}

/// The frequencies of the largest and the smallest value of the spectrum
/// of one mode: the positive and the negative peak.
fn peaks(s: &Spectrum) -> (f64, f64) {
    let (mut high, mut low) = ((f64::NAN, f64::NEG_INFINITY), (f64::NAN, f64::INFINITY));
    for (w, mat) in s.omega.iter().zip(&s.a) {
        let a = mat.get(0, 0).re;
        if a > high.1 {
            high = (*w, a);
        }
        if a < low.1 {
            low = (*w, a);
        }
    }
    (high.0, low.0)
}

/// Case S12-1: the free dispersive phonons on the two spectrum grids.
/// On the doubled window the spectrum of every mode peaks at the grid
/// points nearest to `+ Omega_q` and `- Omega_q`, its zeroth moment
/// vanishes and its first moment is `2 Omega_q`; on the standard window
/// the peak lies within one spacing of `Omega_q` (the main lobe of the
/// window is six spacings wide and the tail of the negative delta pushes
/// the peak of the softest mode to the next grid point). The Bose
/// integral misses `n_B (Omega_q)` by the window truncation: the main
/// lobe crosses `omega = 0`, where the Bose factor changes sign, so the
/// difference of every mode falls when the window doubles.
#[test]
fn s12_1_free_phonon_spectrum() {
    let narrow = run_ring(0.0, &NARROW, "phonon-spectrum-narrow");
    let wide = run_ring(0.0, &WIDE, "phonon-spectrum-wide");
    assert_eq!(narrow.spectra.len(), OMEGA.len());
    assert_eq!(wide.spectra.len(), OMEGA.len());
    let mut within = 0.0f64;
    for (q, s) in narrow.spectra.iter().enumerate() {
        within = within.max((peaks(s).0 - OMEGA[q]).abs());
    }
    eprintln!(
        "S12-1: |peak - Omega_q| on the standard window {within:.3e} (one spacing {:.3e})",
        NARROW.domega
    );
    assert!(within <= NARROW.domega, "{within:.3e}");
    let (mut nearest, mut mirror, mut zeroth, mut first) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for (q, s) in wide.spectra.iter().enumerate() {
        let w = OMEGA[q];
        let (high, low) = peaks(s);
        nearest = nearest.max((high - w).abs());
        mirror = mirror.max((high + low).abs());
        zeroth = zeroth.max(s.moment(0, 0, -1.0).abs());
        first = first.max((s.first_moment(0, 0, -1.0) - 2.0 * w).abs());
    }
    eprintln!(
        "S12-1: |peak - Omega_q| {nearest:.3e} (half a spacing {:.3e}), |peak+ + peak-| {mirror:.3e}, zeroth moment {zeroth:.3e}, |first - 2 Omega_q| {first:.3e}",
        WIDE.domega / 2.0
    );
    assert!(nearest <= WIDE.domega / 2.0 + 1e-12, "{nearest:.3e}");
    assert!(mirror <= 1e-12, "{mirror:.3e}");
    assert!(zeroth <= 1e-12, "{zeroth:.3e}");
    assert!(first <= 1e-5, "{first:.3e}");
    for q in 0..OMEGA.len() {
        eprintln!(
            "S12-1: mode {q}: |Bose integral - n_B| {:.3e} -> {:.3e}, |Bose integral - n_ph(q)| {:.3e} -> {:.3e} under the doubling of the window",
            narrow.bose[q][0], wide.bose[q][0], narrow.bose[q][1], wide.bose[q][1]
        );
        assert!(wide.bose[q][0] < narrow.bose[q][0], "mode {q}");
        assert!(wide.bose[q][1] < narrow.bose[q][1], "mode {q}");
    }
    let _ = fs::remove_dir_all(&narrow.dir);
    let _ = fs::remove_dir_all(&wide.dir);
}

/// Case S12-2: the stationary Migdal run on the doubled window: the Bose
/// integral of the spectrum of every mode against the occupation
/// `n_ph (q)` of the same run at the probe step, up to the window
/// truncation (the difference is recorded and has the size of the free
/// truncation of the same window), and the golden standard of the
/// spectrum.
#[test]
fn s12_2_spectrum_occupation_of_the_migdal_phonon() {
    let run = run_ring(0.3, &WIDE, "phonon-spectrum-migdal");
    let mut worst = 0.0f64;
    for q in 0..OMEGA.len() {
        eprintln!(
            "S12-2: mode {q}: |Bose integral - n_B| {:.3e}, |Bose integral - n_ph(q)| {:.3e}",
            run.bose[q][0], run.bose[q][1]
        );
        worst = worst.max(run.bose[q][1]);
    }
    eprintln!("S12-2: |Bose integral - n_ph(q)| {worst:.3e}");
    assert!(worst <= 0.06, "{worst:.3e}");
    let golden = golden_case("phonon-spectrum", "ring");
    let (rows, expected) = (
        read_table(&run.dir.join("phonon_spectrum.txt")),
        read_table(&golden),
    );
    assert_eq!(rows.len(), expected.len(), "{}", golden.display());
    let mut gap = 0.0f64;
    for (x, y) in rows.iter().zip(&expected) {
        assert_eq!(x.len(), y.len());
        for (a, b) in x.iter().zip(y) {
            gap = gap.max((a - b).abs());
        }
    }
    eprintln!(
        "golden standard {}: reproduced to {gap:.3e}",
        golden.display()
    );
    assert!(gap <= 1e-12, "{}: {gap:.3e}", golden.display());
    let _ = fs::remove_dir_all(&run.dir);
}

/// Writes the golden standard of the phonon spectrum of the stationary
/// Migdal run on the doubled window (ignored).
#[test]
#[ignore]
fn write_golden_s12() {
    let run = run_ring(0.3, &WIDE, "golden-s12");
    fs::copy(
        run.dir.join("phonon_spectrum.txt"),
        golden_case("phonon-spectrum", "ring"),
    )
    .unwrap();
    let _ = fs::remove_dir_all(&run.dir);
}

// --- N3: the total double occupancy of a correlated trajectory ---

/// Resolves `text` as the cluster model with the output directory `dir`.
fn cluster_config(text: &str, dir: &Path) -> Result<Config, Vec<Diag>> {
    resolve(
        &parse(text).unwrap(),
        Model::Cluster,
        Preset::Default,
        &Overrides {
            threads: None,
            output_dir: Some(dir.display().to_string()),
        },
    )
}

/// The Hubbard dimer in the second Born approximation on the quench
/// `U: 0 -> u1` at `mu = 1` (`beta`, 20 steps of `0.05`), with the two
/// double-occupancy files enabled.
fn dimer_quench(u1: f64, beta: f64) -> String {
    format!(
        "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = 1.0 }}]\nu = [0.0, 0.0]\nmu = 1.0\n\
         approximation = \"2b\"\n\n[[cluster.drive]]\ntarget = \"u.0\"\nv1 = {u1}\nt0 = 0.0\n\n\
         [[cluster.drive]]\ntarget = \"u.1\"\nv1 = {u1}\nt0 = 0.0\n\n[solver]\nnt = 20\n\
         ntau = 24\ntmax = 1.0\nbeta = {beta}\norder = 2\nthreads = 1\n\n\
         [observables]\nlist = [\"double_occupancy\", \"double_occupancy_total\"]\n"
    )
}

/// Case N3-1: `double_occupancy_total.txt` of the quenched dimer is
/// `d_U = e_pot / U` of the same run and the total double occupancy
/// against the exact evolution; the report counts the rows.
#[test]
fn n3_1_quenched_dimer_against_ed() {
    let dir = scratch("n3-dimer");
    let report = execute(
        &cluster_config(&dimer_quench(1.0, 5.0), &dir).unwrap(),
        &mut |_| {},
    )
    .unwrap();
    assert!(
        report
            .files
            .contains(&"double_occupancy_total.txt".to_string())
    );
    let rows = read_table(&dir.join("double_occupancy_total.txt"));
    let energy = read_table(&dir.join("energy.txt"));
    assert_eq!(rows.len(), energy.len());
    assert_eq!(report.double_occupancy_total_rows, Some(rows.len()));
    let model0 = HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, 1.0)], vec![0.0; 2], 1.0);
    let model1 = HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, 1.0)], vec![1.0; 2], 1.0);
    let evolution = RealTimeEvolution::new(&model0, &model1, 5.0);
    let mut worst = 0.0f64;
    for (row, e) in rows.iter().zip(&energy) {
        assert_eq!(row[0], e[0]);
        // `U = 1` after the quench: `d_U = e_pot`
        assert!((row[1] - e[2]).abs() <= 1e-12, "{row:?} {e:?}");
        let exact: f64 = (0..2)
            .map(|i| evolution.double_occupancy(&model1, i, row[0]))
            .sum();
        worst = worst.max((row[1] - exact).abs());
    }
    eprintln!("N3-1: dimer quench U: 0 -> 1 (2B): |d_U - ED| {worst:.3e}");
    assert!(worst <= 5e-3, "|d_U - ED| {worst:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case N3-2: on the free reference state (`U = 0`, no drive) the Wick
/// value of `double_occupancy.txt` equals the exact double occupancy at
/// every step, and the total double occupancy is undefined: no file, the
/// count is zero.
#[test]
fn n3_2_free_reference_state() {
    let dir = scratch("n3-free");
    let text = "[cluster]\nsites = 2\nhopping = [{ i = 0, j = 1, t = 1.0 }]\nu = [0.0, 0.0]\n\
               mu = 0.7\napproximation = \"2b\"\n[solver]\nnt = 20\nntau = 24\n\
               tmax = 1.0\nbeta = 5.0\norder = 2\nthreads = 1\n\n[observables]\n\
               list = [\"double_occupancy\", \"double_occupancy_total\"]\n";
    let report = execute(&cluster_config(text, &dir).unwrap(), &mut |_| {}).unwrap();
    assert_eq!(
        report.files,
        [
            "summary.txt",
            "density.txt",
            "energy.txt",
            "current.txt",
            "double_occupancy.txt",
        ]
    );
    assert_eq!(report.double_occupancy_total_rows, Some(0));
    assert!(
        report
            .to_string()
            .contains("run.double_occupancy_total_rows = 0\n")
    );
    let model = HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, 1.0)], vec![0.0; 2], 0.7);
    let state = ThermalState::new(&model, 5.0);
    let rows = read_table(&dir.join("double_occupancy.txt"));
    let density = read_table(&dir.join("density.txt"));
    let (mut worst_d, mut worst_n) = (0.0f64, 0.0f64);
    for (k, row) in rows.iter().enumerate() {
        let site = row[1] as usize;
        let exact = state.double_occupancy(&model, site);
        worst_d = worst_d.max((row[3] - exact).abs());
        // the density of the site at the same step (two rows per step)
        let n: f64 = (0..2).map(|sigma| state.density(&model, site, sigma)).sum();
        worst_n = worst_n.max((density[k / 2][1 + site] - n).abs());
    }
    eprintln!("N3-2: free reference state, |d_Wick - ED| {worst_d:.3e}, |n - ED| {worst_n:.3e}");
    // the quadrature and propagation error of the grid, the one of the
    // densities
    assert!(worst_d <= 1e-3, "|d_Wick - ED| {worst_d:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case N3-3: the difference between the total and the Wick double
/// occupancy is linear in `U` on the half-filled Hubbard atom in
/// equilibrium (second Born): `(d_U - 1/4) / U` tends to
/// `- beta / 16`, the linear term of the exact
/// `d_U = 1 / (2 (1 + e^{beta U / 2}))`, and the deviation from the limit
/// shrinks by four when `U` is halved (`O (U^2)`: the cubic term of the
/// second Born is not the exact one, the linear term is).
#[test]
fn n3_3_half_filled_atom_slope() {
    let beta: f64 = 10.0;
    let couplings = [0.1f64, 0.05, 0.025];
    let mut slopes = Vec::new();
    for u in couplings {
        let dir = scratch(&format!("n3-atom-{u}"));
        let text = format!(
            "[cluster]\nsites = 1\nu = [{u}]\nmu = {}\napproximation = \"2b\"\n[solver]\n\
             nt = 4\nntau = 128\ntmax = 0.2\nbeta = {beta}\norder = 2\nthreads = 1\n\n\
             [observables]\nlist = [\"double_occupancy\", \"double_occupancy_total\"]\n",
            u / 2.0
        );
        execute(&cluster_config(&text, &dir).unwrap(), &mut |_| {}).unwrap();
        let d = read_table(&dir.join("double_occupancy_total.txt"));
        let w = read_table(&dir.join("double_occupancy.txt"));
        // the static atom: every step carries the equilibrium value
        slopes.push((d[0][1] - w[0][3]) / u);
        let _ = fs::remove_dir_all(&dir);
    }
    for (u, slope) in couplings.iter().zip(&slopes) {
        eprintln!(
            "N3-3: U = {u}: (d_U - d_Wick) / U = {slope:.6} against - beta / 16 = {}",
            -beta / 16.0
        );
    }
    let dev = |i: usize| (slopes[i] + beta / 16.0).abs();
    let (r1, r2) = (dev(0) / dev(1), dev(1) / dev(2));
    eprintln!(
        "N3-3: deviations {:.3e} / {:.3e} / {:.3e}, ratios {r1:.3} {r2:.3}",
        dev(0),
        dev(1),
        dev(2)
    );
    assert!(
        (r1 - 4.0).abs() <= 0.4 && (r2 - 4.0).abs() <= 0.4,
        "the deviation does not shrink as U^2: ratios {r1:.3} {r2:.3}"
    );
    // the limit by the Richardson extrapolation of the last two slopes
    let limit = (4.0 * slopes[2] - slopes[1]) / 3.0;
    eprintln!("N3-3: extrapolated limit {limit:.6}");
    assert!(
        (limit + beta / 16.0).abs() <= 2e-3,
        "the limit is not - beta / 16: {limit:.6}"
    );
}

/// Case N3-4: `double_occupancy_total` is defined for the cluster and
/// the lattice tables and, since V20 of the v5 plan, for the
/// Hubbard-Holstein table: the phonon table and the Kanamori table
/// report it on the line of `list`.
#[test]
fn n3_4_model_support() {
    let solver = "[solver]\nnt = 10\nntau = 16\ntmax = 0.5\nbeta = 5.0\norder = 2\n\n\
                 [observables]\nlist = [\"double_occupancy_total\"]\n";
    for (model, table) in [
        ("holstein", "[holstein]\nnk = [2]\ng = 0.3\n"),
        ("kanamori", "[kanamori]\n"),
    ] {
        let text = format!("{table}{solver}");
        let diags = resolve(
            &parse(&text).unwrap(),
            Model::from_name(model).unwrap(),
            Preset::Default,
            &Overrides::default(),
        )
        .unwrap_err();
        assert!(
            diags.iter().any(
                |d| d.path == "observables.list.0" && d.message.contains("not defined for the")
            ),
            "{model}: {diags:?}"
        );
    }
    for (model, table) in [
        (
            "cluster",
            "[cluster]\nsites = 2\nu = [1.0, 1.0]\nmu = 0.5\n",
        ),
        ("lattice", "[lattice]\nnk = [2]\nu = [1.0]\nmu = 0.5\n"),
        (
            "hubbard-holstein",
            "[hubbard-holstein]\nnk = [2]\nu = [1.0]\ng = 0.3\n",
        ),
    ] {
        let text = format!("{table}{solver}");
        resolve(
            &parse(&text).unwrap(),
            Model::from_name(model).unwrap(),
            Preset::Default,
            &Overrides::default(),
        )
        .unwrap();
    }
}

/// Case N3-5 (V20 of the v5 plan): `double_occupancy_total` on the
/// Hubbard-Holstein table. At `g = 0` the file of `2b+migdal` is the
/// file of the same lattice under the second Born on the `lattice`
/// table, byte for byte; with the phonons on, the rows are the Hubbard
/// column `e_u` of `energy.txt` over `U`, the cross diagram included;
/// and with a bond `v` the total double occupancy of `2b+migdal` comes
/// from the channel of its second Born part (V20b of the v5 plan,
/// `docs/theory/channels.md`, section 4): at `g = 0` the file is the file
/// of the lattice table under the second Born with the same bond, and so
/// is the file of `2b+migdal+cross`, whose cross diagram vanishes there
/// (V29 of the v5 plan).
#[test]
fn n3_5_hubbard_holstein_total_double_occupancy() {
    let solver = "[solver]\nnt = 10\nntau = 32\ntmax = 0.5\nbeta = 10.0\norder = 4\n";
    let observables = "[observables]\nlist = [\"double_occupancy_total\"]\n";
    let table = |approximation: &str, g: f64| {
        format!(
            "[hubbard-holstein]\napproximation = \"{approximation}\"\nnk = [2, 2]\n\
             hopping = [{{ oi = 0, oj = 0, r = [1, 0], t = -1.0 }}]\nu = [1.5]\n\
             mu = -1.0\ng = {g}\nomega = 1.0\n{solver}{observables}"
        )
    };
    // g = 0: the file of the lattice table under the second Born
    let phonons = run_into(
        Model::HubbardHolstein,
        &table("2b+migdal", 0.0),
        "n3-5-free",
        1,
    );
    let lattice = format!(
        "[lattice]\napproximation = \"2b\"\nnk = [2, 2]\n\
         hopping = [{{ oi = 0, oj = 0, r = [1, 0], t = -1.0 }}]\nu = [1.5]\n\
         mu = -1.0\n{solver}{observables}"
    );
    let born = run_into(Model::Lattice, &lattice, "n3-5-lattice", 1);
    let file = fs::read_to_string(phonons.join("double_occupancy_total.txt")).unwrap();
    let reference = fs::read_to_string(born.join("double_occupancy_total.txt")).unwrap();
    let _ = fs::remove_dir_all(&born);
    let _ = fs::remove_dir_all(&phonons);
    eprintln!(
        "N3-5: g = 0: the file of 2b+migdal against the lattice 2b: {} and {} bytes, equal {}",
        file.len(),
        reference.len(),
        file == reference
    );
    assert_eq!(file.lines().next(), Some("# t d_U"));
    assert_eq!(file, reference);
    // the phonons on: the rows are the Hubbard column over U
    for approximation in ["2b+migdal", "2b+migdal+cross"] {
        let dir = run_into(
            Model::HubbardHolstein,
            &table(approximation, 0.3),
            "n3-5-coupled",
            1,
        );
        let total = read_table(&dir.join("double_occupancy_total.txt"));
        let energy = read_table(&dir.join("energy.txt"));
        assert_eq!(energy[0].len(), 6);
        assert_eq!(total.len(), energy.len());
        let worst = total
            .iter()
            .zip(&energy)
            .map(|(d, e)| (d[0] - e[0]).abs().max((d[1] * 1.5 - e[2]).abs()))
            .fold(0.0f64, f64::max);
        eprintln!(
            "N3-5: {approximation}: {} rows, |U d_U - e_u| {worst:.3e}, d_U (0) {:.12}",
            total.len(),
            total[0][1]
        );
        assert!(worst <= 1e-15, "{approximation}: {worst:.3e}");
        let _ = fs::remove_dir_all(&dir);
    }
    // a bond `v`: taken by `2b+migdal`, whose total double occupancy is
    // the channel of its second Born part (`docs/theory/channels.md`):
    // at `g = 0` the file of the lattice table under the second Born with
    // the same bond, byte for byte
    let bond = "v = [{ oi = 0, oj = 0, r = [1, 0], v = 0.3 }]\n";
    let text = table("2b+migdal", 0.0).replacen("u = [1.5]\n", &format!("u = [1.5]\n{bond}"), 1);
    let phonons = run_into(Model::HubbardHolstein, &text, "n3-5-bond", 1);
    let lattice = lattice.replacen("u = [1.5]\n", &format!("u = [1.5]\n{bond}"), 1);
    let born = run_into(Model::Lattice, &lattice, "n3-5-lattice-bond", 1);
    let file = fs::read_to_string(phonons.join("double_occupancy_total.txt")).unwrap();
    let reference = fs::read_to_string(born.join("double_occupancy_total.txt")).unwrap();
    let _ = fs::remove_dir_all(&born);
    let _ = fs::remove_dir_all(&phonons);
    eprintln!(
        "N3-5: a bond, g = 0: the file of 2b+migdal against the lattice 2b: {} and {} bytes, equal {}",
        file.len(),
        reference.len(),
        file == reference
    );
    assert_eq!(file, reference);
    // `2b+migdal+cross` with a bond (V29 of the v5 plan): at `g = 0` the
    // file is the file of the lattice `2b` with the same bond as well, the
    // cross diagram vanishing there
    let text =
        table("2b+migdal+cross", 0.0).replacen("u = [1.5]\n", &format!("u = [1.5]\n{bond}"), 1);
    let phonons = run_into(Model::HubbardHolstein, &text, "n3-5-bond-cross", 1);
    let crossed = fs::read_to_string(phonons.join("double_occupancy_total.txt")).unwrap();
    let _ = fs::remove_dir_all(&phonons);
    eprintln!(
        "N3-5: a bond, g = 0: the file of 2b+migdal+cross against the lattice 2b: {} and {} bytes, equal {}",
        crossed.len(),
        reference.len(),
        crossed == reference
    );
    assert_eq!(crossed, reference);
}

// --- N4: thread equivalence over every enabled file ---

/// Runs `text` as `model` into a fresh directory with `threads` threads
/// and returns the directory with the files written.
fn run_into(model: Model, text: &str, name: &str, threads: usize) -> PathBuf {
    let dir = scratch(name);
    let config = resolve(
        &parse(text).unwrap(),
        model,
        Preset::Default,
        &Overrides {
            threads: Some(threads.to_string()),
            output_dir: Some(dir.display().to_string()),
        },
    )
    .unwrap();
    execute(&config, &mut |_| {}).unwrap();
    dir
}

/// Case N4: thread equivalence over every file of a run: a lattice run
/// and a cluster run with several observables enabled, one thread against
/// two threads, every written file byte for byte.
#[test]
fn n4_thread_equivalence_over_every_file() {
    let solver = "[solver]\nnt = 20\nntau = 24\ntmax = 1.0\nbeta = 5.0\norder = 2\n";
    let observables = "[observables]\nlist = [\"spin_density\", \"double_occupancy\", \
                       \"double_occupancy_total\", \"ldos\", \"dos_t\"]\n\
                       [observables.ldos]\nt = [10]\nwindow = 4\nnfft = 64\n\
                       [observables.dos_t]\nt = [10]\nwindow = 4\nnfft = 64\n";
    let lattice = format!(
        "[lattice]\nnk = [2, 2]\n\
         hopping = [{{ oi = 0, oj = 0, r = [1, 0], t = -1.0 }}]\nu = [1.0]\nmu = 0.5\n\
         approximation = \"2b\"\n{solver}{observables}"
    );
    let cluster = format!(
        "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = 1.0 }}]\nu = [1.0, 1.0]\n\
         mu = 0.5\napproximation = \"2b\"\n{solver}{observables}"
    );
    for (model, text, name) in [
        (Model::Lattice, &lattice, "n4-lattice"),
        (Model::Cluster, &cluster, "n4-cluster"),
    ] {
        let (one, two) = (
            run_into(model, text, &format!("{name}-1"), 1),
            run_into(model, text, &format!("{name}-2"), 2),
        );
        let mut files: Vec<String> = fs::read_dir(&one)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        files.sort();
        // `summary.txt`, the three model files and the five observables
        assert_eq!(files.len(), 9, "{name}: {files:?}");
        // `summary.txt` carries the number of threads and the directory
        // of its own run
        for file in files.iter().filter(|file| file.as_str() != "summary.txt") {
            assert_eq!(
                fs::read(one.join(file)).unwrap(),
                fs::read(two.join(file)).unwrap(),
                "{name}/{file}"
            );
        }
        eprintln!(
            "N4: {name}: {} files identical with one and two threads",
            files.len() - 1
        );
        let _ = fs::remove_dir_all(&one);
        let _ = fs::remove_dir_all(&two);
    }
}

// --- W3: the single-orbital gate lifted ---

/// A lattice with two orbitals per site on the spectrum grid of
/// `tests/spectrum.rs` (100 steps of `0.05`, the order 4, 128 Matsubara
/// intervals): two decoupled bands, the hopping `- 1` on the orbital 0
/// (the poles `- 2.5` and `1.5`) and the hopping `- 0.5` on the orbital 1
/// with the on-site energy `0.5` (the poles `- 1` and `1`), at `mu = 0.5`,
/// free; lines 1-14, the `[observables]` table follows.
const TWO_BAND_RING: &str = "[lattice]\nnk = [2]\norbitals = 2\nonsite = [0.0, 0.5]\n\
                             hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }, \
                             { oi = 1, oj = 1, r = [1], t = -0.5 }]\nu = [0.0, 0.0]\n\
                             mu = 0.5\n[solver]\nnt = 100\nntau = 128\ntmax = 5.0\n\
                             beta = 5.0\norder = 4\nthreads = 2\n";

/// The window and the padded length of the spectrum grid.
const SPECTRUM_WINDOW: &str = "window = 40\nnfft = 256\n";

/// Case W3-1: on the lattice with two orbitals per site `dos_t.txt` is
/// the sum over the orbitals of `ldos.txt` at the probe step, the bands
/// sit at their poles and the optical response is accepted with its
/// Drude row, while the momentum-resolved spectra stay rejected on the
/// line of `list`.
#[test]
fn w3_1_two_orbital_lattice_takes_dos_t_and_optics() {
    let dir = scratch("w3-lattice");
    let observables = format!(
        "[observables]\nlist = [\"ldos\", \"dos_t\", \"optical_conductivity\"]\n\
         [observables.ldos]\nt = [50]\n{SPECTRUM_WINDOW}\
         [observables.dos_t]\nt = [50]\n{SPECTRUM_WINDOW}\
         [observables.optical_conductivity]\nt = [50]\n{SPECTRUM_WINDOW}"
    );
    let report = execute(
        &config(
            &format!("{TWO_BAND_RING}{observables}"),
            &dir,
            Preset::Default,
        )
        .unwrap(),
        &mut |_| {},
    )
    .unwrap();
    for name in ["ldos.txt", "dos_t.txt", "optical_conductivity.txt"] {
        assert!(report.files.contains(&name.to_string()), "{name}");
    }
    for (name, header) in [
        ("dos_t.txt", "# t omega A"),
        ("optical_conductivity.txt", "# t axis omega ReSigma ImSigma"),
    ] {
        assert_eq!(
            fs::read_to_string(dir.join(name)).unwrap().lines().next(),
            Some(header)
        );
    }
    let ldos = read_table(&dir.join("ldos.txt"));
    let dos_t = read_table(&dir.join("dos_t.txt"));
    assert_eq!(ldos.len(), 2 * 256);
    assert_eq!(dos_t.len(), 256);
    // the rows of a band (an orbital), by the frequency
    let of_orbital =
        |orb: f64| -> Vec<Vec<f64>> { ldos.iter().filter(|row| row[2] == orb).cloned().collect() };
    let (band0, band1) = (of_orbital(0.0), of_orbital(1.0));
    let mut worst = 0.0f64;
    for p in 0..256 {
        assert_eq!(dos_t[p][0], 2.5);
        assert_eq!(dos_t[p][1], band0[p][1]);
        let sum = band0[p][3] + band1[p][3];
        worst = worst.max((dos_t[p][2] - sum).abs());
    }
    eprintln!("W3-1: |dos_t - sum_orb ldos| {worst:.3e}");
    assert!(worst <= 1e-12, "{worst:.3e}");
    // the poles of the bands (the window of 40 steps resolves them)
    for (rows, poles) in [(&band0, [-2.5, 1.5]), (&band1, [-1.0, 1.0])] {
        for pole in poles {
            let found = peak_near(rows, 3, pole);
            eprintln!("W3-1: the pole {pole} of a band: {found}");
            assert!((found - pole).abs() <= DOMEGA, "{pole}: {found}");
        }
    }
    // in the total spectrum the lower pole of the band 1 (`- 1`, the
    // main lobe of the window is `1.57` wide) outgrows the shoulder of
    // the pole `- 2.5` of the band 0: the total has no peak there
    // the stationary free lattice: the Drude row `omega = 0`, `D = K > 0`
    let optical = read_table(&dir.join("optical_conductivity.txt"));
    assert_eq!(optical.len(), 129);
    assert_eq!(optical[0][1], 0.0);
    assert_eq!(optical[0][2], 0.0);
    assert_eq!(optical[0][3], 0.0);
    assert!(optical[0][4] > 0.0, "{}", optical[0][4]);
    // V6b: the momentum-resolved spectra take the two orbitals and carry
    // the orbital column after the k point
    let text = format!(
        "{TWO_BAND_RING}[observables]\nlist = [\"tr_arpes\", \"quasiparticle\"]\n\
         [observables.tr_arpes]\nt = [50]\n{SPECTRUM_WINDOW}\
         [observables.quasiparticle]\nt = [50]\n{SPECTRUM_WINDOW}"
    );
    let dir = scratch("w3-lattice-orbitals");
    execute(&config(&text, &dir, Preset::Default).unwrap(), &mut |_| {}).unwrap();
    let rows = read_table(&dir.join("tr_arpes.txt"));
    assert_eq!(rows.len(), 2 * 2 * 256);
    assert!(
        rows.iter()
            .all(|r| r.len() == 5 && (r[2] == 0.0 || r[2] == 1.0))
    );
    let rows = read_table(&dir.join("quasiparticle.txt"));
    assert_eq!(rows.len(), 2 * 2 * 2);
    assert!(
        rows.iter()
            .all(|r| r.len() == 7 && (r[2] == 0.0 || r[2] == 1.0))
    );
    let _ = fs::remove_dir_all(&dir);
}

/// Case W3-4 (V6b of the v4 plan): on the lattice with a two-site cell
/// the momentum-resolved spectra carry the two site-orbitals, and the
/// sum of their values is the trace of the full matrix spectrum of the
/// spin sum of the k point, frequency by frequency (the same `G`).
#[test]
fn w3_4_orbital_spectra_sum_to_the_trace() {
    let (lattice, _) = two_site_cell(2, 0.4, false);
    let (nt, ntau, beta, h) = (100i64, 128i64, 5.0, 0.05);
    let run = LatticeRun::with_grid(&lattice, 4, 0.5, nt, ntau, beta, h);
    let (g, _) = run.solve(&mut KPointHartreeFock::new(&lattice, nt));
    let (t, window, nfft) = (50i64, 40usize, 256usize);
    let rows = tr_arpes_rows_with(
        |k| {
            (0..SPIN)
                .map(|spin| spectral_diagonal(g.get(KPointIdx(k), spin), t, window, nfft, h))
                .collect()
        },
        2,
        &[],
        &[],
        2.5,
        None,
        |mat, o| mat.get(o, o).re,
    );
    assert_eq!(rows.len(), 2 * 2 * nfft);
    assert!(rows.iter().all(|r| r.len() == 5));
    let mut worst = 0.0f64;
    for k in 0..2 {
        let full: Vec<Spectrum> = (0..SPIN)
            .map(|spin| spectral_function(g.get(KPointIdx(k), spin), t, window, nfft, h))
            .collect();
        for o in 0..2 {
            let block = &rows[(k * 2 + o) * nfft..(k * 2 + o + 1) * nfft];
            assert!(block.iter().all(|r| r[1] == k as f64 && r[2] == o as f64));
        }
        for p in 0..nfft {
            let trace: f64 = (0..SPIN)
                .map(|spin| (0..2).map(|o| full[spin].a[p].get(o, o).re).sum::<f64>())
                .sum();
            let sum: f64 = (0..2).map(|o| rows[(k * 2 + o) * nfft + p][4]).sum();
            worst = worst.max((sum - trace).abs());
        }
    }
    eprintln!("W3-4: |sum_orb A_oo - tr A| {worst:.3e}");
    assert!(worst <= 1e-12, "{worst:.3e}");
}

/// The Hubbard dimer `t = 2` without interaction at `mu = 0` on the
/// spectrum grid (the poles of every site at `- 2` and `2`), with the
/// time-resolved density of states and the quasiparticle rows at
/// `T = 50`.
const DIMER_TWO_TIME: &str = "[cluster]\nsites = 2\norbitals = 1\nonsite = [0.0, 0.0]\n\
                              hopping = [{ i = 0, j = 1, t = 2.0 }]\nu = [0.0, 0.0]\nmu = 0.0\n\
                              [solver]\nnt = 100\nntau = 128\ntmax = 5.0\nbeta = 5.0\norder = 4\n\
                              threads = 2\n[observables]\nlist = [\"dos_t\", \"quasiparticle\"]\n\
                              [observables.dos_t]\nt = [50]\nwindow = 40\nnfft = 256\n\
                              [observables.quasiparticle]\nt = [50]\nwindow = 40\nnfft = 256\n";

/// Case W3-2: `dos_t.txt` of the free dimer, `# t omega A` at `T = 50`,
/// has its peaks at `- t` and `t` within one frequency spacing.
#[test]
fn w3_2_dimer_dos_t_peaks_at_the_poles() {
    let dir = scratch("w3-dimer");
    execute(&cluster_config(DIMER_TWO_TIME, &dir).unwrap(), &mut |_| {}).unwrap();
    assert_eq!(
        fs::read_to_string(dir.join("dos_t.txt"))
            .unwrap()
            .lines()
            .next(),
        Some("# t omega A")
    );
    let rows = read_table(&dir.join("dos_t.txt"));
    assert_eq!(rows.len(), 256);
    assert!(rows.iter().all(|row| row.len() == 3 && row[0] == 2.5));
    let (mut low, mut high) = ((f64::NAN, f64::NEG_INFINITY), (f64::NAN, f64::NEG_INFINITY));
    for row in &rows {
        let best = if row[1] < 0.0 { &mut low } else { &mut high };
        if row[2] > best.1 {
            *best = (row[1], row[2]);
        }
    }
    eprintln!("W3-2: dos_t peaks at {} and {}", low.0, high.0);
    assert!((low.0 + 2.0).abs() <= DOMEGA, "{}", low.0);
    assert!((high.0 - 2.0).abs() <= DOMEGA, "{}", high.0);
    let _ = fs::remove_dir_all(&dir);
}

/// Case W3-3: `quasiparticle.txt` of the cluster is `# t site spin eps
/// height Z ReSigma ImSigma`, one row per site-orbital and spin at the
/// probe step (the spin column since V9h); the free dimer has `Z = 1`,
/// no self-energy, and the peak of the local spectrum of each spin at a
/// pole `+- t`.
#[test]
fn w3_3_dimer_quasiparticle_rows() {
    let dir = scratch("w3-quasiparticle");
    execute(&cluster_config(DIMER_TWO_TIME, &dir).unwrap(), &mut |_| {}).unwrap();
    let text = fs::read_to_string(dir.join("quasiparticle.txt")).unwrap();
    assert_eq!(
        text.lines().next(),
        Some("# t site spin eps height Z ReSigma ImSigma")
    );
    let rows = read_table(&dir.join("quasiparticle.txt"));
    assert_eq!(rows.len(), 4);
    for (n, row) in rows.iter().enumerate() {
        // the site-orbital, then the spin
        let (i, spin) = (n / 2, n % 2);
        assert_eq!(row.len(), 8);
        assert_eq!(row[0], 2.5);
        assert_eq!((row[1], row[2]), (i as f64, spin as f64));
        eprintln!(
            "W3-3: site {i}, spin {spin}: eps {}, height {}, Z {}, ReSigma {}, ImSigma {}",
            row[3], row[4], row[5], row[6], row[7]
        );
        assert!((row[3].abs() - 2.0).abs() <= DOMEGA, "{}", row[3]);
        assert!(row[4] > 0.0);
        assert!((row[5] - 1.0).abs() <= 1e-15, "{}", row[5]);
        assert!(
            row[6].abs() <= 1e-15 && row[7].abs() <= 1e-15,
            "{} {}",
            row[6],
            row[7]
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

// --- W4: the quantities computed but not written ---

/// Case W4a: `density.txt` of a Holstein run carries the occupation of
/// every k point before the one of the cell, as the file of the `lattice`
/// table (the k points unweighted, their mean the cell); for the free
/// electrons of `FREE_PHONONS` (`g = 0`) they are `2 f (eps_k - mu)`
/// with `eps_k - mu = - 3, - 1, 1, - 1` (the Matsubara grid of 24
/// intervals leaves the quadrature error, measured).
#[test]
fn w4a_holstein_density_carries_the_k_points() {
    let dir = scratch("w4a-density");
    let config = config_model(FREE_PHONONS, &dir, Model::Holstein, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let text = fs::read_to_string(dir.join("density.txt")).unwrap();
    assert_eq!(text.lines().next(), Some("# t n_k0 n_k1 n_k2 n_k3 n_cell"));
    let rows = read_table(&dir.join("density.txt"));
    assert_eq!(rows.len(), 21);
    let f = |eps: f64| 1.0 / (1.0 + (5.0 * eps).exp());
    let (mut sum, mut free) = (0.0f64, 0.0f64);
    for (k, row) in rows.iter().enumerate() {
        assert_eq!(row.len(), 6);
        assert!((row[0] - k as f64 * 0.05).abs() <= 1e-12);
        let n_k: f64 = row[1..5].iter().sum::<f64>() / 4.0;
        sum = sum.max((n_k - row[5]).abs());
        for (q, eps) in [-3.0, -1.0, 1.0, -1.0].into_iter().enumerate() {
            free = free.max((row[1 + q] - 2.0 * f(eps)).abs());
        }
    }
    eprintln!("W4a: |mean_k n_k - n_cell| {sum:.3e}, |n_k - 2 f (eps_k - mu)| {free:.3e}");
    assert!(sum <= 1e-12, "{sum:.3e}");
    assert!(free <= 2e-4, "{free:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case W4b: `phonon_fluctuation.txt` is `# t q x2 p2`, the four modes at
/// every step; the phonon number of the second moments of a row is the
/// `n_ph (q)` of `phonon_occupation.txt` of the same step and mode, and
/// for the free phonons `n_B (Omega_q)`.
#[test]
fn w4b_phonon_fluctuation_matches_the_occupation() {
    let dir = scratch("w4b-fluctuation");
    let text = FREE_PHONONS.replace(
        "\"phonon_occupation\"]",
        "\"phonon_occupation\", \"phonon_fluctuation\"]",
    );
    let config = config_model(&text, &dir, Model::Holstein, Preset::Default).unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let text = fs::read_to_string(dir.join("phonon_fluctuation.txt")).unwrap();
    assert_eq!(text.lines().next(), Some("# t q x2 p2"));
    let rows = read_table(&dir.join("phonon_fluctuation.txt"));
    let modes = read_table(&dir.join("phonon_occupation.txt"));
    assert_eq!(rows.len(), 4 * 21);
    assert_eq!(modes.len(), rows.len());
    let (mut same, mut bose) = (0.0f64, 0.0f64);
    for (row, mode) in rows.iter().zip(&modes) {
        assert_eq!(row.len(), 4);
        assert_eq!(row[0], mode[0]);
        assert_eq!(row[1], mode[1]);
        let number = phonon_number(row[2], row[3]);
        same = same.max((number - mode[2]).abs());
        let n_b = 1.0 / ((5.0 * OMEGA[row[1] as usize]).exp() - 1.0);
        bose = bose.max((number - n_b).abs());
    }
    eprintln!("W4b: |phonon_number (x2, p2) - n_ph (q)| {same:.3e}, |n_ph (q) - n_B| {bose:.3e}");
    assert!(same <= 1e-12, "{same:.3e}");
    assert!(bose <= 1e-5, "{bose:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case W4c: `fdt_temperature` writes `fdt_peaks.txt` next to `fdt.txt`:
/// `# t eps height occupation`, the maxima of the diagonal elements of
/// the spectra of every probe step with the occupation of the lesser
/// component there; on the free ring of `FDT_RING` each probe step has
/// its four peaks (one per `(k, spin)` block), all with an occupation
/// between 0 and 1, and the report lists `fdt.txt` then `fdt_peaks.txt`.
#[test]
fn w4c_fdt_peaks_file() {
    let dir = scratch("w4c-fdt-peaks");
    let ring = config(FDT_RING, &dir, Preset::Default).unwrap();
    let report = execute(&ring, &mut |_| {}).unwrap();
    let fit = report.files.iter().position(|f| f == "fdt.txt").unwrap();
    assert_eq!(report.files[fit + 1], "fdt_peaks.txt");
    let text = fs::read_to_string(dir.join("fdt_peaks.txt")).unwrap();
    assert_eq!(text.lines().next(), Some("# t eps height occupation"));
    let rows = read_table(&dir.join("fdt_peaks.txt"));
    for row in read_table(&dir.join("fdt.txt")) {
        let peaks: Vec<&Vec<f64>> = rows.iter().filter(|r| r[0] == row[0]).collect();
        eprintln!("W4c: T {}: {} peaks, n_fit {}", row[0], peaks.len(), row[3]);
        assert_eq!(peaks.len(), row[3] as usize);
        assert!(
            peaks
                .iter()
                .all(|r| r[1].abs() <= 1.0 && r[2] > 0.0 && (0.0..=1.0).contains(&r[3]))
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The Hubbard dimer `t = 1` at `mu = 1` without interaction, at
/// Hartree-Fock, on the grid of 20 steps and 128 Matsubara intervals at
/// the order 4, with `energy_terms`: the free reference (the levels
/// `- 1` and `1` at `mu = 1`).
const W4_DIMER: &str = "[cluster]\nsites = 2\nhopping = [{ i = 0, j = 1, t = 1.0 }]\n\
                        u = [0.0, 0.0]\nmu = 1.0\n[solver]\nnt = 20\nntau = 128\n\
                        tmax = 1.0\nbeta = 5.0\norder = 4\nthreads = 2\n\
                        [observables]\nlist = [\"energy_terms\"]\n";

/// The free ring of two cells with the hopping `- 0.25` at `mu = 0` (the
/// poles `- 1 / 2` and `1 / 2`, unsaturated at `beta = 5`; the pole
/// `- 2.5` of the hopping `- 1` is saturated, `1 - f = 4e-6`, and its
/// occupation drifts by `2.4e-4` at the first propagated step at the
/// second order), on the grid of 20 steps and 128 Matsubara intervals at
/// the order 4, with `energy_terms`.
const W4_FREE_RING: &str = "[lattice]\nnk = [2]\n\
                            hopping = [{ oi = 0, oj = 0, r = [1], t = -0.25 }]\nmu = 0.0\n\
                            [solver]\nnt = 20\nntau = 128\ntmax = 1.0\nbeta = 5.0\norder = 4\n\
                            threads = 2\n[observables]\nlist = [\"energy_terms\"]\n";

/// The ring of two cells with the hopping `- 1` and the on-site `U = 1`
/// at `mu = 0.5`, at Hartree-Fock, on the same grid, with `energy_terms`.
const W4_HF_RING: &str = "[lattice]\nnk = [2]\n\
                          hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [1.0]\n\
                          mu = 0.5\n[solver]\nnt = 20\nntau = 128\ntmax = 1.0\nbeta = 5.0\n\
                          order = 4\nthreads = 2\n[observables]\nlist = [\"energy_terms\"]\n";

/// The largest difference, over the steps, between the sum of the kinetic
/// rows `kinetic` of a step and the column before `column` of
/// `energy.txt`, and the largest absolute violation of
/// `e_h + e_corr = e_pot` against the column `column` (`e_pot` of the
/// electron tables, `e_U` of Hubbard-Holstein).
fn energy_terms_gap(dir: &Path, kinetic: &str, column: usize) -> (f64, f64) {
    let kinetic = read_table(&dir.join(kinetic));
    let split = read_table(&dir.join("energy_split.txt"));
    let energy = read_table(&dir.join("energy.txt"));
    assert!(kinetic.len().is_multiple_of(energy.len()));
    assert_eq!(split.len(), energy.len());
    let per_step = kinetic.len() / energy.len();
    let (mut sum, mut total) = (0.0f64, 0.0f64);
    for (k, row) in energy.iter().enumerate() {
        assert_eq!(row[0], split[k][0]);
        assert_eq!(row[0], kinetic[k * per_step][0]);
        let e: f64 = kinetic[k * per_step..(k + 1) * per_step]
            .iter()
            .map(|r| r[2])
            .sum();
        sum = sum.max((e - row[column - 1]).abs());
        total = total.max((split[k][1] + split[k][2] - row[column]).abs());
    }
    (sum, total)
}

/// The largest absolute correlation part of `energy_split.txt`.
fn largest_correlation(dir: &Path) -> f64 {
    read_table(&dir.join("energy_split.txt"))
        .iter()
        .map(|r| r[2].abs())
        .fold(0.0, f64::max)
}

/// Case W4e-1 (free limit, cluster): on the free dimer `kinetic_site.txt`
/// (`# t site e_kin`) carries the kinetic energy per site,
/// `E_kin / 2 = f (0) - f (- 2)` (to the drift of the free propagation of
/// the dense block, `2e-6` per particle on this grid), the site sum is
/// the kinetic energy of `energy.txt` and the split of the vanishing
/// potential energy is zero; the report lists the kinetic file then
/// `energy_split.txt`.
#[test]
fn w4e_1_free_dimer_energy_terms() {
    let dir = scratch("w4e-free-dimer");
    let report = execute(&cluster_config(W4_DIMER, &dir).unwrap(), &mut |_| {}).unwrap();
    let kinetic = report
        .files
        .iter()
        .position(|f| f == "kinetic_site.txt")
        .unwrap();
    assert_eq!(report.files[kinetic + 1], "energy_split.txt");
    assert_eq!(
        fs::read_to_string(dir.join("kinetic_site.txt"))
            .unwrap()
            .lines()
            .next(),
        Some("# t site e_kin")
    );
    let (sum, total) = energy_terms_gap(&dir, "kinetic_site.txt", 2);
    let f = |eps: f64| 1.0 / (1.0 + (5.0 * eps).exp());
    let want = f(0.0) - f(-2.0);
    let mut free = 0.0f64;
    for (k, row) in read_table(&dir.join("kinetic_site.txt")).iter().enumerate() {
        assert_eq!(row.len(), 3);
        assert_eq!(row[1], (k % 2) as f64);
        free = free.max((row[2] - want).abs());
    }
    let corr = largest_correlation(&dir);
    eprintln!(
        "W4e-1: |e_kin (site) - E_kin / 2| {free:.3e}, |sum_site e_kin - e_kin| {sum:.3e}, |e_h + e_corr - e_pot| {total:.3e}, max |e_corr| {corr:.3e}"
    );
    assert!(free <= 1e-5, "{free:.3e}");
    assert!(sum <= 1e-12 && total <= 1e-12);
    assert_eq!(corr, 0.0);
    let _ = fs::remove_dir_all(&dir);
}

/// Case W4e-2 (the split sums back, cluster): on the quenched dimer of
/// N3-1 (second Born, `U: 0 -> 1`) the site sum of `kinetic_site.txt`
/// is the kinetic energy and `e_h + e_corr` the potential energy of
/// `energy.txt` at every step, with a non-zero correlation part.
#[test]
fn w4e_2_quenched_dimer_split_sums_to_the_potential_energy() {
    let dir = scratch("w4e-quenched-dimer");
    let text = dimer_quench(1.0, 5.0).replace(
        "\"double_occupancy_total\"]",
        "\"double_occupancy_total\", \"energy_terms\"]",
    );
    execute(&cluster_config(&text, &dir).unwrap(), &mut |_| {}).unwrap();
    let (sum, total) = energy_terms_gap(&dir, "kinetic_site.txt", 2);
    let corr = largest_correlation(&dir);
    eprintln!(
        "W4e-2: |sum_site e_kin - e_kin| {sum:.3e}, |e_h + e_corr - e_pot| {total:.3e}, max |e_corr| {corr:.3e}"
    );
    assert!(sum <= 1e-12 && total <= 1e-12);
    assert!(corr > 1e-6, "{corr:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case W4e-3 (lattice): on the free ring `kinetic_k.txt` (`# t k e_kin`)
/// carries `e_kin (k) = f (eps_k) eps_k` (`eps_k = - 1 / 2, 1 / 2` at
/// `mu = 0`, within the propagation error of the run) and the split is
/// zero; at Hartree-Fock (`U = 1`) the correlation part vanishes, `e_h`
/// is the potential energy and the k sum the kinetic energy at every
/// step.
#[test]
fn w4e_3_ring_from_free_to_hartree_fock() {
    for (text, free_run, name) in [
        (W4_FREE_RING, true, "w4e-free-ring"),
        (W4_HF_RING, false, "w4e-hf-ring"),
    ] {
        let dir = scratch(name);
        execute(&config(text, &dir, Preset::Default).unwrap(), &mut |_| {}).unwrap();
        assert_eq!(
            fs::read_to_string(dir.join("kinetic_k.txt"))
                .unwrap()
                .lines()
                .next(),
            Some("# t k e_kin")
        );
        let (sum, total) = energy_terms_gap(&dir, "kinetic_k.txt", 2);
        let f = |eps: f64| 1.0 / (1.0 + (5.0 * eps).exp());
        let mut free = 0.0f64;
        if free_run {
            for row in read_table(&dir.join("kinetic_k.txt")) {
                assert_eq!(row.len(), 3);
                let eps = if row[1] == 0.0 { -0.5 } else { 0.5 };
                free = free.max((row[2] - f(eps) * eps).abs());
            }
        }
        let corr = largest_correlation(&dir);
        eprintln!(
            "W4e-3 ({name}): |sum_k e_kin - e_kin| {sum:.3e}, |e_h + e_corr - e_pot| {total:.3e}, |e_kin (k) - f eps_k| {free:.3e}, max |e_corr| {corr:.3e}"
        );
        assert!(sum <= 1e-12 && total <= 1e-12);
        if free_run {
            assert!(free <= 1e-8, "{free:.3e}");
            assert_eq!(corr, 0.0);
        } else {
            assert!(corr <= 1e-14, "{corr:.3e}");
        }
        let _ = fs::remove_dir_all(&dir);
    }
}

/// Case W4e-4 (Hubbard-Holstein and Kanamori): the split of
/// Hubbard-Holstein is the electronic one, `e_h + e_corr = e_U` of
/// `energy.txt`, and the k sum is `e_0`; on a Kanamori cluster at
/// Hartree-Fock the correlation part vanishes and `e_h` is the potential
/// energy.
#[test]
fn w4e_4_hubbard_holstein_and_kanamori() {
    let dir = scratch("w4e-hubbard-holstein");
    let text = HUBBARD_HOLSTEIN_RING.replace(
        "\"phonon_occupation\"]",
        "\"phonon_occupation\", \"energy_terms\"]",
    );
    execute(
        &config_model(&text, &dir, Model::HubbardHolstein, Preset::Default).unwrap(),
        &mut |_| {},
    )
    .unwrap();
    let (sum, total) = energy_terms_gap(&dir, "kinetic_k.txt", 2);
    let corr = largest_correlation(&dir);
    eprintln!(
        "W4e-4: Hubbard-Holstein |sum_k e_kin - e_0| {sum:.3e}, |e_h + e_corr - e_U| {total:.3e}, max |e_corr| {corr:.3e}"
    );
    assert!(sum <= 1e-12 && total <= 1e-12);
    assert!(corr > 1e-6, "{corr:.3e}");
    let _ = fs::remove_dir_all(&dir);
    let dir = scratch("w4e-kanamori");
    let text = "[kanamori]\n[solver]\nnt = 10\nntau = 16\ntmax = 0.5\nbeta = 5.0\n\
                order = 2\n[observables]\nlist = [\"energy_terms\"]\n";
    execute(
        &config_model(text, &dir, Model::Kanamori, Preset::Default).unwrap(),
        &mut |_| {},
    )
    .unwrap();
    let (sum, total) = energy_terms_gap(&dir, "kinetic_site.txt", 2);
    let corr = largest_correlation(&dir);
    eprintln!(
        "W4e-4: Kanamori |sum_site e_kin - e_kin| {sum:.3e}, |e_h + e_corr - e_pot| {total:.3e}, max |e_corr| {corr:.3e}"
    );
    assert!(sum <= 1e-12 && total <= 1e-12);
    assert!(corr <= 1e-14, "{corr:.3e}");
    let _ = fs::remove_dir_all(&dir);
}

/// Case S3-5 (V6a and V6c of the v4 plan): `ldos.txt`, `dos_t.txt` and
/// `quasiparticle.txt` carry one block of rows per probe step, the
/// column `t` first, and the rows of the first step are those of the
/// single-step run; the dimer does the same for its quasiparticle rows.
/// The window `blackman` or `rect` keeps the row counts and the
/// integrated weight of the local spectrum (the spin sum `2`, to
/// `1e-6`), and the summary echoes a window that is not the default.
#[test]
fn s3_5_several_probe_steps_and_windows() {
    let single = scratch("spectra-single");
    spectrum_ring(&single);
    let single_rows = read_table(&single.join("ldos.txt"));
    let base = SPECTRUM_RING.split("[observables]").next().unwrap();
    for (shape, echoed) in [("hann", false), ("blackman", true), ("rect", true)] {
        let dir = scratch(&format!("spectra-steps-{shape}"));
        let table = |name: &str| {
            format!(
                "[observables.{name}]\nt = [50, 60]\nwindow = 40\nnfft = 256\n\
                 window_shape = \"{shape}\"\n"
            )
        };
        let observables = format!(
            "[observables]\nlist = [\"ldos\", \"dos_t\", \"quasiparticle\"]\n{}{}{}",
            table("ldos"),
            table("dos_t"),
            table("quasiparticle")
        );
        let config = config(&format!("{base}{observables}"), &dir, Preset::Default).unwrap();
        // the summary of the configuration carries the window
        let report = config.to_string();
        execute(&config, &mut |_| {}).unwrap();
        assert_eq!(
            report.contains(&format!("observables.ldos.window_shape = {shape}\n")),
            echoed,
            "{report}"
        );
        let ldos = read_table(&dir.join("ldos.txt"));
        let dos = read_table(&dir.join("dos_t.txt"));
        let qp = read_table(&dir.join("quasiparticle.txt"));
        assert_eq!((ldos.len(), dos.len(), qp.len()), (512, 512, 8), "{shape}");
        assert_eq!(
            (ldos[0].len(), dos[0].len(), qp[0].len()),
            (4, 3, 7),
            "{shape}"
        );
        assert!(
            ldos.iter()
                .chain(&dos)
                .chain(&qp)
                .all(|row| (row[0] - 2.5).abs() <= 1e-12 || (row[0] - 3.0).abs() <= 1e-12),
            "{shape}"
        );
        // the spin sum integrates to 2 at every step, whatever the window
        for (n, t) in [2.5, 3.0].into_iter().enumerate() {
            let sum: f64 = ldos
                .iter()
                .skip(n * 256)
                .take(256)
                .map(|row| row[3] * DOMEGA)
                .sum();
            eprintln!("S3-5: {shape}, t = {t}: sum rule {sum:.9}");
            assert!((sum - 2.0).abs() <= 1e-6, "{shape}: {sum:.9}");
        }
        // the Hann window is the default: the rows of the first step are
        // those of the single-step run
        if shape == "hann" {
            for (a, b) in ldos.iter().take(256).zip(&single_rows) {
                assert_eq!(&a[1..], &b[1..]);
            }
        }
        let _ = fs::remove_dir_all(&dir);
    }

    // the dimer: one row per site-orbital, spin and probe step
    let dir = scratch("quasiparticle-steps");
    let base = DIMER.split("[observables]").next().unwrap();
    let observables = "[observables]\nlist = [\"quasiparticle\"]\n\
                       [observables.quasiparticle]\nt = [50, 60]\nwindow = 40\nnfft = 256\n";
    let config = config_model(
        &format!("{base}{observables}"),
        &dir,
        Model::Cluster,
        Preset::Default,
    )
    .unwrap();
    execute(&config, &mut |_| {}).unwrap();
    let rows = read_table(&dir.join("quasiparticle.txt"));
    assert_eq!(rows.len(), 8);
    for (n, row) in rows.iter().enumerate() {
        assert_eq!(row.len(), 8);
        assert!(
            (row[0] - if n < 4 { 2.5 } else { 3.0 }).abs() <= 1e-12,
            "{row:?}"
        );
        // the site-orbital, then the spin, twice
        assert_eq!(
            (row[1], row[2]),
            ((n / 2 % 2) as f64, (n % 2) as f64),
            "{row:?}"
        );
    }
    let _ = fs::remove_dir_all(&dir);
    let _ = fs::remove_dir_all(&single);
}

// --- V6d of the v4 plan: the Pade spectrum of the Matsubara component ---

/// The frequency spacing of the Pade grid `omega_max = 8` with the
/// default `400` frequencies.
const PADE_STEP: f64 = 16.0 / 399.0;

/// The broadening of the Pade spectrum: four output spacings.
const PADE_ETA: f64 = 4.0 * PADE_STEP;

/// The frequency of the largest `A` (the last column) among the rows
/// whose frequency column `column` is within `1` of `target`.
fn pade_peak(rows: &[Vec<f64>], column: usize, target: f64) -> f64 {
    rows.iter()
        .filter(|r| (r[column] - target).abs() <= 1.0)
        .max_by(|x, y| {
            let last = x.len() - 1;
            x[last].total_cmp(&y[last])
        })
        .map_or(f64::NAN, |r| r[column])
}

/// The weight of a spectrum: the trapezoid of the rows (the frequency in
/// the column `column`, `A` in the last one) and the Lorentzian tails of
/// the poles beyond `+ / - cutoff` for the broadening `eta`.
fn pade_weight(
    rows: &[Vec<f64>],
    column: usize,
    poles: &[(f64, f64)],
    cutoff: f64,
    eta: f64,
) -> f64 {
    let (n, last) = (rows.len(), rows[0].len() - 1);
    let step = rows[1][column] - rows[0][column];
    let trapezoid = step
        * (rows.iter().map(|r| r[last]).sum::<f64>() - 0.5 * (rows[0][last] + rows[n - 1][last]));
    let tails: f64 = poles
        .iter()
        .map(|&(e, w)| {
            w * (1.0 - ((cutoff - e) / eta).atan() / PI - ((cutoff + e) / eta).atan() / PI)
        })
        .sum();
    trapezoid + tails
}

/// The rows of the site-orbital `orb` of the site `k` (the first two
/// columns of a Pade file).
fn pade_rows(rows: &[Vec<f64>], k: usize, orb: usize) -> Vec<&Vec<f64>> {
    rows.iter()
        .filter(|r| r[0] == k as f64 && r[1] == orb as f64)
        .collect()
}

/// The free dimer with the Pade spectrum alone.
const DIMER_PADE: &str = "[cluster]\nsites = 2\norbitals = 1\nonsite = [0.0, 0.0]\n\
                         hopping = [{ i = 0, j = 1, t = 2.0 }]\nu = [0.0, 0.0]\nmu = 0.0\n\
                         [solver]\nnt = 20\nntau = 128\ntmax = 1.0\nbeta = 5.0\norder = 2\n\
                         threads = 2\n[observables]\nlist = [\"matsubara_spectrum\"]\n\
                         [observables.matsubara_spectrum]\nomega_max = 8\n";

/// Case W3-5: `matsubara_spectrum.txt` of the free dimer is `# site orb
/// spin omega A`, one row per site-orbital, spin and frequency; each
/// site and spin has the poles `- t` and `t` within an output spacing,
/// of the weight `1 / 2` each (the trapezoid and the analytic tails).
#[test]
fn w3_5_free_dimer_pade_spectrum() {
    let dir = scratch("w3-pade-dimer");
    execute(&cluster_config(DIMER_PADE, &dir).unwrap(), &mut |_| {}).unwrap();
    let text = fs::read_to_string(dir.join("matsubara_spectrum.txt")).unwrap();
    assert_eq!(text.lines().next(), Some("# site orb spin omega A"));
    let rows = read_table(&dir.join("matsubara_spectrum.txt"));
    assert_eq!(rows.len(), 1600);
    assert!(rows.iter().all(|r| r[1] == 0.0));
    let poles = [(-2.0, 0.5), (2.0, 0.5)];
    for site in 0..2 {
        for spin in 0..2 {
            let of_spin: Vec<Vec<f64>> = rows
                .iter()
                .filter(|r| r[0] == site as f64 && r[2] == spin as f64)
                .cloned()
                .collect();
            assert_eq!(of_spin.len(), 400);
            let (minus, plus) = (pade_peak(&of_spin, 3, -2.0), pade_peak(&of_spin, 3, 2.0));
            let weight = pade_weight(&of_spin, 3, &poles, 8.0, PADE_ETA);
            eprintln!("W3-5: site {site}, spin {spin}: peaks {minus} / {plus}, weight {weight:.9}");
            assert!((minus + 2.0).abs() <= PADE_STEP, "{minus}");
            assert!((plus - 2.0).abs() <= PADE_STEP, "{plus}");
            assert!((weight - 1.0).abs() <= 1e-6, "{weight:.9}");
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The Hubbard atom at `U = 0` with the Pade spectrum alone.
const ATOM_PADE: &str = "[cluster]\nsites = 1\norbitals = 1\nonsite = [0.3]\nu = [0.0]\n\
                        mu = 0.7\n[solver]\nnt = 20\nntau = 128\ntmax = 1.0\nbeta = 5.0\n\
                        order = 2\nthreads = 2\n[observables]\nlist = [\"matsubara_spectrum\"]\n\
                        [observables.matsubara_spectrum]\nomega_max = 8\n";

/// Case W3-6: the Pade spectrum of the Hubbard atom at `U = 0` carries
/// the Lehmann poles of the exact diagonalization: the poles of the two
/// sectors, both at `eps - mu`, of the unit total weight, per spin.
#[test]
fn w3_6_atom_pade_spectrum_matches_the_ed_poles() {
    let dir = scratch("w3-pade-atom");
    execute(&cluster_config(ATOM_PADE, &dir).unwrap(), &mut |_| {}).unwrap();
    let rows = read_table(&dir.join("matsubara_spectrum.txt"));
    assert_eq!(rows.len(), 800);
    assert_eq!(
        fs::read_to_string(dir.join("matsubara_spectrum.txt"))
            .unwrap()
            .lines()
            .next(),
        Some("# site orb spin omega A")
    );
    let model = HubbardModel::new(1, vec![0.3], vec![], vec![0.0], 0.7);
    let evolution = RealTimeEvolution::new(&model, &model, 5.0);
    let a = cluster_index(0, 0, 1, 0);
    let mut poles = evolution.poles(&model, a);
    poles.sort_by(|x, y| x.0.total_cmp(&y.0));
    assert!(
        poles.iter().all(|p| (p.0 + 0.4).abs() <= 1e-12),
        "{poles:?}"
    );
    let ed_weight: f64 = poles.iter().map(|p| p.1).sum();
    assert!((ed_weight - 1.0).abs() <= 1e-12, "{ed_weight}");
    for spin in 0..2 {
        let of_spin: Vec<Vec<f64>> = rows
            .iter()
            .filter(|r| r[2] == spin as f64)
            .cloned()
            .collect();
        assert_eq!(of_spin.len(), 400);
        let peak = pade_peak(&of_spin, 3, -0.4);
        let weight = pade_weight(&of_spin, 3, &[(-0.4, 1.0)], 8.0, PADE_ETA);
        eprintln!("W3-6: spin {spin}: Pade peak {peak}, ED poles {poles:?}, weight {weight:.9}");
        assert!((peak + 0.4).abs() <= PADE_STEP, "{peak}");
        assert!((weight - 1.0).abs() <= 1e-6, "{weight:.9}");
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The dimer of distinct sites with the Pade spectrum alone: the
/// on-site energies `0` and `1`, the hopping `1`, `mu = 0.5`; the levels
/// `- / + sqrt(1.25)` relative to `mu` carry the weights `0.7236` and
/// `0.2764` on site `0`, the reverse on site `1`.
const SPLIT_DIMER_PADE: &str = "[cluster]\nsites = 2\norbitals = 1\nonsite = [0.0, 1.0]\n\n                                hopping = [{ i = 0, j = 1, t = 1.0 }]\nu = [0.0, 0.0]\nmu = 0.5\n\n                                [solver]\nnt = 20\nntau = 256\ntmax = 1.0\nbeta = 5.0\norder = 2\n\n                                threads = 2\n[observables]\nlist = [\"matsubara_spectrum\"]\n\n                                [observables.matsubara_spectrum]\nomega_max = 8\n";

/// Case W3-10 (V9 of the v4 plan): the rows of a cluster carry the two
/// spins of every site-orbital of the dense block, `a = 2 m + spin`. On
/// the dimer of distinct sites the lower level is the stronger one on
/// site `0` and the weaker one on site `1`, for both spins alike: the
/// elements `(m, m)` of the dense block, read by the rows before V9,
/// gave the spin `1` of site `0` out as site `1`.
#[test]
fn w3_10_split_dimer_pade_rows_are_per_site_and_spin() {
    let dir = scratch("w3-pade-split-dimer");
    execute(
        &cluster_config(SPLIT_DIMER_PADE, &dir).unwrap(),
        &mut |_| {},
    )
    .unwrap();
    let rows = read_table(&dir.join("matsubara_spectrum.txt"));
    assert_eq!(rows.len(), 1600);
    // the levels relative to `mu`: `- / + sqrt(1.25)`
    let (low, high) = (-1.25f64.sqrt(), 1.25f64.sqrt());
    // the weights of the two levels on site 0
    let w0 = (1.0 + 0.5 / 1.25f64.sqrt()) / 2.0;
    // the heights of the broadened spectrum at the two levels: the
    // Lorentzian of a level and the tail of the other one
    let lorentz = |x: f64| PADE_ETA / PI / (x * x + PADE_ETA * PADE_ETA);
    let (l0, ld) = (lorentz(0.0), lorentz(high - low));
    let height = |of: &[Vec<f64>], target: f64| -> f64 {
        of.iter()
            .filter(|r| (r[3] - target).abs() <= 1.0)
            .map(|r| r[4])
            .fold(0.0, f64::max)
    };
    for spin in 0..2 {
        for (site, poles, ratio) in [
            (
                0,
                [(low, w0), (high, 1.0 - w0)],
                (w0 * l0 + (1.0 - w0) * ld) / ((1.0 - w0) * l0 + w0 * ld),
            ),
            (
                1,
                [(low, 1.0 - w0), (high, w0)],
                ((1.0 - w0) * l0 + w0 * ld) / (w0 * l0 + (1.0 - w0) * ld),
            ),
        ] {
            let of: Vec<Vec<f64>> = rows
                .iter()
                .filter(|r| r[0] == site as f64 && r[2] == spin as f64)
                .cloned()
                .collect();
            assert_eq!(of.len(), 400);
            let (m, p) = (pade_peak(&of, 3, low), pade_peak(&of, 3, high));
            let weight = pade_weight(&of, 3, &poles, 8.0, PADE_ETA);
            let found = height(&of, low) / height(&of, high);
            eprintln!(
                "W3-10: site {site}, spin {spin}: peaks {m} / {p}, weight {weight:.9}, height ratio {found:.4} ({ratio:.4})"
            );
            assert!((m - low).abs() <= PADE_STEP, "{m}");
            assert!((p - high).abs() <= PADE_STEP, "{p}");
            assert!((weight - 1.0).abs() <= 1e-6, "{weight:.9}");
            assert!(
                (found / ratio - 1.0).abs() <= 2e-3,
                "{found:.4} vs {ratio:.4}"
            );
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The ring at half filling with the on-site `U` at Hartree-Fock (the
/// stationary band `- 2 cos k`), the time-resolved spectrum and the Pade
/// spectrum of its two k points.
const HF_RING_SPECTRA: &str = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                              u = [2.0]\nmu = 1.0\n[solver]\nnt = 20\nntau = 256\ntmax = 1.0\n\
                              beta = 5.0\norder = 2\nthreads = 2\n[observables]\n\
                              list = [\"tr_arpes\", \"matsubara_spectrum\"]\n[observables.tr_arpes]\n\
                              t = [10]\nwindow = 8\nnfft = 512\n\
                              [observables.matsubara_spectrum]\nomega_max = 8\n";

/// Case W3-7: in the stationary state the peaks of the Pade spectrum
/// are those of the time-resolved spectrum of the probe step (within its
/// frequency spacing), at `- 2` and `2` within an output spacing, of
/// the weight `2` of the spin sum; the summary carries the parameters
/// of the sub-table.
#[test]
fn w3_7_hf_ring_pade_peaks_match_tr_arpes() {
    let dir = scratch("w3-pade-ring");
    execute(
        &config(HF_RING_SPECTRA, &dir, Preset::Default).unwrap(),
        &mut |_| {},
    )
    .unwrap();
    let summary = fs::read_to_string(dir.join("summary.txt")).unwrap();
    assert!(
        summary
            .lines()
            .any(|l| l.starts_with("observables.matsubara_spectrum.omega_max = "))
    );
    assert!(
        summary
            .lines()
            .any(|l| l == "observables.matsubara_spectrum.n_omega = 400")
    );
    let text = fs::read_to_string(dir.join("matsubara_spectrum.txt")).unwrap();
    assert_eq!(text.lines().next(), Some("# k orb omega A"));
    let pade = read_table(&dir.join("matsubara_spectrum.txt"));
    assert_eq!(pade.len(), 800);
    assert!(pade.iter().all(|r| r.len() == 4 && r[1] == 0.0));
    let arpes = read_table(&dir.join("tr_arpes.txt"));
    for k in 0..2 {
        let target = [-2.0, 2.0][k];
        let of_k: Vec<Vec<f64>> = pade.iter().filter(|r| r[0] == k as f64).cloned().collect();
        let peak = pade_peak(&of_k, 2, target);
        let weight = pade_weight(&of_k, 2, &[(target, 2.0)], 8.0, PADE_ETA);
        // the time-resolved spectrum at the probe step `T = 10` (the
        // time `0.5`): `# t k orb omega A`
        let at: Vec<Vec<f64>> = arpes
            .iter()
            .filter(|r| r[0] == 0.5 && r[1] == k as f64)
            .cloned()
            .collect();
        let resolved = pade_peak(&at, 3, target);
        eprintln!("W3-7: k {k}: Pade peak {peak}, tr_arpes peak {resolved}, weight {weight:.9}");
        assert!((peak - target).abs() <= PADE_STEP, "{peak}");
        assert!((resolved - peak).abs() <= 0.25, "{resolved} vs {peak}");
        assert!((weight - 2.0).abs() <= 1e-6, "{weight:.9}");
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The free Holstein ring of four cells (`g = 0`) with the Pade spectrum
/// of the k points `0` and `2`.
const HOLSTEIN_PADE: &str = "[holstein]\napproximation = \"migdal\"\nnk = [4]\n\
                             hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [0.0]\n\
                             mu = 1.0\ng = 0.0\nomega = [1.2, 1.0, 0.8, 1.0]\n[solver]\n\
                             nt = 20\nntau = 256\ntmax = 1.0\nbeta = 5.0\norder = 2\n\
                             threads = 2\n[observables]\nlist = [\"matsubara_spectrum\"]\n\
                             [observables.matsubara_spectrum]\nomega_max = 8\nk = [0, 2]\n";

/// Case W3-8: the Pade spectrum on the Holstein table: `# k orb omega A`
/// for the selected k points alone (the levels `- 2 cos k - mu` of the
/// free ring, of the weight `2` of the spin sum), and the summary names
/// the k points.
#[test]
fn w3_8_pade_spectrum_on_the_holstein_table() {
    let dir = run_into(Model::Holstein, HOLSTEIN_PADE, "w3-pade-holstein", 2);
    let text = fs::read_to_string(dir.join("matsubara_spectrum.txt")).unwrap();
    assert_eq!(text.lines().next(), Some("# k orb omega A"));
    let rows = read_table(&dir.join("matsubara_spectrum.txt"));
    assert_eq!(rows.len(), 800);
    assert!(rows.iter().all(|r| r[0] == 0.0 || r[0] == 2.0));
    for (k, target) in [(0usize, -3.0f64), (2, 1.0)] {
        let of_k: Vec<Vec<f64>> = pade_rows(&rows, k, 0).into_iter().cloned().collect();
        let peak = pade_peak(&of_k, 2, target);
        let weight = pade_weight(&of_k, 2, &[(target, 2.0)], 8.0, PADE_ETA);
        eprintln!("W3-8: k {k}: peak {peak}, weight {weight:.9}");
        assert!((peak - target).abs() <= PADE_STEP, "{peak}");
        assert!((weight - 2.0).abs() <= 1e-6, "{weight:.9}");
    }
    let summary = fs::read_to_string(dir.join("summary.txt")).unwrap();
    assert!(summary.contains("observables.matsubara_spectrum.k = 0 2\n"));
    let _ = fs::remove_dir_all(&dir);
}

/// Case W3-9: the sub-table of the Pade spectrum is validated: the
/// cutoff is required, `n_omega` is at least `2`, the cutoff is
/// positive, the Wigner keys are unknown here, and the k points are
/// checked against the model.
#[test]
fn w3_9_pade_parameters_are_validated() {
    let dir = scratch("w3-pade-errors");
    let sub = "[observables]\nlist = [\"matsubara_spectrum\"]\n[observables.matsubara_spectrum]\n";
    let cases = [
        (
            format!("{RING}[observables]\nlist = [\"matsubara_spectrum\"]\n"),
            "observables.matsubara_spectrum: missing required table",
        ),
        (
            format!("{RING}{sub}n_omega = 400\n"),
            "observables.matsubara_spectrum.omega_max: missing required key",
        ),
        (
            format!("{RING}{sub}omega_max = 8\nn_omega = 1\n"),
            "observables.matsubara_spectrum.n_omega (line 16): expected an integer >= 2, found 1",
        ),
        (
            format!("{RING}{sub}omega_max = 0\n"),
            "observables.matsubara_spectrum.omega_max (line 15): expected a float > 0, found 0",
        ),
        (
            format!("{RING}{sub}omega_max = 8\nwindow = 4\n"),
            "observables.matsubara_spectrum.window (line 16): unknown key",
        ),
        (
            format!("{RING}{sub}omega_max = 8\nk = [2]\n"),
            "observables.matsubara_spectrum.k.0 (line 16): k point 2 out of range: the model has 2 k point(s)",
        ),
    ];
    for (text, expected) in cases {
        let diags = config(&text, &dir, Preset::Default).unwrap_err();
        let texts: Vec<String> = diags.iter().map(|d| d.to_string()).collect();
        assert_eq!(texts, [expected.to_string()], "{text}");
    }
    let _ = fs::remove_dir_all(&dir);
}

// --- V20b: the total double occupancy with a bond, the interaction energy by channel ---

/// The real-time step of the library runs of the cases V20b.
const V20B_HSTEP: f64 = 0.05;

/// The solver table of the runs of the cases V20b through the run layer.
const V20B_SOLVER: &str = "[solver]\nnt = 10\nntau = 32\ntmax = 0.5\nbeta = 10.0\norder = 4\n";

/// The double occupancy of the determinant rule alone, and with the total
/// double occupancy.
const V20B_DETERMINANT: &str = "[observables]\nlist = [\"double_occupancy\"]\n";
const V20B_TOTAL: &str =
    "[observables]\nlist = [\"double_occupancy\", \"double_occupancy_total\"]\n";

/// The bound of `| d_U - ED | / lambda^2` at the three couplings of the
/// case V20b-2: three times the largest measured value, `3.783e-2` under
/// `tpp` at `lambda = 0.1`.
const V20B_WEAK_BOUND: f64 = 0.114;

/// The bound of the distance of the case V20b-3 for the approximations
/// whose skeleton diagrams are rings (`hf`, `2b`, `gw`): three times the
/// largest measured value, `7.5e-6` under `gw` on the dimer, the
/// truncation of the central difference (on the dimer the distance of
/// `gw` falls by about four per halving of `delta`).
const V20B_RING_BOUND: f64 = 2.3e-5;

/// The bound of the distance of the case V20b-3 for the ladders (`tpp`,
/// `tph`): three times the largest measured value, `1.54e-4` under `tph`
/// on the dimer. The distance of the ladders does not fall with `delta`:
/// on the dimer it fell with the Matsubara grid in a probe of the stage
/// (`8.0e-6` at `ntau = 48`, `4.5e-7` at `96` under `tpp`), the error of
/// the grid for the VIE2 solve of the ladder.
const V20B_LADDER_BOUND: f64 = 4.7e-4;

/// The `[cluster]` table of the half-filled dimer with the hopping `1`,
/// `u = 1.5` and `mu = 0.75`, under `approximation`, with the bond `v` of
/// the amplitude `v` when it is given.
fn v20b_cluster_table(approximation: &str, v: Option<f64>) -> String {
    let bond = v.map_or(String::new(), |v| {
        format!("v = [{{ i = 0, j = 1, v = {v} }}]\n")
    });
    format!(
        "[cluster]\napproximation = \"{approximation}\"\nsites = 2\n\
         hopping = [{{ i = 0, j = 1, t = 1.0 }}]\nu = [1.5, 1.5]\n{bond}mu = 0.75\n"
    )
}

/// The `[lattice]` table of the ring of four cells with the hopping `1`
/// and the same keys per cell, with the nearest-neighbour bond `v` of the
/// amplitude `v` when it is given.
fn v20b_lattice_table(approximation: &str, v: Option<f64>) -> String {
    let bond = v.map_or(String::new(), |v| {
        format!("v = [{{ oi = 0, oj = 0, r = [1], v = {v} }}]\n")
    });
    format!(
        "[lattice]\napproximation = \"{approximation}\"\nnk = [4]\n\
         hopping = [{{ oi = 0, oj = 0, r = [1], t = 1.0 }}]\nu = [1.5]\n{bond}mu = 0.75\n"
    )
}

/// The rows of `double_occupancy_total.txt` of a run of the cases V20b.
fn v20b_total(dir: &Path) -> Vec<Vec<f64>> {
    read_table(&dir.join("double_occupancy_total.txt"))
}

/// Case V20b-1: the total double occupancy with a bond through the run
/// layer (`docs/theory/channels.md`, section 6). A bond of amplitude zero
/// gives the file of the model without the bond (items 1 and 2); under
/// Hartree-Fock the rows are the determinant rule of
/// `double_occupancy.txt` (item 3); the solve is untouched: `energy.txt`
/// and `density.txt` are the same with and without the observable in the
/// list, and the file is the same at one and two threads (item 7).
#[test]
fn v20b_1_the_channel_through_the_run_layer() {
    type Table = fn(&str, Option<f64>) -> String;
    for (model, table, label) in [
        (Model::Cluster, v20b_cluster_table as Table, "cluster"),
        (Model::Lattice, v20b_lattice_table as Table, "lattice"),
    ] {
        // a bond of amplitude zero: the channel is the potential energy itself
        let free = run_into(
            model,
            &format!("{}{V20B_SOLVER}{V20B_TOTAL}", table("2b", None)),
            &format!("v20b-1-{label}-free"),
            1,
        );
        let zero = run_into(
            model,
            &format!("{}{V20B_SOLVER}{V20B_TOTAL}", table("2b", Some(0.0))),
            &format!("v20b-1-{label}-zero"),
            1,
        );
        let (free_rows, zero_rows) = (v20b_total(&free), v20b_total(&zero));
        let _ = fs::remove_dir_all(&free);
        let _ = fs::remove_dir_all(&zero);
        assert_eq!(free_rows.len(), 11, "{label}");
        assert_eq!(zero_rows.len(), free_rows.len(), "{label}");
        let worst = free_rows
            .iter()
            .zip(&zero_rows)
            .map(|(a, b)| (a[1] - b[1]).abs())
            .fold(0.0, f64::max);
        eprintln!(
            "V20b-1: {label}: a bond of amplitude zero against the model without the bond: {} rows, |d_U - d_U| {worst:.3e}",
            free_rows.len()
        );
        assert!(worst <= 1e-12, "{label}: {worst:.3e}");

        // Hartree-Fock: the rows are the determinant rule of `double_occupancy.txt`
        let dir = run_into(
            model,
            &format!("{}{V20B_SOLVER}{V20B_TOTAL}", table("hf", Some(0.5))),
            &format!("v20b-1-{label}-hf"),
            1,
        );
        let total = v20b_total(&dir);
        let determinant = read_table(&dir.join("double_occupancy.txt"));
        let _ = fs::remove_dir_all(&dir);
        // `# t site orb d` for a cluster, two rows per step; `# t d` for a lattice
        let (per_step, column) = if model == Model::Cluster {
            (2, 3)
        } else {
            (1, 1)
        };
        assert_eq!(determinant.len(), per_step * total.len(), "{label}");
        let worst = total
            .iter()
            .enumerate()
            .map(|(i, d)| {
                let rule: f64 = determinant[per_step * i..per_step * (i + 1)]
                    .iter()
                    .map(|row| row[column])
                    .sum();
                (d[1] - rule).abs()
            })
            .fold(0.0, f64::max);
        eprintln!("V20b-1: {label}: Hartree-Fock, |d_U - sum_i d_i| {worst:.3e}");
        assert!(worst <= 1e-12, "{label}: Hartree-Fock {worst:.3e}");

        // the solve is untouched, and the file does not depend on the threads
        let plain = run_into(
            model,
            &format!("{}{V20B_SOLVER}{V20B_DETERMINANT}", table("gw", Some(0.3))),
            &format!("v20b-1-{label}-plain"),
            1,
        );
        let with = run_into(
            model,
            &format!("{}{V20B_SOLVER}{V20B_TOTAL}", table("gw", Some(0.3))),
            &format!("v20b-1-{label}-with"),
            1,
        );
        let two = run_into(
            model,
            &format!("{}{V20B_SOLVER}{V20B_TOTAL}", table("gw", Some(0.3))),
            &format!("v20b-1-{label}-two-threads"),
            2,
        );
        for file in ["energy.txt", "density.txt"] {
            let a = fs::read_to_string(plain.join(file)).unwrap();
            let b = fs::read_to_string(with.join(file)).unwrap();
            assert!(a == b, "{label}: {file} changed with the channel");
        }
        let a = fs::read_to_string(with.join("double_occupancy_total.txt")).unwrap();
        let b = fs::read_to_string(two.join("double_occupancy_total.txt")).unwrap();
        for dir in [&plain, &with, &two] {
            let _ = fs::remove_dir_all(dir);
        }
        eprintln!(
            "V20b-1: {label}: gw with a bond: {} rows at one and two threads, equal {}",
            a.lines().count() - 1,
            a == b
        );
        assert!(a == b, "{label}: the file depends on the number of threads");
    }
}

/// The approximations of the cluster that take a bond, behind
/// `SelfEnergy`, with their instantaneous block and their channel.
enum ClusterApprox {
    /// `hf`.
    HartreeFock(HartreeFock),

    /// `2b`.
    SecondBorn(SecondBorn),

    /// `gw`.
    Gw(GW),

    /// `tpp`.
    Tpp(TMatrixPP),

    /// `tph`.
    Tph(TMatrixPH),
}

impl ClusterApprox {
    /// The approximation `name` of `cluster` on a grid with `nt` steps
    /// of `hstep`.
    fn new(name: &str, cluster: &Cluster, nt: i64, hstep: f64) -> ClusterApprox {
        match name {
            "hf" => ClusterApprox::HartreeFock(HartreeFock::new(cluster, nt)),
            "2b" => ClusterApprox::SecondBorn(SecondBorn::new(cluster, nt, hstep)),
            "gw" => ClusterApprox::Gw(GW::new(cluster, nt, hstep)),
            "tpp" => ClusterApprox::Tpp(TMatrixPP::new(cluster, nt, hstep)),
            "tph" => ClusterApprox::Tph(TMatrixPH::new(cluster, nt, hstep)),
            other => panic!("V20b: no cluster approximation {other}"),
        }
    }

    /// The approximation behind the trait.
    fn solver(&mut self) -> &mut dyn SelfEnergy {
        match self {
            ClusterApprox::HartreeFock(a) => a,
            ClusterApprox::SecondBorn(a) => a,
            ClusterApprox::Gw(a) => a,
            ClusterApprox::Tpp(a) => a,
            ClusterApprox::Tph(a) => a,
        }
    }

    /// `Sigma^HF` of the library step `tstp` of the latest evaluation.
    fn sigma_h(&self, tstp: i64) -> &DenseMat {
        match self {
            ClusterApprox::HartreeFock(a) => a.sigma_at(tstp),
            ClusterApprox::SecondBorn(a) => a.sigma_hartree_at(tstp),
            ClusterApprox::Gw(a) => a.sigma_hartree_at(tstp),
            ClusterApprox::Tpp(a) => a.sigma_hartree_at(tstp),
            ClusterApprox::Tph(a) => a.sigma_hartree_at(tstp),
        }
    }

    /// The channel of the interaction energy of the latest evaluation.
    fn channel(&self) -> Option<&[f64]> {
        match self {
            ClusterApprox::HartreeFock(a) => a.hubbard_channel(),
            ClusterApprox::SecondBorn(a) => a.hubbard_channel(),
            ClusterApprox::Gw(a) => a.hubbard_channel(),
            ClusterApprox::Tpp(a) => a.hubbard_channel(),
            ClusterApprox::Tph(a) => a.hubbard_channel(),
        }
    }
}

/// The approximations of the lattice that take a bond, behind
/// `SelfEnergy`, with their instantaneous blocks and their channel.
enum LatticeApprox {
    /// `hf`.
    HartreeFock(KPointHartreeFock),

    /// `2b`.
    SecondBorn(KPointSecondBorn),

    /// `gw`.
    Gw(KPointGW),

    /// `tpp`.
    Tpp(KPointTPP),

    /// `tph`.
    Tph(KPointTPH),
}

impl LatticeApprox {
    /// The approximation `name` of `lattice` on a grid with `nt` steps
    /// of `hstep`.
    fn new(name: &str, lattice: &Lattice, nt: i64, hstep: f64) -> LatticeApprox {
        match name {
            "hf" => LatticeApprox::HartreeFock(KPointHartreeFock::new(lattice, nt)),
            "2b" => LatticeApprox::SecondBorn(KPointSecondBorn::new(lattice, nt, hstep)),
            "gw" => LatticeApprox::Gw(KPointGW::new(lattice, nt, hstep)),
            "tpp" => LatticeApprox::Tpp(KPointTPP::new(lattice, nt, hstep)),
            "tph" => LatticeApprox::Tph(KPointTPH::new_spin_symmetric(lattice, nt, hstep)),
            other => panic!("V20b: no lattice approximation {other}"),
        }
    }

    /// The approximation behind the trait.
    fn solver(&mut self) -> &mut dyn SelfEnergy {
        match self {
            LatticeApprox::HartreeFock(a) => a,
            LatticeApprox::SecondBorn(a) => a,
            LatticeApprox::Gw(a) => a,
            LatticeApprox::Tpp(a) => a,
            LatticeApprox::Tph(a) => a,
        }
    }

    /// `Sigma^HF` of the k point `k` and the spin `spin` at the library
    /// step `tstp` of the latest evaluation.
    fn sigma_h(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        match self {
            LatticeApprox::HartreeFock(a) => a.sigma_at(tstp, k, spin),
            LatticeApprox::SecondBorn(a) => a.sigma_at(tstp, k, spin),
            LatticeApprox::Gw(a) => a.sigma_at(tstp, k, spin),
            LatticeApprox::Tpp(a) => a.sigma_at(tstp, k, spin),
            LatticeApprox::Tph(a) => a.sigma_at(tstp, k, spin),
        }
    }

    /// The channel of the interaction energy of the latest evaluation.
    fn channel(&self) -> Option<&[f64]> {
        match self {
            LatticeApprox::HartreeFock(a) => a.hubbard_channel(),
            LatticeApprox::SecondBorn(a) => a.hubbard_channel(),
            LatticeApprox::Gw(a) => a.hubbard_channel(),
            LatticeApprox::Tpp(a) => a.hubbard_channel(),
            LatticeApprox::Tph(a) => a.hubbard_channel(),
        }
    }
}

/// The error of the total double occupancy of the Matsubara slot, the
/// last entry of the channel, under `name`: the dimer `U = lambda`,
/// `V = lambda / 2`, `mu = 0.3`, against the exact thermal state.
fn v20b_weak_coupling(name: &str, lambda: f64) -> f64 {
    let dimer = |u: f64, v: f64| {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(u); 2],
            vec![(0, 1, Coupling::constant(v))],
            Coupling::constant(0.3),
        )
        .unwrap()
    };
    let run = Run::with_grid(&dimer(lambda, lambda / 2.0), 4, 0.5, 4, 24, 5.0, V20B_HSTEP);
    let mut approx = ClusterApprox::new(
        name,
        &dimer(lambda, lambda / 2.0),
        run.contour.nt,
        V20B_HSTEP,
    );
    approx.solver().resolve_channels();
    let _ = run.solve(approx.solver());
    let channel = approx
        .channel()
        .expect("the channel is resolved with a bond");
    let d_u = channel[channel.len() - 1] / lambda;
    let model = HubbardModel::new(2, vec![0.0; 2], vec![(0, 1, 1.0)], vec![lambda; 2], 0.3)
        .with_v(vec![(0, 1, lambda / 2.0)]);
    let state = ThermalState::new(&model, 5.0);
    let exact: f64 = (0..2).map(|i| state.double_occupancy(&model, i)).sum();
    (d_u - exact).abs()
}

/// Case V20b-2: the first-order coefficient of the total double occupancy
/// with a bond is exact (`docs/theory/channels.md`, section 6, item 4): on
/// the Matsubara slot of the dimer `U = lambda`, `V = lambda / 2` the
/// error of `d_U` against the exact thermal state is of the order
/// `lambda^2` for `2b`, `gw`, `tpp` and `tph`: bounded over `lambda^2` at
/// `lambda = 0.4, 0.2, 0.1`, and at most a fifth of its value at `0.4`
/// when `lambda` is at `0.1`; under Hartree-Fock, which lacks the
/// first-order correlation term, the ratio stays above a fifth (the order
/// `lambda` keeps a quarter).
#[test]
fn v20b_2_weak_coupling_with_a_bond_against_ed() {
    let mut worst = 0.0f64;
    let mut first_order = 0.0f64;
    for name in ["hf", "2b", "gw", "tpp", "tph"] {
        let errors: Vec<f64> = [0.4, 0.2, 0.1]
            .map(|lambda| v20b_weak_coupling(name, lambda))
            .to_vec();
        eprintln!(
            "V20b-2: {name}: |d_U - ED| at lambda 0.4 / 0.2 / 0.1: {:.3e} / {:.3e} / {:.3e}; over lambda^2: {:.3e} / {:.3e} / {:.3e}; e (0.1) / e (0.4) {:.3}",
            errors[0],
            errors[1],
            errors[2],
            errors[0] / 0.16,
            errors[1] / 0.04,
            errors[2] / 0.01,
            errors[2] / errors[0]
        );
        if name == "hf" {
            first_order = errors[2] / errors[0];
        } else {
            worst = worst
                .max(errors[0] / 0.16)
                .max(errors[1] / 0.04)
                .max(errors[2] / 0.01);
            assert!(
                errors[2] <= 0.2 * errors[0],
                "{name}: the error is not of the order lambda^2"
            );
        }
    }
    assert!(
        worst <= V20B_WEAK_BOUND,
        "|d_U - ED| over lambda^2: {worst:.3e}"
    );
    assert!(
        first_order > 0.2,
        "Hartree-Fock: e (0.1) / e (0.4) {first_order:.3}, not the order lambda"
    );
}

/// The intervals of the composite Simpson rule of the cases V20b-3.
const V20B_INTERVALS: usize = 64;

/// The relative step of the central difference of the cases V20b-3.
const V20B_DELTA: f64 = 0.01;

/// The bound of the distance of the coupling-constant integral from
/// `e_h + e_corr / 2` under the second Born: the measured value is
/// `2.2e-16`, the rounding of the integral.
const V20B_INTEGRAL_BOUND: f64 = 1e-12;

/// The input `g` with every stored element scaled by `lambda`.
fn v20b_scaled(g: &GreenSet, lambda: f64, contour: &Contour) -> GreenSet {
    let mut out = GreenSet::zeros(contour, g.layout(), g.n_points());
    for (a, b) in out.iter_mut().zip(g.iter()) {
        for (x, y) in a.mat.raw_mut().iter_mut().zip(b.mat.raw()) {
            *x = y.scale(lambda);
        }
        for (x, y) in a.ret.raw_mut().iter_mut().zip(b.ret.raw()) {
            *x = y.scale(lambda);
        }
        for (x, y) in a.less.raw_mut().iter_mut().zip(b.less.raw()) {
            *x = y.scale(lambda);
        }
        for (x, y) in a.lmix.raw_mut().iter_mut().zip(b.lmix.raw()) {
            *x = y.scale(lambda);
        }
    }
    out
}

/// The integral of `f` over `[0, 1]`, `f` given at the `intervals + 1`
/// points `i / intervals`, by the composite Simpson rule; `intervals` is
/// even.
fn v20b_simpson(intervals: usize, f: impl Fn(usize) -> f64) -> f64 {
    let h = 1.0 / intervals as f64;
    let mut sum = f(0) + f(intervals);
    for i in 1..intervals {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(i);
    }
    sum * h / 3.0
}

/// The Luttinger-Ward functional of the fixed `g` on the Matsubara slot
/// under the cluster approximation that `make` builds: the
/// coupling-constant integral
/// `Phi [ G ] = int_0^1 d lambda Tr [ Sigma [ lambda G ] G ]`, twice
/// `E_pot ( Sigma [ lambda G ], G )` with `E_pot` the Hartree-Fock part
/// and the Galitskii term over the unscaled `G`, by the composite Simpson
/// rule with `intervals` intervals; the integrand vanishes at
/// `lambda = 0`, where `Sigma [ 0 ] = 0`.
fn v20b_functional_cluster(
    run: &Run,
    g: &GreenSet,
    make: &dyn Fn() -> ClusterApprox,
    intervals: usize,
) -> f64 {
    let ctx = run.ctx();
    let gb = g.get(KPointIdx(0), 0);
    let rho = density_matrix(gb, MATSUBARA);
    let (beta, dt) = (run.contour.beta, run.contour.dt());
    // `(e_h, e_corr)` of `Sigma [ lambda g ]` with `g`
    let value = |lambda: f64| -> (f64, f64) {
        let mut approx = make();
        let scaled = v20b_scaled(g, lambda, &run.contour);
        let mut sigma = run.greens();
        let mut h_eff = run.h.clone();
        approx
            .solver()
            .matsubara(&ctx, &scaled, &mut sigma, &mut h_eff)
            .unwrap();
        (
            hf_potential_energy(approx.sigma_h(MATSUBARA), &rho),
            correlation_energy(
                MATSUBARA,
                gb,
                sigma.get(KPointIdx(0), 0),
                &run.integ,
                beta,
                dt,
            ),
        )
    };
    v20b_simpson(intervals, |i| {
        let lambda = i as f64 / intervals as f64;
        let (e_h, e_corr) = value(lambda);
        2.0 * (e_h + e_corr)
    })
}

/// The Luttinger-Ward functional of the fixed `g` on the Matsubara slot
/// under the lattice approximation that `make` builds: the
/// coupling-constant integral of `v20b_functional_cluster` over the sum
/// of the blocks `(k, spin)`.
fn v20b_functional_lattice(
    run: &LatticeRun,
    g: &GreenSet,
    make: &dyn Fn() -> LatticeApprox,
    intervals: usize,
) -> f64 {
    let ctx = run.ctx();
    let (beta, dt) = (run.contour.beta, run.contour.dt());
    // `(e_h, e_corr)` of `Sigma [ lambda g ]` with `g`
    let value = |lambda: f64| -> (f64, f64) {
        let mut approx = make();
        let scaled = v20b_scaled(g, lambda, &run.contour);
        let mut sigma = run.greens();
        let mut h_eff = run.h.clone();
        approx
            .solver()
            .matsubara(&ctx, &scaled, &mut sigma, &mut h_eff)
            .unwrap();
        let mut sigma_h = Vec::with_capacity(run.lattice.nk() * SPIN);
        for k in 0..run.lattice.nk() {
            for spin in 0..SPIN {
                sigma_h.push(approx.sigma_h(MATSUBARA, k, spin).clone());
            }
        }
        let e_h = hf_potential_energy_k(MATSUBARA, &run.lattice, g, &sigma_h);
        let total = potential_energy(
            MATSUBARA,
            &run.lattice,
            g,
            &sigma,
            &sigma_h,
            &run.integ,
            beta,
            dt,
        );
        (e_h, total - e_h)
    };
    v20b_simpson(intervals, |i| {
        let lambda = i as f64 / intervals as f64;
        let (e_h, e_corr) = value(lambda);
        2.0 * (e_h + e_corr)
    })
}

/// The dimer with the hopping `1`, the on-site `u`, the bond `v` and the
/// chemical potential `mu`.
fn v20b_dimer(u: f64, v: f64, mu: f64) -> Cluster {
    Cluster::new(
        2,
        1,
        vec![Coupling::constant(0.0); 2],
        vec![(0, 1, Coupling::constant(1.0))],
        vec![Coupling::constant(u); 2],
        vec![(0, 1, Coupling::constant(v))],
        Coupling::constant(mu),
    )
    .unwrap()
}

/// Case V20b-3 under `name` on the cluster: the dimer `U = 2`, `V = 1`,
/// `mu = 1`; the distance on the Matsubara slot between `d_U` of the
/// channel and the central difference at fixed `G` of the Luttinger-Ward
/// functional, every on-site coupling scaled by `1 +- delta` and the bond
/// unchanged.
fn v20b_functional_cluster_distance(name: &str, delta: f64, intervals: usize) -> f64 {
    let u = 2.0;
    let cluster = v20b_dimer(u, 1.0, 1.0);
    let run = Run::with_grid(&cluster, 4, 0.5, 4, 24, 5.0, V20B_HSTEP);
    let mut approx = ClusterApprox::new(name, &cluster, run.contour.nt, V20B_HSTEP);
    approx.solver().resolve_channels();
    let (g, _) = run.solve(approx.solver());
    let channel = approx
        .channel()
        .expect("the channel is resolved with a bond")
        .to_vec();
    let functional = |u: f64| {
        let scaled_cluster = v20b_dimer(u, 1.0, 1.0);
        let make = || ClusterApprox::new(name, &scaled_cluster, run.contour.nt, V20B_HSTEP);
        v20b_functional_cluster(&run, &g, &make, intervals)
    };
    let difference =
        (functional((1.0 + delta) * u) - functional((1.0 - delta) * u)) / (2.0 * delta * u);
    (difference - channel[channel.len() - 1] / u).abs()
}

/// Case V20b-3 under `name` on the lattice: the ring of four cells with
/// the hopping `- 1`, `U = 2`, `V = 1`, `mu = 1`; the distance on the
/// Matsubara slot between `d_U` of the channel and the central difference
/// at fixed `G` of the Luttinger-Ward functional.
fn v20b_functional_lattice_distance(name: &str, delta: f64, intervals: usize) -> f64 {
    let u = 2.0;
    let ring =
        |u: f64| ring_with_bonds(4, -1.0, Coupling::constant(u), Coupling::constant(1.0), 1.0);
    let run = LatticeRun::with_grid(&ring(u), 4, 0.5, 4, 24, 5.0, V20B_HSTEP);
    let mut approx = LatticeApprox::new(name, &ring(u), run.contour.nt, V20B_HSTEP);
    approx.solver().resolve_channels();
    let (g, _) = run.solve(approx.solver());
    let channel = approx
        .channel()
        .expect("the channel is resolved with a bond")
        .to_vec();
    let functional = |u: f64| {
        let scaled_ring = ring(u);
        let make = || LatticeApprox::new(name, &scaled_ring, run.contour.nt, V20B_HSTEP);
        v20b_functional_lattice(&run, &g, &make, intervals)
    };
    let difference =
        (functional((1.0 + delta) * u) - functional((1.0 - delta) * u)) / (2.0 * delta * u);
    (difference - channel[channel.len() - 1] / u).abs()
}

/// The check of the integral itself under the second Born, whose skeleton
/// diagrams are of the second order: the functional of the fixed `G` is
/// `e_h + e_corr / 2` there; the distance of the two on the dimer `U = 2`,
/// `V = 1`, `mu = 1`.
fn v20b_born_functional_identity() -> f64 {
    let cluster = v20b_dimer(2.0, 1.0, 1.0);
    let run = Run::with_grid(&cluster, 4, 0.5, 4, 24, 5.0, V20B_HSTEP);
    let mut approx = ClusterApprox::new("2b", &cluster, run.contour.nt, V20B_HSTEP);
    let (g, _) = run.solve(approx.solver());
    let make = || ClusterApprox::new("2b", &cluster, run.contour.nt, V20B_HSTEP);
    let functional = v20b_functional_cluster(&run, &g, &make, V20B_INTERVALS);
    let mut direct = make();
    let mut sigma = run.greens();
    let mut h_eff = run.h.clone();
    direct
        .solver()
        .matsubara(&run.ctx(), &g, &mut sigma, &mut h_eff)
        .unwrap();
    let gb = g.get(KPointIdx(0), 0);
    let rho = density_matrix(gb, MATSUBARA);
    let expected = hf_potential_energy(direct.sigma_h(MATSUBARA), &rho)
        + 0.5
            * correlation_energy(
                MATSUBARA,
                gb,
                sigma.get(KPointIdx(0), 0),
                &run.integ,
                run.contour.beta,
                run.contour.dt(),
            );
    eprintln!(
        "V20b-3: the second Born on the fixed G: the integral {functional:.12}, e_h + e_corr / 2 {expected:.12}"
    );
    (functional - expected).abs()
}

/// Case V20b-3: the Hellmann-Feynman theorem at fixed `G`
/// (`docs/theory/channels.md`, section 2 and section 6, item 5): the
/// double occupancy is the derivative at fixed `G` of the Luttinger-Ward
/// functional towards `U`, and `d_U` of the channel is that derivative on
/// the Matsubara slot: the central difference of the functional with every
/// on-site coupling scaled by `1 +- delta`, the bond unchanged, against
/// `d_U`, for `hf`, `2b`, `gw`, `tpp` and `tph` on the dimer `U = 2`,
/// `V = 1` and on the ring of four cells. The functional comes from the
/// coupling-constant integral, checked on the second Born, whose
/// functional of the fixed `G` is `e_h + e_corr / 2`. The distance of the
/// rings is the truncation of the central difference (`V20B_RING_BOUND`);
/// the distance of the ladders is the error of the Matsubara grid for
/// their VIE2 solve (`V20B_LADDER_BOUND`).
#[test]
fn v20b_3_hellmann_feynman_at_fixed_g() {
    let identity = v20b_born_functional_identity();
    eprintln!(
        "V20b-3: the integral under the second Born: |Phi - (e_h + e_corr / 2)| {identity:.3e}"
    );
    assert!(identity <= V20B_INTEGRAL_BOUND, "{identity:.3e}");
    for name in ["hf", "2b", "gw", "tpp", "tph"] {
        let cluster = v20b_functional_cluster_distance(name, V20B_DELTA, V20B_INTERVALS);
        let lattice = v20b_functional_lattice_distance(name, V20B_DELTA, V20B_INTERVALS);
        let bound = if matches!(name, "tpp" | "tph") {
            V20B_LADDER_BOUND
        } else {
            V20B_RING_BOUND
        };
        eprintln!(
            "V20b-3: {name}: |d Phi / d U - d_U| at fixed G on the Matsubara slot: cluster {cluster:.3e}, lattice {lattice:.3e}"
        );
        assert!(cluster <= bound, "{name}: cluster {cluster:.3e}");
        assert!(lattice <= bound, "{name}: lattice {lattice:.3e}");
    }
}

/// The bound of the case N3-6 on the rows with a self-bond of amplitude
/// zero against the rows without a bond. Measured on the ring of four
/// k points: `3.47e-17` (`2b`), `2.08e-17` (`gw`), `4.16e-17` (`tpp`)
/// and `1.39e-17` (`tph`); the bound leaves a margin of rounding above
/// three times the largest value.
const N3_6_ZERO_BOND_BOUND: f64 = 1e-15;

/// Case N3-6 (V29 of the v5 plan): the total double occupancy of the
/// names with the cross diagram with a self-bond
/// (`docs/theory/channels.md`, section 6). On the ring of four k points
/// at `g = 0` the file of `X+migdal+cross` with the bond is the file of
/// the lattice table under `X` with the same bond, byte for byte, for
/// `gw`, `tpp` and `tph` (the second Born is the case N3-5); a self-bond
/// of amplitude zero leaves the file of the run without the bond to the
/// bound `N3_6_ZERO_BOND_BOUND` for the four names; and `energy.txt`
/// does not change with the observable in the list.
#[test]
fn n3_6_bonded_cross_channel() {
    let solver = "[solver]\nnt = 10\nntau = 32\ntmax = 0.5\nbeta = 10.0\norder = 4\n";
    let observables = "[observables]\nlist = [\"double_occupancy_total\"]\n";
    let phonons = |name: &str, g: f64, bond: &str, list: &str| {
        format!(
            "[hubbard-holstein]\napproximation = \"{name}\"\nnk = [4]\n\
             hopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\nu = [1.5]\n\
             mu = -1.0\ng = {g}\nomega = 1.0\n{bond}{solver}{list}"
        )
    };
    let lattice = |name: &str, bond: &str, list: &str| {
        format!(
            "[lattice]\napproximation = \"{name}\"\nnk = [4]\n\
             hopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\nu = [1.5]\n\
             mu = -1.0\n{bond}{solver}{list}"
        )
    };
    let bond = "v = [{ oi = 0, oj = 0, r = [1], v = 0.3 }]\n";
    let zero = "v = [{ oi = 0, oj = 0, r = [1], v = 0.0 }]\n";
    let read = |dir: &Path, file: &str| fs::read_to_string(dir.join(file)).unwrap();
    // `g = 0` with the bond: the file of the lattice table under `X`
    for x in ["gw", "tpp", "tph"] {
        let text = phonons(&format!("{x}+migdal+cross"), 0.0, bond, observables);
        let crossed = run_into(Model::HubbardHolstein, &text, "n3-6-cross", 1);
        let plain = run_into(
            Model::Lattice,
            &lattice(x, bond, observables),
            "n3-6-lattice",
            1,
        );
        let (file, reference) = (
            read(&crossed, "double_occupancy_total.txt"),
            read(&plain, "double_occupancy_total.txt"),
        );
        let _ = fs::remove_dir_all(&crossed);
        let _ = fs::remove_dir_all(&plain);
        eprintln!(
            "N3-6: {x}: a bond, g = 0: the file of {x}+migdal+cross against the lattice {x}: {} and {} bytes, equal {}",
            file.len(),
            reference.len(),
            file == reference
        );
        assert_eq!(file, reference, "{x}");
    }
    // a self-bond of amplitude zero: the file of the run without the bond
    for x in ["2b", "gw", "tpp", "tph"] {
        let text = phonons(&format!("{x}+migdal+cross"), 0.3, "", observables);
        let plain = run_into(Model::HubbardHolstein, &text, "n3-6-free", 1);
        let text = phonons(&format!("{x}+migdal+cross"), 0.3, zero, observables);
        let keyed = run_into(Model::HubbardHolstein, &text, "n3-6-zero", 1);
        let (a, b) = (
            read_table(&plain.join("double_occupancy_total.txt")),
            read_table(&keyed.join("double_occupancy_total.txt")),
        );
        let _ = fs::remove_dir_all(&plain);
        let _ = fs::remove_dir_all(&keyed);
        assert_eq!(a.len(), b.len(), "{x}");
        let worst = a
            .iter()
            .zip(&b)
            .map(|(p, q)| (p[0] - q[0]).abs().max((p[1] - q[1]).abs()))
            .fold(0.0f64, f64::max);
        eprintln!(
            "N3-6: {x}: a self-bond of amplitude zero against no bond: {} rows, |d d_U| {worst:.3e}",
            a.len()
        );
        assert!(worst <= N3_6_ZERO_BOND_BOUND, "{x}: {worst:.3e}");
    }
    // the observable does not change the energy file
    let with = run_into(
        Model::HubbardHolstein,
        &phonons("2b+migdal+cross", 0.3, bond, observables),
        "n3-6-observed",
        1,
    );
    let without = run_into(
        Model::HubbardHolstein,
        &phonons("2b+migdal+cross", 0.3, bond, ""),
        "n3-6-plain",
        1,
    );
    let (a, b) = (read(&with, "energy.txt"), read(&without, "energy.txt"));
    let _ = fs::remove_dir_all(&with);
    let _ = fs::remove_dir_all(&without);
    eprintln!(
        "N3-6: energy.txt with and without the observable: {} and {} bytes, equal {}",
        a.len(),
        b.len(),
        a == b
    );
    assert_eq!(a, b);
}
