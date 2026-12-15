//
// Project : QuYuan (曲院)
// File    : tests/examples.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the examples of the README run by the binary
//

//! The examples of the README (`configs/*.toml`): the binary runs every
//! example on the quick preset, prints the approximation of the table,
//! writes the documented files with `nt + 1` rows, and the conservation
//! diagnostics of the report stay below the thresholds frozen per test
//! profile. Under the release profile three examples also run on the
//! release preset (the production grid). The selected components of
//! `lattice-gw.toml` are read back with the library and compared with
//! the tables of the element.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Output;

use std::process::{Command, id};
use std::str::FromStr;

use feynman::output::read_block;

const BIN: &str = env!("CARGO_BIN_EXE_feynman");

/// The threads of every example (the machine is shared).
const THREADS: &str = "4";

/// The files of the cluster examples.
const CLUSTER: [&str; 3] = ["density.txt", "energy.txt", "current.txt"];

/// The files of the atom examples (no bond, no current).
const ATOM: [&str; 2] = ["density.txt", "energy.txt"];

/// The files of the lattice examples.
const LATTICE: [&str; 3] = ["density.txt", "energy.txt", "current.txt"];

/// The files of the phonon examples.
const PHONON: [&str; 4] = ["density.txt", "phonon.txt", "energy.txt", "current.txt"];

/// The selected components of `lattice-gw.toml`.
const COMPONENTS: [&str; 6] = [
    "g_k0_s0.txt",
    "g_k0_s1.txt",
    "g_k0_s0_00_mat.dat",
    "g_k0_s0_00_ret.dat",
    "g_k0_s0_00_less.dat",
    "g_k0_s0_00_lmix.dat",
];

/// The files of the observables of `[observables]`: their lengths are
/// those of the observables, not `nt + 1`.
const OBSERVABLES: [&str; 3] = [
    "spin_density.txt",
    "double_occupancy.txt",
    "momentum_density.txt",
];

/// The files of the spectroscopic observables of `[observables]`: their
/// lengths are those of the observables, not `nt + 1`.
const SPECTRA: [&str; 3] = ["ldos.txt", "dos_t.txt", "quasiparticle.txt"];

/// The files of the time-resolved spectral function of `[observables]`:
/// its length is that of the observable, not `nt + 1`.
const TR_ARPES: [&str; 1] = ["tr_arpes.txt"];

/// The file of the optical conductivity of `[observables]`: its length
/// is the number of the positive frequencies times the probe steps, not
/// `nt + 1`.
const OPTICAL: [&str; 1] = ["optical_conductivity.txt"];

/// The file of the phonon occupation of `[observables]`: its length is
/// `(nt + 1)` times the number of the modes, not `nt + 1`.
const PHONON_OCCUPATION: [&str; 1] = ["phonon_occupation.txt"];

/// The file of the phonon spectrum of `[observables]`: its length is the
/// padded length times the number of the modes, not `nt + 1`.
const PHONON_SPECTRUM: [&str; 1] = ["phonon_spectrum.txt"];

/// One example of the quick preset.
struct Example {
    /// The subcommand.
    model: &'static str,

    /// The configuration under `configs/`.
    config: &'static str,

    /// The approximation printed in the summary.
    approximation: &'static str,

    /// The solver mode printed in the summary.
    mode: &'static str,

    /// The files written.
    files: Vec<&'static str>,

    /// The rows of every table, `nt + 1`.
    rows: usize,

    /// The equilibrium particle number `N^M` (per cell for a lattice).
    n_matsubara: f64,

    /// The threshold of `run.drift_n` in both profiles.
    tol_n: f64,

    /// The threshold of `run.drift_e` in both profiles.
    tol_e: f64,
}

/// The examples with the thresholds of the quick preset; measured in the
/// quick profile (the release build reproduces the numbers to rounding):
/// cluster-hf 5.6e-7 / 1.4e-6, cluster-2b 2.2e-6 / 5.2e-6, cluster-gw
/// 2.4e-6 / 4.2e-6, cluster-tpp 5.2e-6 / 7.5e-6, cluster-tph 4.9e-6 /
/// 5.9e-6, cluster-flex 6.4e-6 / 8.0e-6, cluster-toa 8.3e-7 / 3.4e-6, kanamori-hf 5e-15 /
/// 7e-15, kanamori-2b 6.4e-6 / 4.0e-4,
/// kanamori-tpp 3.7e-5 / 2.2e-4, kanamori-toa 3.6e-9 / 3.6e-9, kanamori-tph-full 1.0e-8 / 5.3e-8 (2026-12-08), lattice-hf 3.8e-6 / 1.1e-5, lattice-2b 3.2e-5 / 6.1e-5, lattice-gw
/// 3.4e-5 / 5.9e-5, lattice-gw-pulse 9.0e-6 / 1.0e-2 (the energy changes
/// by the work of the field), lattice-tpp 6.1e-5 / 6.3e-5, lattice-tph 6.1e-5 /
/// 6.3e-5, lattice-toa 3.2e-5 / 6.1e-5, lattice-flex 3.8e-5 / 6.9e-5,
/// holstein-migdal 9.1e-4 / 3.5e-3,
/// hubbard-holstein 6.8e-4 /
/// 2.3e-3, hubbard-holstein-cross 6.7e-4 / 2.3e-3, holstein-observables 1.5e-5 / 3.2e-5, lattice-optical 3.2e-5 /
/// 6.1e-5; lattice-oneshot 7.1e-2 / 3.2e-2 (the one-shot mode is not
/// conserving: the self-energy is evaluated on the free propagator, so
/// the drifts are large by design).
fn examples() -> Vec<Example> {
    let e = |model, config, approximation, mode, files, rows, n_matsubara, tol_n, tol_e| Example {
        model,
        config,
        approximation,
        mode,
        files,
        rows,
        n_matsubara,
        tol_n,
        tol_e,
    };
    vec![
        e(
            "cluster",
            "cluster-hf",
            "hf",
            "self-consistent",
            CLUSTER.to_vec(),
            41,
            3.0,
            1e-5,
            2e-5,
        ),
        e(
            "cluster",
            "cluster-2b",
            "2b",
            "self-consistent",
            CLUSTER.to_vec(),
            41,
            3.0,
            1e-5,
            2e-5,
        ),
        e(
            "cluster",
            "cluster-gw",
            "gw",
            "self-consistent",
            CLUSTER.to_vec(),
            41,
            3.0,
            1e-5,
            2e-5,
        ),
        e(
            "cluster",
            "cluster-tpp",
            "tpp",
            "self-consistent",
            CLUSTER.to_vec(),
            41,
            3.0,
            1e-5,
            2e-5,
        ),
        e(
            "cluster",
            "cluster-tph",
            "tph",
            "self-consistent",
            CLUSTER.to_vec(),
            41,
            3.0,
            1e-5,
            2e-5,
        ),
        e(
            "cluster",
            "cluster-flex",
            "flex",
            "self-consistent",
            CLUSTER.to_vec(),
            41,
            3.0,
            1.5e-5,
            2e-5,
        ),
        e(
            "cluster",
            "cluster-toa",
            "toa",
            "self-consistent",
            CLUSTER.to_vec(),
            41,
            3.0,
            1e-5,
            2e-5,
        ),
        e(
            "kanamori",
            "kanamori-hf",
            "hf",
            "self-consistent",
            ATOM.to_vec(),
            11,
            1.5120040569,
            1e-10,
            1e-10,
        ),
        e(
            "kanamori",
            "kanamori-2b",
            "2b",
            "self-consistent",
            ATOM.to_vec(),
            11,
            1.6736422529,
            2e-5,
            2e-3,
        ),
        e(
            "kanamori",
            "kanamori-tpp",
            "tpp",
            "self-consistent",
            ATOM.to_vec(),
            11,
            1.6674127474,
            1e-4,
            1e-3,
        ),
        e(
            "kanamori",
            "kanamori-toa",
            "toa",
            "self-consistent",
            CLUSTER.to_vec(),
            11,
            2.0086249338,
            1e-7,
            1e-7,
        ),
        e(
            "kanamori",
            "kanamori-tph-full",
            "tph-full",
            "self-consistent",
            CLUSTER.to_vec(),
            11,
            2.0237663821,
            1e-7,
            1e-7,
        ),
        e(
            "lattice",
            "lattice-hf",
            "hf",
            "self-consistent",
            LATTICE.to_vec(),
            21,
            1.0,
            2e-5,
            5e-5,
        ),
        e(
            "lattice",
            "lattice-2b",
            "2b",
            "self-consistent",
            LATTICE.to_vec(),
            21,
            1.0,
            1e-4,
            2e-4,
        ),
        e(
            "lattice",
            "lattice-gw",
            "gw",
            "self-consistent",
            [LATTICE.as_slice(), COMPONENTS.as_slice()].concat(),
            21,
            1.0,
            1e-4,
            2e-4,
        ),
        e(
            "lattice",
            "lattice-gw-pulse",
            "gw",
            "self-consistent",
            LATTICE.to_vec(),
            21,
            0.6245791911,
            2e-4,
            // the field does work on the electrons: the energy is not conserved
            5e-2,
        ),
        e(
            "lattice",
            "lattice-tpp",
            "tpp",
            "self-consistent",
            LATTICE.to_vec(),
            21,
            1.0,
            1.5e-4,
            2e-4,
        ),
        e(
            "lattice",
            "lattice-tph",
            "tph",
            "self-consistent",
            LATTICE.to_vec(),
            21,
            1.0,
            1.5e-4,
            2e-4,
        ),
        e(
            "lattice",
            "lattice-toa",
            "toa",
            "self-consistent",
            LATTICE.to_vec(),
            21,
            1.0,
            1e-4,
            2e-4,
        ),
        e(
            "lattice",
            "lattice-flex",
            "flex",
            "self-consistent",
            LATTICE.to_vec(),
            21,
            1.3749886505,
            1e-4,
            2e-4,
        ),
        e(
            "holstein",
            "holstein-migdal",
            "migdal",
            "self-consistent",
            PHONON.to_vec(),
            21,
            0.6251432445,
            3e-3,
            1e-2,
        ),
        e(
            "hubbard-holstein",
            "hubbard-holstein-2b-migdal",
            "2b+migdal",
            "self-consistent",
            PHONON.to_vec(),
            21,
            0.6248978715,
            3e-3,
            1e-2,
        ),
        e(
            "hubbard-holstein",
            "hubbard-holstein-cross",
            "2b+migdal+cross",
            "self-consistent",
            PHONON.to_vec(),
            21,
            0.6248893911,
            3e-3,
            1e-2,
        ),
        e(
            "lattice",
            "lattice-oneshot",
            "2b",
            "one-shot",
            LATTICE.to_vec(),
            21,
            1.0,
            0.2,
            0.1,
        ),
        e(
            "lattice",
            "lattice-observables",
            "2b",
            "self-consistent",
            [LATTICE.as_slice(), OBSERVABLES.as_slice()].concat(),
            21,
            1.0,
            1e-4,
            2e-4,
        ),
        e(
            "lattice",
            "lattice-quasiparticle",
            "2b",
            "self-consistent",
            [LATTICE.as_slice(), SPECTRA.as_slice()].concat(),
            21,
            1.0,
            1e-4,
            2e-4,
        ),
        e(
            "lattice",
            "lattice-tr-arpes",
            "2b",
            "self-consistent",
            [LATTICE.as_slice(), TR_ARPES.as_slice()].concat(),
            21,
            1.0,
            1e-4,
            2e-4,
        ),
        e(
            "lattice",
            "lattice-optical",
            "2b",
            "self-consistent",
            [LATTICE.as_slice(), OPTICAL.as_slice()].concat(),
            21,
            1.0,
            1e-4,
            2e-4,
        ),
        e(
            "holstein",
            "holstein-observables",
            "migdal",
            "self-consistent",
            [
                PHONON.as_slice(),
                PHONON_OCCUPATION.as_slice(),
                PHONON_SPECTRUM.as_slice(),
            ]
            .concat(),
            21,
            1.5009530053,
            3e-5,
            6e-5,
        ),
    ]
}

/// Whether the tests run in the release profile.
fn is_release() -> bool {
    env::var("FEYNMAN_TEST_PROFILE").as_deref() == Ok("release")
}

/// A scratch directory; removed on drop.
struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The configuration under `configs/`.
fn config(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("configs")
        .join(format!("{name}.toml"))
}

/// Runs the binary on `example` with the preset `profile` (`None` for
/// the quick one).
fn run(example: &Example, dir: &Path, profile: Option<&str>) -> Output {
    let mut command = Command::new(BIN);
    command
        .arg(example.model)
        .arg(config(example.config))
        .arg("--threads")
        .arg(THREADS)
        .arg("--output-dir")
        .arg(dir);
    if let Some(profile) = profile {
        command.arg("--profile").arg(profile);
    }
    command.output().unwrap()
}

/// Runs the binary on `example` with the preset `profile` (`None` for
/// the default one) as a dry run: the summary alone, under a fixed memory
/// budget so that the `memory.*` lines do not depend on the machine.
fn dry(example: &Example, profile: Option<&str>) -> Output {
    let mut command = Command::new(BIN);
    command
        .arg(example.model)
        .arg(config(example.config))
        .arg("--threads")
        .arg(THREADS)
        .arg("--memory-budget")
        .arg("8")
        .arg("--dry-run");
    if let Some(profile) = profile {
        command.arg("--profile").arg(profile);
    }
    command.output().unwrap()
}

fn stdout(out: &Output) -> String {
    String::from_utf8(out.stdout.clone()).unwrap()
}

/// The value of `key = value` in the report.
fn value(out: &Output, key: &str) -> f64 {
    let text = stdout(out);
    let line = text
        .lines()
        .find(|line| line.starts_with(&format!("{key} = ")))
        .unwrap_or_else(|| panic!("{key} missing from {text}"));
    f64::from_str(line.split_once(" = ").unwrap().1).unwrap()
}

/// Whether the summary carries the line.
fn has_line(out: &Output, line: &str) -> bool {
    stdout(out).lines().any(|l| l == line)
}

/// Case E1: every example of the quick preset in both profiles.
#[test]
fn e1_examples_of_the_quick_preset() {
    let scratch = Scratch(env::temp_dir().join(format!("feynman-examples-{}", id())));
    fs::create_dir_all(&scratch.0).unwrap();
    for example in &examples() {
        let dir = scratch.0.join(example.config);
        let out = run(example, &dir, None);
        let text = stdout(&out);
        assert_eq!(out.status.code(), Some(0), "{}: {text}", example.config);
        assert!(
            has_line(&out, &format!("approximation = {}", example.approximation)),
            "{text}"
        );
        assert!(
            has_line(&out, &format!("solver.mode = {}", example.mode)),
            "{text}"
        );
        let n_m = value(&out, "run.n_matsubara");
        let (drift_n, drift_e) = (value(&out, "run.drift_n"), value(&out, "run.drift_e"));
        eprintln!(
            "{}: N^M {n_m:.10}, |dN|/N {drift_n:.3e}, |dE|/N {drift_e:.3e}",
            example.config
        );
        assert!(
            (n_m - example.n_matsubara).abs() <= 2e-6,
            "{}: N^M {n_m}",
            example.config
        );
        assert!(
            drift_n <= example.tol_n,
            "{}: |dN|/N {drift_n:.3e}",
            example.config
        );
        assert!(
            drift_e <= example.tol_e,
            "{}: |dE|/N {drift_e:.3e}",
            example.config
        );
        let listed: Vec<&str> = text
            .lines()
            .filter_map(|l| l.strip_prefix("run.file = "))
            .collect();
        // `summary.txt` is the first file of every run (V3b of the v4 plan)
        let (first, rest) = listed.split_first().unwrap();
        assert_eq!(*first, "summary.txt", "{}", example.config);
        assert_eq!(rest, example.files, "{}", example.config);
        for file in &example.files {
            let path = dir.join(file);
            let text =
                fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            // a block in the text format of the library is not a table
            // (it is read back in E3)
            if file.starts_with("g_k") && file.ends_with(".txt") {
                assert!(
                    text.starts_with("# Standard Contour-Ordered Green's Function"),
                    "{file}"
                );
                continue;
            }
            let mut lines = text.lines();
            let header = lines.next().unwrap_or_default();
            assert!(header.starts_with("# "), "{file}: {header:?}");
            let columns = header.split_whitespace().count() - 1;
            let rows: Vec<&str> = lines.collect();
            // the component tables of an element and the observable
            // tables have their own lengths
            if file.ends_with(".txt")
                && !OBSERVABLES.contains(file)
                && !SPECTRA.contains(file)
                && !TR_ARPES.contains(file)
                && !OPTICAL.contains(file)
                && !PHONON_OCCUPATION.contains(file)
                && !PHONON_SPECTRUM.contains(file)
            {
                assert_eq!(rows.len(), example.rows, "{file}");
            }
            for row in &rows {
                let cells = row.split_whitespace().count();
                assert_eq!(cells, columns, "{file}: {row}");
            }
        }
    }
}

/// Case E2 (release profile only): three examples on the release preset,
/// the production grid; measured: cluster-2b 7.2e-7 / 1.3e-6,
/// lattice-gw 1.3e-4 / 4.7e-4, holstein-migdal 8.6e-5 / 3.5e-4.
#[test]
fn e2_examples_of_the_release_preset() {
    if !is_release() {
        return;
    }
    let scratch = Scratch(env::temp_dir().join(format!("feynman-examples-rel-{}", id())));
    fs::create_dir_all(&scratch.0).unwrap();
    let all = examples();
    for (name, rows, tol_n, tol_e) in [
        ("cluster-2b", 201usize, 5e-6, 1e-5),
        ("lattice-gw", 101, 5e-4, 1.5e-3),
        ("holstein-migdal", 101, 3e-4, 1e-3),
    ] {
        let example = all.iter().find(|e| e.config == name).unwrap();
        let dir = scratch.0.join(name);
        let out = run(example, &dir, Some("release"));
        let text = stdout(&out);
        assert_eq!(out.status.code(), Some(0), "{name}: {text}");
        assert!(has_line(&out, "profile = release"), "{text}");
        let (drift_n, drift_e) = (value(&out, "run.drift_n"), value(&out, "run.drift_e"));
        eprintln!("{name} (release): |dN|/N {drift_n:.3e}, |dE|/N {drift_e:.3e}");
        assert!(drift_n <= tol_n, "{name}: |dN|/N {drift_n:.3e}");
        assert!(drift_e <= tol_e, "{name}: |dE|/N {drift_e:.3e}");
        for file in &example.files {
            if file.ends_with(".txt") && !file.starts_with("g_") {
                let text = fs::read_to_string(dir.join(file)).unwrap();
                assert_eq!(text.lines().count() - 1, rows, "{name}: {file}");
            }
        }
    }
}

/// Case E3: the selected components of `lattice-gw.toml`: the block of
/// the k point 0 is read back by the library, and the Matsubara table of
/// the element `(0, 0)` agrees with it.
#[test]
fn e3_selected_components_read_back() {
    let scratch = Scratch(env::temp_dir().join(format!("feynman-examples-e3-{}", id())));
    fs::create_dir_all(&scratch.0).unwrap();
    let all = examples();
    let example = all.iter().find(|e| e.config == "lattice-gw").unwrap();
    let dir = scratch.0.join("lattice-gw");
    let out = run(example, &dir, None);
    assert_eq!(out.status.code(), Some(0), "{}", stdout(&out));
    let block = read_block(&dir.join("g_k0_s0.txt")).unwrap();
    assert_eq!((block.size1, block.size2), (1, 1));
    let table = fs::read_to_string(dir.join("g_k0_s0_00_mat.dat")).unwrap();
    let rows: Vec<&str> = table.lines().skip(1).collect();
    assert_eq!(rows.len(), block.ntau + 1);
    let mut worst: f64 = 0.0;
    for (m, row) in rows.iter().enumerate() {
        let cells: Vec<f64> = row
            .split_whitespace()
            .map(|c| c.parse::<f64>().unwrap())
            .collect();
        let z = block.get_mat(m as i64, 0, 0);
        worst = worst
            .max((cells[1] - z.re).abs())
            .max((cells[2] - z.im).abs());
    }
    eprintln!("E3: the Matsubara table against the block: {worst:.3e}");
    assert!(worst <= 1e-11, "{worst:.3e}");
}

/// Case E4: `--profile quick` names the quick preset of an example, which
/// repeats the base grid, so the summary of the dry run is that of the run
/// without the option; that run selects the preset by its default rule.
#[test]
fn e4_quick_preset_by_name() {
    for example in &examples() {
        let quick = dry(example, Some("quick"));
        let plain = dry(example, None);
        let text = stdout(&quick);
        assert_eq!(quick.status.code(), Some(0), "{}: {text}", example.config);
        assert!(has_line(&quick, "profile = quick"), "{text}");
        assert!(has_line(&plain, "profile = quick"), "{}", example.config);
        let without_preset = |out: &Output| -> Vec<String> {
            stdout(out)
                .lines()
                .filter(|line| !line.starts_with("profile = "))
                .map(str::to_string)
                .collect()
        };
        assert_eq!(
            without_preset(&quick),
            without_preset(&plain),
            "{}",
            example.config
        );
    }
}
