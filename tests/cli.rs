//
// Project : QuYuan (曲院)
// File    : tests/cli.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : end-to-end tests of the `feynman` binary: appendix C.4 to C.7 and the
//           solver grid rules of P1
//

//! End-to-end tests of the `feynman` binary: the five minimal inputs of
//! appendix C.5, the summary of C.6, the error behaviour of C.4 and the
//! preset rules of C.7.

use std::env;
use std::fs;
use std::path::PathBuf;
use std::process::Output;

use std::path::Path;
use std::process::{Command, Stdio, id};

use kadanoffbaym::io::fmt_g17;

use feynman::config::default_threads;

const BIN: &str = env!("CARGO_BIN_EXE_feynman");

/// Exit code of a configuration file error.
const EXIT_CONFIG: i32 = 1;

/// Exit code of a command-line usage error.
const EXIT_USAGE: i32 = 2;

/// Exit code of a failed run.
const EXIT_RUN: i32 = 3;

/// Exit code of an output that cannot be written.
const EXIT_OUTPUT: i32 = 4;

const MODELS: [&str; 5] = [
    "cluster",
    "lattice",
    "holstein",
    "hubbard-holstein",
    "kanamori",
];

/// Solver block with every required key.
const SOLVER: &str = "\n[solver]\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\norder = 5\n";

fn run(args: &[&str]) -> Output {
    Command::new(BIN).args(args).output().unwrap()
}

/// The binary with `--dry-run`: the summary of the configuration alone
/// (the flag comes first, so every other argument keeps its meaning).
fn dry(args: &[&str]) -> Output {
    let mut full = vec!["--dry-run"];
    full.extend_from_slice(args);
    run(&full)
}

fn stdout(out: &Output) -> String {
    String::from_utf8(out.stdout.clone()).unwrap()
}

/// The stdout of a summary without its `memory.` block (V18 of the v5
/// plan): the configuration lines of a summary are compared as a whole,
/// the block has its own cases (`memory_*`).
fn config_summary(out: &Output) -> String {
    let text = stdout(out);
    let lines: Vec<&str> = text
        .lines()
        .filter(|line| !line.starts_with("memory."))
        .collect();
    format!("{}\n", lines.join("\n"))
}

fn stderr(out: &Output) -> String {
    String::from_utf8(out.stderr.clone()).unwrap()
}

fn text(out: &Output) -> String {
    format!("{}{}", stdout(out), stderr(out))
}

fn exit_code(out: &Output) -> i32 {
    out.status.code().unwrap()
}

/// One of the five checked-in minimal inputs.
fn config(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("configs")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

/// A scratch configuration under the system temp dir; removed on drop.
struct Scratch(String);

impl Scratch {
    fn as_str(&self) -> &str {
        &self.0
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

/// Writes a scratch configuration and returns its path.
fn scratch(name: &str, body: &str) -> Scratch {
    let path: PathBuf = env::temp_dir().join(format!("feynman-cli-{}-{name}.toml", id()));
    fs::write(&path, body).unwrap();
    Scratch(path.to_string_lossy().into_owned())
}

fn expected_summary(model: &str, profile: &str, threads: usize, dir: &str) -> String {
    expected_summary_with(model, profile, threads, dir, "hf")
}

/// The summary of appendix C.6 for the approximation `approximation`.
fn expected_summary_with(
    model: &str,
    profile: &str,
    threads: usize,
    dir: &str,
    approximation: &str,
) -> String {
    format!(
        "model = {model}\nprofile = {profile}\napproximation = {approximation}\n\
         solver.nt = 200\nsolver.ntau = 200\n\
         solver.tmax = 5\nsolver.beta = 10\nsolver.order = 5\nsolver.threads = {threads}\n\
         solver.mode = self-consistent\n\
         solver.base = free\n\
         solver.method = fixpoint\nsolver.mats_tol = 1e-10\nsolver.mats_max_iter = 200\n\
         solver.mix = 0.5\nsolver.anderson = 5\nsolver.start_tol = 1e-10\n\
         solver.start_max_iter = 100\nsolver.step_tol = 1e-10\nsolver.step_max_iter = 100\n\
         solver.step_mix = 1\nsolver.residual_tol = 1e-08\nsolver.residual_stride = 1\nsolver.step_anderson = 0\noutput.dir = {dir}\n"
    )
}

/// A configuration error: exit code 1 and every fragment on stderr.
fn assert_config_error(out: &Output, fragments: &[&str]) {
    assert_eq!(exit_code(out), EXIT_CONFIG, "{}", text(out));
    assert!(stdout(out).is_empty(), "{}", stdout(out));
    for fragment in fragments {
        assert!(
            stderr(out).contains(fragment),
            "{fragment} missing from {}",
            stderr(out)
        );
    }
    assert!(stderr(out).starts_with("error: "), "{}", stderr(out));
}

// --- C.5 and C.6: five minimal inputs and their summaries ---

#[test]
fn five_subcommands_print_their_summary() {
    for model in MODELS {
        let out = dry(&[model, &config(&format!("{model}.toml")), "--threads", "8"]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        let approximation = match model {
            "holstein" => "migdal",
            "hubbard-holstein" => "2b+migdal",
            _ => "hf",
        };
        assert_eq!(
            config_summary(&out),
            expected_summary_with(model, "base", 8, "out", approximation),
            "{model}"
        );
        assert!(stderr(&out).is_empty());
    }
}

#[test]
fn threads_default_to_the_available_cores() {
    let out = dry(&["cluster", &config("cluster.toml")]);
    assert_eq!(exit_code(&out), 0);
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "base", default_threads(), "out")
    );
}

#[test]
fn command_line_overrides_output_dir_and_threads() {
    let out = dry(&[
        "cluster",
        &config("cluster.toml"),
        "--threads",
        "3",
        "--output-dir",
        "results",
    ]);
    assert_eq!(exit_code(&out), 0);
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "base", 3, "results")
    );
}

#[test]
fn options_may_precede_the_positionals() {
    let out = dry(&[
        "--output-dir",
        "results",
        "cluster",
        &config("cluster.toml"),
        "--threads",
        "3",
    ]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "base", 3, "results")
    );
}

// --- C.7: the four preset rules ---

#[test]
fn rule_1_base_when_no_profile_flag_and_no_quick_preset() {
    let path = scratch("rule1", &format!("[cluster]{SOLVER}"));
    let out = dry(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0);
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "base", default_threads(), "out")
    );
}

#[test]
fn rule_2_requesting_a_missing_preset_fails() {
    let path = scratch("rule2", &format!("[cluster]{SOLVER}"));
    let out = dry(&["cluster", path.as_str(), "--profile", "quick"]);
    assert_config_error(&out, &["--profile: preset `quick` is not defined"]);
    let out = dry(&["cluster", path.as_str(), "--profile", "other"]);
    assert_config_error(&out, &["--profile: preset `other` is not defined"]);
}

#[test]
fn rule_3_preset_adds_an_optional_key_and_the_command_line_wins() {
    let path = scratch(
        "rule3",
        &format!(
            "[cluster]{SOLVER}\n[profile.quick]\n[profile.quick.solver]\nthreads = 3\n\
             [profile.quick.output]\ndir = \"preset-dir\"\n"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "quick", 3, "preset-dir")
    );
    let out = dry(&[
        "cluster",
        path.as_str(),
        "--threads",
        "4",
        "--output-dir",
        "cli-dir",
    ]);
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "quick", 4, "cli-dir")
    );
}

#[test]
fn rule_4_unselected_preset_with_unknown_key_fails() {
    let path = scratch(
        "rule4",
        &format!("[cluster]{SOLVER}\n[profile.release]\n[profile.release.solver]\nfoo = 1\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["profile.release.solver.foo (line 11): unknown key"]);
}

#[test]
fn quick_preset_is_selected_by_default_and_overrides_the_base() {
    let path = scratch(
        "quick",
        &format!("[cluster]{SOLVER}\n[profile.quick]\n[profile.quick.solver]\nnt = 300\n"),
    );
    let out = dry(&["cluster", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0);
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "quick", 2, "out")
            .replace("solver.nt = 200", "solver.nt = 300")
    );
}

#[test]
fn named_release_preset_is_applied() {
    let path = scratch(
        "release",
        &format!("[cluster]{SOLVER}\n[profile.release]\n[profile.release.solver]\nntau = 78\n"),
    );
    let out = dry(&[
        "cluster",
        path.as_str(),
        "--profile",
        "release",
        "--threads",
        "2",
    ]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "release", 2, "out")
            .replace("solver.ntau = 200", "solver.ntau = 78")
    );
}

/// The approximation of the model table is printed in the summary.
#[test]
fn approximation_is_printed() {
    let path = scratch(
        "approx",
        &format!("[cluster]\napproximation = \"gw\"{SOLVER}\n"),
    );
    let out = dry(&["cluster", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary_with("cluster", "base", 2, "out", "gw")
    );
}

/// An unknown approximation and a selected element out of range are
/// configuration errors with their key path.
#[test]
fn approximation_and_selection_errors() {
    let path = scratch(
        "approx-bad",
        &format!("[cluster]\napproximation = \"mg\"{SOLVER}\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.approximation (line 2): expected one of hf, 2b, gw, tpp, tph, flex, toa, found \"mg\"",
        ],
    );
    let path = scratch(
        "selection-bad",
        &format!(
            "[cluster]\nsites = 1{SOLVER}\n[output]\nelements = [{{ k = 0, spin = 0, i = 0, j = 2 }}]\n"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["output.elements.0.j", "index 2 out of range"]);
}

/// The keys of `optical_conductivity` against the model (V11): on a
/// cluster table the key `axis` is required and every hopping carries its
/// key vector `r`; both are configuration errors that name their key.
#[test]
fn optical_axis_diagnostics() {
    let optics = |tail: &str| {
        format!(
            "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = -0.6 }}]{SOLVER}\
             \n[observables]\nlist = [\"optical_conductivity\"]\
             \n[observables.optical_conductivity]\nt = [10]\nwindow = 8\nnfft = 256\n{tail}"
        )
    };
    let path = scratch("optical-axis", &optics(""));
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["observables.optical_conductivity.axis: missing required key"],
    );
    let path = scratch("optical-key", &optics("axis = [0]\n"));
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.hopping.0: the observable `optical_conductivity` needs the key vector `r` of the hopping",
        ],
    );
}

/// An approximation that takes the on-site `U` alone with a non-local
/// `V` bond is a configuration error with the key path and the line (its
/// constructor would panic), and so is a non-zero `u` of `[holstein]`.
#[test]
fn unsupported_combinations_are_configuration_errors() {
    let path = scratch(
        "lattice-v",
        &format!(
            "[lattice]\napproximation = \"flex\"\nnk = [2]\nu = [1.0]\nv = [{{ oi = 0, oj = 0, r = [1], v = 0.5 }}]{SOLVER}"
        ),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "lattice.v (line 5): approximation \"flex\" takes the on-site U alone: the lattice has a non-local V term",
        ],
    );
    let path = scratch(
        "cluster-v",
        &format!(
            "[cluster]\napproximation = \"toa\"\nsites = 2\nu = [1.0, 1.0]\nv = [{{ i = 0, j = 1, v = 0.5 }}]{SOLVER}"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.v (line 5): approximation \"toa\" takes the on-site U alone: the cluster has a non-local V bond",
        ],
    );
    let path = scratch(
        "holstein-u",
        &format!("[holstein]\nnk = [2]\nu = [1.0]\ng = 0.3{SOLVER}"),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &["holstein.u (line 3): approximation \"migdal\" ignores the on-site U"],
    );
}

/// Several orbitals per site with FLEX or TOA and the intra-orbital `U`
/// alone resolve (V10b): the dry run succeeds and echoes the
/// approximation, on the cluster and on the lattice.
#[test]
fn several_orbitals_per_site_resolve_with_flex_and_toa() {
    let path = scratch(
        "cluster-orbitals",
        &format!(
            "[cluster]\napproximation = \"flex\"\nsites = 2\norbitals = 2\nu = [1.0, 1.0, 1.0, 1.0]{SOLVER}"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert!(
        stdout(&out).contains("approximation = flex\n"),
        "{}",
        stdout(&out)
    );
    let path = scratch(
        "lattice-orbitals",
        &format!(
            "[lattice]\napproximation = \"toa\"\nnk = [2]\norbitals = 2\nu = [1.0, 1.0]{SOLVER}"
        ),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert!(
        stdout(&out).contains("approximation = toa\n"),
        "{}",
        stdout(&out)
    );
}

/// `solver.mode` is printed in the summary and is read from the base file.
#[test]
fn solver_mode_is_printed() {
    let path = scratch("mode", &format!("[cluster]{SOLVER}mode = \"one-shot\"\n"));
    let out = dry(&["cluster", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "base", 2, "out")
            .replace("solver.mode = self-consistent", "solver.mode = one-shot")
    );
}

/// A preset can switch the mode.
#[test]
fn preset_overrides_the_mode() {
    let path = scratch(
        "mode-preset",
        &format!(
            "[cluster]{SOLVER}\n[profile.release]\n[profile.release.solver]\nmode = \"one-shot\"\n"
        ),
    );
    let out = dry(&[
        "cluster",
        path.as_str(),
        "--profile",
        "release",
        "--threads",
        "2",
    ]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "release", 2, "out")
            .replace("solver.mode = self-consistent", "solver.mode = one-shot")
    );
}

/// An unknown mode name is a configuration error.
#[test]
fn unknown_mode_name() {
    let path = scratch(
        "mode-name",
        &format!("[cluster]{SOLVER}mode = \"linear\"\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["solver.mode (line 8): expected one of self-consistent, one-shot, found \"linear\""],
    );
}

// --- v4 V7: the base point of the one-shot mode ---

/// V7: `solver.base` is validated: the key belongs to the one-shot mode
/// alone, and its value is `"free"` or an approximation of the model table
/// that the run layer can schedule. Every error names `solver.base` and
/// the line of the key (exit code 1); a valid base is printed after
/// `solver.mode`.
#[test]
fn base_is_validated() {
    // the key outside the one-shot mode
    let path = scratch("base-mode", &format!("[cluster]{SOLVER}base = \"gw\"\n"));
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "solver.base (line 8): the base point is selected in the one-shot mode alone (solver.mode = \"one-shot\")",
        ],
    );
    // an unknown name
    let path = scratch(
        "base-name",
        &format!("[cluster]{SOLVER}mode = \"one-shot\"\nbase = \"linear\"\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "solver.base (line 9): expected \"free\" or one of hf, 2b, gw, tpp, tph, flex, toa, found \"linear\"",
        ],
    );
    // a name of another table: `hf` on Holstein (R15)
    let path = scratch(
        "base-holstein",
        &format!(
            "[holstein]\nnk = [2]\ng = 0.3\nomega = 1.0\n{SOLVER}mode = \"one-shot\"\nbase = \"hf\"\n"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &["solver.base (line 13): expected \"free\" or one of migdal, found \"hf\""],
    );
    // a base the run layer cannot schedule: TOA on a lattice with a bond
    let path = scratch(
        "base-lattice",
        &format!(
            "[lattice]\napproximation = \"2b\"\nnk = [4]\nu = [1.0]\n\
             v = [{{ oi = 0, oj = 0, r = [1], v = 0.5 }}]\n{SOLVER}mode = \"one-shot\"\n\
             base = \"toa\"\n"
        ),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "solver.base (line 14): approximation \"toa\" takes the on-site U alone: the lattice has a non-local V term (hf, gw, 2b, tpp and tph take it)",
        ],
    );
    // a valid base is printed after `solver.mode`
    let path = scratch(
        "base-ok",
        &format!("[cluster]{SOLVER}mode = \"one-shot\"\nbase = \"gw\"\n"),
    );
    let out = dry(&["cluster", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert!(
        stdout(&out).contains("solver.mode = one-shot\nsolver.base = gw\n"),
        "{}",
        stdout(&out)
    );
}

/// V7: the one-shot mode on a named base point: the GW dimer evaluated
/// once on its own self-consistent solution reproduces the self-consistent
/// run; the report and `summary.txt` name the base after the mode.
#[test]
fn one_shot_on_a_named_base() {
    let cluster = format!("approximation = \"gw\"\n{STATIC}");
    let sc = dimer_kept("base-sc", &cluster, SMALL_SOLVER, "", &[]);
    let os = dimer_kept(
        "base-os",
        &cluster,
        &format!("mode = \"one-shot\"\nbase = \"gw\"\n{SMALL_SOLVER}"),
        "",
        &[],
    );
    assert_eq!(exit_code(&sc.out), 0, "{}", text(&sc.out));
    assert_eq!(exit_code(&os.out), 0, "{}", text(&os.out));
    let report = stdout(&os.out);
    assert!(
        report.contains("solver.mode = one-shot\nsolver.base = gw\n"),
        "{report}"
    );
    let summary = fs::read_to_string(os.dir.join("summary.txt")).unwrap();
    assert!(
        summary.contains("solver.mode = one-shot\nsolver.base = gw\n"),
        "{summary}"
    );
    // the density of the evaluation on its own base point is that of the
    // self-consistent run
    let cells = |kept: &Kept| -> Vec<Vec<f64>> {
        fs::read_to_string(kept.dir.join("density.txt"))
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                line.split_whitespace()
                    .map(|cell| cell.parse::<f64>().unwrap())
                    .collect()
            })
            .collect()
    };
    let (a, b) = (cells(&sc), cells(&os));
    let d = a
        .iter()
        .flatten()
        .zip(b.iter().flatten())
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max);
    let _ = fs::remove_dir_all(&sc.dir);
    let _ = fs::remove_dir_all(&os.dir);
    assert_eq!(a.len(), b.len());
    assert!(d <= 1e-10, "{d:.3e}");
}

// --- V8 (b): the table drive ---

/// V8 (b): a drive of the shape `table` runs through the binary and
/// equals the ramp its samples come from (three samples of the linear
/// ramp: the same density within `1e-12`); the diagnostics of the key
/// name `table` of the drive and its line (exit code 1).
#[test]
fn table_drive() {
    let drive = |shape: &str| {
        format!(
            "u = [0.0, 0.0]\n\n[[cluster.drive]]\ntarget = \"u.0\"\nv1 = 4.0\nt0 = 0.05\nt1 = 0.15\nshape = \"{shape}\"\n"
        )
    };
    let linear = dimer_kept("table-linear", &drive("linear"), SMALL_SOLVER, "", &[]);
    let table = dimer_kept(
        "table-run",
        &format!("{}table = [0.0, 0.5, 1.0]\n", drive("table")),
        SMALL_SOLVER,
        "",
        &[],
    );
    assert_eq!(exit_code(&linear.out), 0, "{}", text(&linear.out));
    assert_eq!(exit_code(&table.out), 0, "{}", text(&table.out));
    let cells = |kept: &Kept| -> Vec<Vec<f64>> {
        fs::read_to_string(kept.dir.join("density.txt"))
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                line.split_whitespace()
                    .map(|cell| cell.parse::<f64>().unwrap())
                    .collect()
            })
            .collect()
    };
    let (a, b) = (cells(&linear), cells(&table));
    let d = a
        .iter()
        .flatten()
        .zip(b.iter().flatten())
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max);
    let _ = fs::remove_dir_all(&linear.dir);
    let _ = fs::remove_dir_all(&table.dir);
    assert_eq!(a.len(), b.len());
    assert!(d <= 1e-12, "{d:.3e}");
    // the diagnostics
    let bad = |tag: &str, keys: &str| {
        let path = scratch(
            tag,
            &format!(
                "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"u.0\"\n\
                 v1 = 0.0\nt0 = 0.0\nt1 = 1.0\n{keys}\n{SOLVER}"
            ),
        );
        dry(&["cluster", path.as_str()])
    };
    assert_config_error(
        &bad("table-missing", "shape = \"table\""),
        &["cluster.drive.0.table: missing required key (shape = \"table\")"],
    );
    assert_config_error(
        &bad("table-other", "shape = \"linear\"\ntable = [0, 1]"),
        &["cluster.drive.0.table (line 10): the key belongs to shape = \"table\" alone"],
    );
    assert_config_error(
        &bad("table-one", "shape = \"table\"\ntable = [0]"),
        &[
            "cluster.drive.0.table (line 10): expected at least two finite numbers, found 1 sample(s)",
        ],
    );
    assert_config_error(
        &bad("table-name", "shape = \"sin3\""),
        &[
            "cluster.drive.0.shape (line 9): expected one of step, linear, sin2, pulse, periodic, table, found \"sin3\"",
        ],
    );
}

// --- V8 (c): the direction and the table of the light field ---

/// V8 (c): a lattice run with a field of a table along a named direction
/// goes through the binary (exit code 0); the diagnostics of the keys
/// `axis` and `table` of the field name the key and its line (exit code
/// 1).
#[test]
fn field_table_and_axis() {
    let lattice = "[lattice]\napproximation = \"hf\"\nnk = [2, 2]\n\
                  hopping = [{ oi = 0, oj = 0, r = [1, 0], t = -1.0 }]\nu = [0.0]\n";
    let path = scratch(
        "field-run",
        &format!(
            "{lattice}[lattice.field]\naxis = [0.0, 1.0]\n\
             table = [{{ t = 0.0, e = 0.0 }}, {{ t = 0.1, e = 1.0 }}, {{ t = 0.2, e = 0.0 }}]\n\
             [solver]\n{SMALL_SOLVER}\n[output]\ndir = \"{}\"\n",
            env::temp_dir()
                .join(format!("feynman-cli-{}-field-run", id()))
                .display()
        ),
    );
    let out = run(&["lattice", path.as_str(), "--threads", "1"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    let bad = |tag: &str, keys: &str| {
        let path = scratch(tag, &format!("{lattice}[lattice.field]\n{keys}\n{SOLVER}"));
        dry(&["lattice", path.as_str()])
    };
    assert_config_error(
        &bad(
            "field-axis",
            "e0 = 1.0\nomega = 8.0\nt0 = 1.0\nwidth = 0.5\naxis = [1.0]",
        ),
        &[
            "lattice.field.axis (line 11): expected 2 component(s), the dimension of the model, found 1",
        ],
    );
    assert_config_error(
        &bad(
            "field-zero",
            "e0 = 1.0\nomega = 8.0\nt0 = 1.0\nwidth = 0.5\naxis = [0.0, 0.0]",
        ),
        &["lattice.field.axis (line 11): expected a direction that is not zero"],
    );
    assert_config_error(
        &bad("field-one", "table = [{ t = 0.0, e = 0.0 }]"),
        &[
            "lattice.field.table (line 7): expected at least two samples at increasing times, found 1",
        ],
    );
    assert_config_error(
        &bad(
            "field-pulse",
            "table = [{ t = 0.0, e = 0.0 }, { t = 1.0, e = 1.0 }]\ne0 = 1.0",
        ),
        &["lattice.field.e0: the key has no effect: the field is the table"],
    );
}

// --- C.4: every error class reports the key path and the line ---

#[test]
fn duplicate_key() {
    let path = scratch(
        "dup-key",
        &format!("[cluster]\nsites = 1\nsites = 2\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.sites (line 3): key is defined twice"]);
}

#[test]
fn duplicate_table_header() {
    let path = scratch("dup-table", "[solver]\n[solver]\n");
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["solver (line 2): table is declared twice"]);
}

#[test]
fn scalar_and_table_conflict() {
    let path = scratch("conflict", &format!("[cluster]\na = 1\na.b = 2\n{SOLVER}"));
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["cluster.a (line 3): key already holds a value of type integer"],
    );
}

#[test]
fn inline_table_extended() {
    let path = scratch(
        "inline",
        &format!("[cluster]\na = {{b = 1}}\na.c = 2\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["cluster.a (line 3): an inline table cannot be extended"],
    );
}

#[test]
fn syntax_error_reports_the_line() {
    let path = scratch("syntax", "[solver]\nnt = 01\n");
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["solver.nt (line 2): invalid number `01`"]);
}

#[test]
fn unknown_key() {
    let path = scratch("unknown-key", &format!("[cluster]{SOLVER}foo = 1\n"));
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["solver.foo (line 8): unknown key"]);
}

#[test]
fn unknown_table() {
    let path = scratch("unknown-table", &format!("[extra]\n[cluster]{SOLVER}"));
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["extra (line 1): unknown table"]);
}

#[test]
fn table_of_another_subcommand() {
    let path = scratch("other-model", &format!("[lattice]\n[cluster]{SOLVER}"));
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["lattice (line 1): unknown subcommand table"]);
}

#[test]
fn missing_required_table() {
    let path = scratch(
        "no-model",
        "[solver]\nnt = 1\nntau = 1\ntmax = 1.0\nbeta = 1.0\norder = 1\n",
    );
    let out = dry(&["kanamori", path.as_str()]);
    assert_config_error(&out, &["kanamori: missing required table"]);
}

#[test]
fn missing_required_key_reports_the_table() {
    let path = scratch(
        "no-key",
        "[cluster]\n\n[solver]\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\n",
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["solver.order: missing required key"]);
}

#[test]
fn type_mismatch() {
    let path = scratch(
        "type",
        "[cluster]\n\n[solver]\nnt = 1.5\nntau = 200\ntmax = \"x\"\nbeta = 10.0\norder = 5\n",
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "solver.nt (line 4): expected integer, found float",
            "solver.tmax (line 6): expected float, found string",
        ],
    );
}

#[test]
fn value_out_of_range() {
    let path = scratch(
        "range",
        "[cluster]\n\n[solver]\nnt = 0\nntau = 200\ntmax = -1.0\nbeta = 10.0\norder = 7\n",
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "solver.nt (line 4): expected an integer >= 1, found 0",
            "solver.tmax (line 6): expected a float > 0, found -1",
            "solver.order (line 8): expected an integer in 1..=5, found 7",
        ],
    );
}

#[test]
fn integer_literal_is_accepted_in_a_float_field() {
    let path = scratch(
        "int-float",
        "[cluster]\n\n[solver]\nnt = 1\nntau = 4\ntmax = 5\nbeta = 10\norder = 1\nthreads = 2\n",
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "base", 2, "out")
            .replace("solver.nt = 200", "solver.nt = 1")
            .replace("solver.ntau = 200", "solver.ntau = 4")
            .replace("solver.order = 5", "solver.order = 1")
    );
}

#[test]
fn preset_with_undeclared_key() {
    let path = scratch(
        "preset-unknown",
        &format!("[cluster]{SOLVER}\n[profile.quick.solver]\nbar = 1\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["profile.quick.solver.bar (line 10): unknown key"]);
}

#[test]
fn missing_file() {
    let out = dry(&["cluster", "/no/such/dir/config.toml"]);
    assert_config_error(&out, &["/no/such/dir/config.toml"]);
}

#[test]
fn bad_threads_on_the_command_line() {
    let path = config("cluster.toml");
    let out = dry(&["cluster", path.as_str(), "--threads", "abc"]);
    assert_config_error(&out, &["--threads: expected an integer >= 1, found `abc`"]);
    let out = dry(&["cluster", path.as_str(), "--threads", "0"]);
    assert_config_error(&out, &["--threads: expected an integer >= 1, found `0`"]);
}

// --- command-line usage errors: exit code 2 and the option name ---

// --- P1: the grid of the merged solver settings fits the solver order ---

/// `nt >= order` and an even `ntau >= 6` for the order 5 of `SOLVER`; the
/// diagnostic names the offending value and its line, also when the value
/// comes from the selected preset, and a preset may repair a bad base file.
#[test]
fn solver_grid_violations() {
    // (solver text, fragment on stderr)
    let cases = [
        (
            SOLVER.replace("ntau = 200", "ntau = 401"),
            "solver.ntau (line 4): expected an even integer >= 6, found 401",
        ),
        (
            SOLVER.replace("nt = 200", "nt = 3"),
            "solver.nt (line 3): expected an integer >= order (5), found 3",
        ),
        (
            SOLVER.replace("ntau = 200", "ntau = 4"),
            "solver.ntau (line 4): expected an even integer >= 6, found 4",
        ),
    ];
    for (solver, fragment) in cases {
        let path = scratch("grid", &format!("[cluster]{solver}"));
        let out = dry(&["cluster", path.as_str()]);
        assert_config_error(&out, &[fragment]);
    }

    // the odd value comes from the selected preset: its line is reported
    let path = scratch(
        "grid-preset",
        &format!("[cluster]{SOLVER}[profile.quick.solver]\nntau = 203\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["solver.ntau (line 9): expected an even integer >= 6, found 203"],
    );

    // the preset repairs the base file
    let path = scratch(
        "grid-repair",
        &format!(
            "[cluster]{}[profile.quick.solver]\nntau = 6\n",
            SOLVER.replace("ntau = 200", "ntau = 201")
        ),
    );
    let out = dry(&["cluster", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "quick", 2, "out")
            .replace("solver.ntau = 200", "solver.ntau = 6")
    );
}

fn assert_usage_error(out: &Output, fragment: &str) {
    assert_eq!(exit_code(out), EXIT_USAGE, "{}", text(out));
    assert!(
        stderr(out).contains(fragment),
        "{fragment} missing from {}",
        stderr(out)
    );
    assert!(stderr(out).contains("usage: feynman"));
    assert!(stdout(out).is_empty());
}

#[test]
fn no_arguments() {
    let out = dry(&[]);
    assert_usage_error(&out, "expected a subcommand and a configuration file");
}

#[test]
fn unknown_subcommand() {
    let out = dry(&["foo", "x.toml"]);
    assert_usage_error(&out, "unknown subcommand `foo`");
}

#[test]
fn unknown_option() {
    let out = dry(&["cluster", "x.toml", "--foo"]);
    assert_usage_error(&out, "--foo: unknown option");
}

#[test]
fn option_without_value() {
    let out = dry(&["cluster", "x.toml", "--threads"]);
    assert_usage_error(&out, "--threads: missing value");
    let out = dry(&["cluster", "x.toml", "--profile"]);
    assert_usage_error(&out, "--profile: missing value");
}

#[test]
fn option_given_twice() {
    let out = dry(&["cluster", "x.toml", "--threads", "1", "--threads", "2"]);
    assert_usage_error(&out, "--threads: given twice");
}

#[test]
fn too_many_positionals() {
    let out = dry(&["cluster", "x.toml", "extra"]);
    assert_usage_error(&out, "unexpected argument `extra`");
}

#[test]
fn missing_config_path() {
    let out = dry(&["cluster"]);
    assert_usage_error(&out, "expected a subcommand and a configuration file");
}

// --- P7: the typed [cluster] table ---

#[test]
fn cluster_table_is_accepted() {
    let path = scratch(
        "cluster-full",
        &format!(
            "[cluster]\nsites = 2\norbitals = 1\nonsite = [-0.5, 0.0]\n\
             hopping = [{{ i = 0, j = 1, t = 1.0 }}]\nu = [2.0, 2.0]\n\
             v = [{{ i = 0, j = 1, v = 0.5 }}]\nmu = 1.0\n\
             [[cluster.drive]]\ntarget = \"u.0\"\nv1 = 0.0\nt0 = 0.0\n\
             [[cluster.drive]]\ntarget = \"v.0\"\nv1 = 1.0\nt0 = 0.0\nt1 = 0.5\n\
             shape = \"sin2\"\n{SOLVER}"
        ),
    );
    let out = dry(&["cluster", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "base", 2, "out")
    );
}

#[test]
fn cluster_bond_and_length_errors() {
    let path = scratch(
        "cluster-bond",
        &format!("[cluster]\nsites = 2\nv = [{{ i = 1, j = 0, v = 0.5 }}]\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.v.0: expected i < j, found 1, 0"]);

    let path = scratch(
        "cluster-length",
        &format!("[cluster]\nsites = 1\nu = [1.0, 2.0]\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.u (line 3): expected 1 entries, found 2"]);

    let path = scratch(
        "cluster-range",
        &format!("[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 3, t = 1.0 }}]\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["cluster.hopping.0: site-orbital 3 out of range: the cluster has 2 site-orbitals"],
    );
}

#[test]
fn cluster_drive_errors() {
    let path = scratch(
        "cluster-target",
        &format!(
            "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"x.0\"\n\
             v1 = 0.0\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.drive.0.target (line 5): expected onsite.i | hopping.k | u.i | v.k | zeeman.i | mu, found \"x.0\"",
        ],
    );

    let path = scratch(
        "cluster-step",
        &format!(
            "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"u.0\"\n\
             v1 = 0.0\nt0 = 0.0\nt1 = 1.0\n{SOLVER}"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["cluster.drive.0.t1 (line 8): a step has no end time"],
    );

    let path = scratch(
        "cluster-ramp",
        &format!(
            "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"u.0\"\n\
             v1 = 0.0\nt0 = 1.0\nt1 = 1.0\nshape = \"sin2\"\n{SOLVER}"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.drive.0.t1: a sin2 ramp needs t1 > t0"]);
}

/// A drive of a table the file does not give is reported (V2c of the v4
/// plan), and a drive that leaves the grid of the run with the line of
/// its time.
#[test]
fn drive_without_a_table_and_outside_the_grid() {
    let path = scratch(
        "cluster-no-hopping",
        &format!(
            "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"hopping.0\"\n\
             v1 = 0.0\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["cluster.drive.0: drive of hopping.0: the table `hopping` is not given"],
    );

    let path = scratch(
        "cluster-ramp-beyond-tmax",
        &format!(
            "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"u.0\"\n\
             v1 = 2.0\nt0 = 1.0\nt1 = 6.0\nshape = \"linear\"\n{SOLVER}"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["cluster.drive.0.t1 (line 8): expected t1 <= tmax (5), found t1 = 6"],
    );
}

#[test]
fn profile_may_override_the_cluster_table() {
    let path = scratch(
        "cluster-profile",
        &format!(
            "[cluster]\nsites = 2\nu = [2.0, 2.0]\nmu = 1.0\n{SOLVER}\n\
             [profile.quick.cluster]\nu = [1.0, 1.0]\n"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("cluster", "quick", default_threads(), "out")
    );
}

// --- P8: the typed [kanamori] table ---

#[test]
fn kanamori_table_is_accepted() {
    let path = scratch(
        "kanamori-full",
        &format!(
            "[kanamori]\nsites = 1\norbitals = 2\nu = [2.0, 2.0]\nup = [1.2, 1.2]\n\
             j = [0.3, 0.3]\nmu = 1.0\n[[kanamori.drive]]\ntarget = \"j.0\"\n\
             v1 = 0.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["kanamori", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("kanamori", "base", 2, "out")
    );
}

/// The listed pairs of `[kanamori]` (V8 of the v4 plan): `up_pair` and
/// `j_pair` run, and a pair that is not two site-orbitals `a < b` of one
/// site or listed twice is a configuration error.
#[test]
fn kanamori_pairs() {
    let path = scratch(
        "kanamori-pairs",
        &format!(
            "[kanamori]\nsites = 1\norbitals = 2\nu = [2.0, 2.0]\n\
             up_pair = [{{ a = 0, b = 1, up = 1.2 }}]\nj_pair = [{{ a = 0, b = 1, j = 0.3 }}]\n\
             mu = 1.0\n{SOLVER}"
        ),
    );
    let out = dry(&["kanamori", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("kanamori", "base", 2, "out")
    );
    // the order of the two site-orbitals
    let path = scratch(
        "kanamori-pairs-order",
        &format!(
            "[kanamori]\nsites = 1\norbitals = 2\nj_pair = [{{ a = 1, b = 0, j = 0.3 }}]\n{SOLVER}"
        ),
    );
    let out = dry(&["kanamori", path.as_str()]);
    assert_config_error(
        &out,
        &["kanamori.j_pair.0: expected two site-orbitals a < b of one site, found 1, 0"],
    );
    // listed twice
    let path = scratch(
        "kanamori-pairs-twice",
        &format!(
            "[kanamori]\nsites = 1\norbitals = 2\nup_pair = [{{ a = 0, b = 1, up = 0.7 }}, \
             {{ a = 0, b = 1, up = 0.9 }}]\n{SOLVER}"
        ),
    );
    let out = dry(&["kanamori", path.as_str()]);
    assert_config_error(&out, &["kanamori.up_pair.1: the pair 0, 1 is listed twice"]);
}

#[test]
fn kanamori_table_errors() {
    // the [cluster] table does not know the Kanamori lists
    let path = scratch(
        "kanamori-in-cluster",
        &format!("[cluster]\nsites = 1\norbitals = 2\nj = [0.3, 0.3]\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.j (line 4): unknown key"]);
    // nor their drive targets
    let path = scratch(
        "kanamori-target-cluster",
        &format!(
            "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"j.0\"\n\
             v1 = 0.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.drive.0.target (line 5): expected onsite.i | hopping.k | u.i | v.k | zeeman.i | mu, found \"j.0\"",
        ],
    );
    // the length of up
    let path = scratch(
        "kanamori-length",
        &format!("[kanamori]\nsites = 1\norbitals = 2\nup = [1.2]\n{SOLVER}"),
    );
    let out = dry(&["kanamori", path.as_str()]);
    assert_config_error(&out, &["kanamori.up (line 4): expected 2 entries, found 1"]);
    // a drive beyond the entries of j
    let path = scratch(
        "kanamori-beyond",
        &format!(
            "[kanamori]\nsites = 1\norbitals = 2\nj = [0.3, 0.3]\n[[kanamori.drive]]\n\
             target = \"j.2\"\nv1 = 0.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["kanamori", path.as_str()]);
    assert_config_error(
        &out,
        &["kanamori.drive.0: drive of j.2 beyond the entries of the table"],
    );
}

// --- P9: the typed [lattice] table ---

#[test]
fn lattice_table_is_accepted() {
    let path = scratch(
        "lattice-full",
        &format!(
            "[lattice]\nnk = [4, 4]\nlattice = [[1.0, 0.0], [0.0, 1.0]]\nbasis = [[0.0, 0.0]]\n\
             onsite = [0.0]\nhopping = [{{ oi = 0, oj = 0, r = [1, 0], t = -1.0 }}, \
             {{ oi = 0, oj = 0, r = [0, 1], t = -1.0 }}]\nu = [2.0]\n\
             v = [{{ oi = 0, oj = 0, r = [1, 0], v = 0.5 }}]\nmu = 1.0\n\
             [lattice.field]\ne0 = 1.0\nomega = 8.0\nt0 = 1.0\nwidth = 0.5\n\
             [[lattice.drive]]\ntarget = \"u.0\"\nv1 = 0.0\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["lattice", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary("lattice", "base", 2, "out")
    );
}

#[test]
fn lattice_table_errors() {
    // the [cluster] table does not know the k grid
    let path = scratch(
        "lattice-in-cluster",
        &format!("[cluster]\nsites = 1\nnk = [2]\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.nk (line 3): unknown key"]);
    // the dimensions against nk
    let path = scratch(
        "lattice-dim",
        &format!("[lattice]\nnk = [2, 2]\nlattice = [[1.0, 0.0]]\n{SOLVER}"),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(
        &out,
        &["lattice.lattice: expected 2 lattice vectors, found 1"],
    );
    // a singular lattice matrix
    let path = scratch(
        "lattice-singular",
        &format!(
            "[lattice]\nnk = [2, 2]\nlattice = [[1.0, 0.0], [1.0, 0.0]]\nbasis = [[0.0, 0.0]]\n{SOLVER}"
        ),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(&out, &["lattice.lattice: the lattice vectors are singular"]);
    // the length of u against sites * orbitals
    let path = scratch(
        "lattice-length",
        &format!("[lattice]\nnk = [2]\nbasis = [[0.0], [0.5]]\nu = [1.0]\n{SOLVER}"),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(&out, &["lattice.u (line 4): expected 2 entries, found 1"]);
    // a term out of range, one with a wrong lattice vector and one
    // joining a site-orbital to itself over r = 0
    let path = scratch(
        "lattice-terms",
        &format!(
            "[lattice]\nnk = [2]\nhopping = [{{ oi = 0, oj = 1, r = [1], t = -1.0 }}, \
             {{ oi = 0, oj = 0, r = [1, 1], t = -1.0 }}, \
             {{ oi = 0, oj = 0, r = [0], t = -1.0 }}]\n{SOLVER}"
        ),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "lattice.hopping.0.oj: site-orbital 1 out of range: the lattice has 1 site-orbitals",
            "lattice.hopping.1.r: expected 1 components, found 2",
            "lattice.hopping.2: the term joins a site-orbital to itself in the same cell",
        ],
    );
    // a drive beyond the entries of hopping
    let path = scratch(
        "lattice-beyond",
        &format!(
            "[lattice]\nnk = [2]\nhopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\n\
             [[lattice.drive]]\ntarget = \"hopping.1\"\nv1 = 0.0\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(
        &out,
        &["lattice.drive.0: drive of hopping.1 beyond the entries of the table"],
    );
    // the field table needs every key
    let path = scratch(
        "lattice-field",
        &format!("[lattice]\nnk = [2]\n[lattice.field]\ne0 = 1.0\nomega = 8.0\n{SOLVER}"),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "lattice.field.t0: missing required key",
            "lattice.field.width: missing required key",
        ],
    );
}

// --- P12: the typed [holstein] and [hubbard-holstein] tables ---

#[test]
fn holstein_tables_are_accepted() {
    // a constant coupling and frequency, a drive of the constant coupling
    let path = scratch(
        "holstein-const",
        &format!(
            "[holstein]\nnk = [4]\nhopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\n\
             mu = 1.0\ng = 0.3\nomega = 1.0\n\
             [[holstein.drive]]\ntarget = \"g\"\nv1 = 0.6\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary_with("holstein", "base", 2, "out", "migdal")
    );
    // one coupling and one frequency per q point, a drive of one q point;
    // the Hubbard interaction belongs to the hubbard-holstein table
    let path = scratch(
        "holstein-lists",
        &format!(
            "[hubbard-holstein]\nnk = [2, 2]\nhopping = [{{ oi = 0, oj = 0, r = [1, 0], t = -1.0 }}, \
             {{ oi = 0, oj = 0, r = [0, 1], t = -1.0 }}]\nu = [1.0]\nmu = 1.0\n\
             g = [0.3, 0.3, 0.3, 0.3]\nomega = [1.0, 1.1, 1.2, 1.3]\n\
             [[hubbard-holstein.drive]]\ntarget = \"g.1\"\nv1 = 0.6\nt0 = 0.0\n\
             [[hubbard-holstein.drive]]\ntarget = \"u.0\"\nv1 = 2.0\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["hubbard-holstein", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary_with("hubbard-holstein", "base", 2, "out", "2b+migdal")
    );
    // the empty table is a free site with no coupling
    let path = scratch("holstein-empty", &format!("[holstein]\n{SOLVER}"));
    let out = dry(&["holstein", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
}

/// V25 of the v5 plan: the six names of `[hubbard-holstein]` are admitted
/// by the binary, and three of them, one per electronic approximation,
/// run through it; the ladders refuse the nearest-neighbour bond of a
/// ring of two sites and every name with the cross diagram a bond between
/// two site-orbitals; an unknown name is reported.
#[test]
fn hubbard_holstein_combinations() {
    let names = [
        "gw+migdal",
        "tpp+migdal",
        "tph+migdal",
        "gw+migdal+cross",
        "tpp+migdal+cross",
        "tph+migdal+cross",
    ];
    let body = |name: &str, nk: &str, bonds: &str| {
        format!(
            "[hubbard-holstein]\napproximation = \"{name}\"\nnk = {nk}\n{bonds}u = [1.0]\nmu = -1.0\ng = 0.3\nomega = 1.0\n"
        )
    };
    for name in names {
        let path = scratch(
            "hubbard-holstein-combination",
            &format!("{}{SOLVER}", body(name, "[4]", "")),
        );
        let out = dry(&["hubbard-holstein", path.as_str(), "--threads", "2"]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        assert_eq!(
            config_summary(&out),
            expected_summary_with("hubbard-holstein", "base", 2, "out", name)
        );
    }
    // a real run of one name per electronic approximation, on a short grid
    for name in ["gw+migdal", "tpp+migdal+cross", "tph+migdal+cross"] {
        let path = scratch(
            "hubbard-holstein-combination",
            &format!("{}[solver]\n{SMALL_SOLVER}", body(name, "[4]", "")),
        );
        let dir = env::temp_dir().join(format!("feynman-cli-{}-combination", id()));
        let out = run(&[
            "hubbard-holstein",
            path.as_str(),
            "--output-dir",
            dir.to_str().unwrap(),
        ]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        let report = stdout(&out);
        assert!(report.contains("run.drift_sz = "), "{report}");
        assert!(dir.join("energy.txt").is_file(), "{}", dir.display());
        let _ = fs::remove_dir_all(&dir);
    }
    // the nearest-neighbour bond of a ring of two sites has no pair basis
    for (name, x) in [("tpp+migdal", "tpp"), ("tph+migdal+cross", "tph")] {
        let path = scratch(
            "hubbard-holstein-combination",
            &format!(
                "{}{SOLVER}",
                body(name, "[2]", "v = [{ oi = 0, oj = 0, r = [1], v = 0.5 }]\n")
            ),
        );
        let out = dry(&["hubbard-holstein", path.as_str()]);
        assert_config_error(
            &out,
            &[
                &format!(
                    "hubbard-holstein.v (line 4): approximation \"{x}\" takes no bond between a site-orbital and itself"
                ),
                "the ring of two sites has no pair basis",
            ],
        );
    }
    // a bond between two site-orbitals with the cross diagram
    for name in ["gw+migdal+cross", "tpp+migdal+cross", "tph+migdal+cross"] {
        let path = scratch(
            "hubbard-holstein-combination",
            &format!(
                "[hubbard-holstein]\napproximation = \"{name}\"\nnk = [2]\norbitals = 2\nv = [{{ oi = 0, oj = 1, r = [0], v = 0.5 }}]\nu = [1.0, 1.0]\ng = 0.3\nomega = 1.0\n{SOLVER}"
            ),
        );
        let out = dry(&["hubbard-holstein", path.as_str()]);
        assert_config_error(
            &out,
            &[&format!(
                "hubbard-holstein.v (line 5): approximation \"{name}\" takes a bond of a site-orbital to itself alone"
            )],
        );
    }
    // no other electronic approximation combines
    let path = scratch(
        "hubbard-holstein-combination",
        &format!("{}{SOLVER}", body("flex+migdal", "[4]", "")),
    );
    let out = dry(&["hubbard-holstein", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "hubbard-holstein.approximation (line 2): expected one of 2b+migdal, 2b+migdal+cross, gw+migdal, gw+migdal+cross, tpp+migdal, tpp+migdal+cross, tph+migdal, tph+migdal+cross, found \"flex+migdal\"",
        ],
    );
}

#[test]
fn holstein_table_errors() {
    // the [lattice] table does not know the phonon keys
    let path = scratch(
        "holstein-in-lattice",
        &format!("[lattice]\ng = 0.3\n{SOLVER}"),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(&out, &["lattice.g (line 2): unknown key"]);
    // the lengths against the number of q points
    let path = scratch(
        "holstein-length",
        &format!(
            "[holstein]\nnk = [2, 2]\ng = [0.3, 0.3]\nomega = [1.0, 1.0, 1.0, 1.0, 1.0]\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "holstein.g (line 3): expected 1 or 4 entries, found 2",
            "holstein.omega (line 4): expected 1 or 4 entries, found 5",
        ],
    );
    // a frequency that is not positive, a coupling that is not a number
    let path = scratch(
        "holstein-values",
        &format!("[holstein]\nnk = [2]\ng = \"0.3\"\nomega = [1.0, 0.0]\n{SOLVER}"),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "holstein.g (line 3): expected float or array, found string",
            "holstein.omega (line 4): expected a positive frequency, found 0",
        ],
    );
    // the drive targets against the form of g, and the phonon targets of
    // the other tables
    let path = scratch(
        "holstein-drives",
        &format!(
            "[holstein]\nnk = [2]\ng = 0.3\n[[holstein.drive]]\ntarget = \"g.0\"\nv1 = 0.6\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &["holstein.drive.0: drive of g.i needs one g per q point"],
    );
    let path = scratch(
        "holstein-drives-list",
        &format!(
            "[holstein]\nnk = [2]\ng = [0.3, 0.3]\n[[holstein.drive]]\ntarget = \"g\"\nv1 = 0.6\nt0 = 0.0\n\
             [[holstein.drive]]\ntarget = \"g.2\"\nv1 = 0.6\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "holstein.drive.0: drive of g needs a constant g; drive g.i for one q point",
            "holstein.drive.1: drive of g.i beyond the entries of the table",
        ],
    );
    let path = scratch(
        "holstein-target-in-cluster",
        &format!("[cluster]\n[[cluster.drive]]\ntarget = \"g\"\nv1 = 0.6\nt0 = 0.0\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.drive.0.target (line 3): expected onsite.i | hopping.k | u.i | v.k | zeeman.i | mu, found \"g\"",
        ],
    );
}

/// The Zeeman field (V9 of the v4 plan): the five model tables take
/// `zeeman`; `[cluster]` and `[kanamori]` take the list with the drive
/// target `zeeman.i`, the lattice tables a constant field with the bare
/// target `zeeman` or the list with `zeeman.i`; the lengths and the forms
/// of the key against its drive are configuration errors.
#[test]
fn zeeman_tables() {
    // the cluster tables: the list and its drive target
    for table in ["cluster", "kanamori"] {
        let path = scratch(
            &format!("{table}-zeeman"),
            &format!(
                "[{table}]\nsites = 2\nu = [1.0, 1.0]\nzeeman = [0.3, -0.1]\n\
                 [[{table}.drive]]\ntarget = \"zeeman.1\"\nv1 = 0.5\nt0 = 0.0\n{SOLVER}"
            ),
        );
        let out = dry(&[table, path.as_str()]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
    }
    // the lattice tables: a constant field with the bare target
    for table in ["lattice", "holstein", "hubbard-holstein"] {
        let path = scratch(
            &format!("{table}-zeeman"),
            &format!(
                "[{table}]\nnk = [4]\nzeeman = 0.3\n[[{table}.drive]]\ntarget = \"zeeman\"\n\
                 v1 = 0.6\nt0 = 0.0\n{SOLVER}"
            ),
        );
        let out = dry(&[table, path.as_str()]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
    }
    // the length against `sites * orbitals`, and the bare target of a cluster table
    let path = scratch(
        "cluster-zeeman-length",
        &format!("[cluster]\nsites = 2\nu = [1.0, 1.0]\nzeeman = [0.1]\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["cluster.zeeman (line 4): expected 2 entries, found 1"],
    );
    let path = scratch(
        "cluster-zeeman-bare",
        &format!("[cluster]\n[[cluster.drive]]\ntarget = \"zeeman\"\nv1 = 0.6\nt0 = 0.0\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.drive.0.target (line 3): expected onsite.i | hopping.k | u.i | v.k | zeeman.i | mu, found \"zeeman\"",
        ],
    );
    // the form of the key against the drive, and the length (one entry is
    // the constant form), on a lattice table
    let two_sites = "[lattice]\nbasis = [[0.0], [0.5]]\n";
    for (name, body, message) in [
        (
            "lattice-zeeman-bare",
            "zeeman = [0.3, -0.1]\nonsite = [0.0, 0.0]\n[[lattice.drive]]\ntarget = \"zeeman\"\nv1 = 0.6\nt0 = 0.0\n",
            "lattice.drive.0: drive of zeeman needs a constant zeeman; drive zeeman.i for one site-orbital",
        ),
        (
            "lattice-zeeman-entry",
            "[[lattice.drive]]\ntarget = \"zeeman.0\"\nv1 = 0.6\nt0 = 0.0\n",
            "lattice.drive.0: drive of zeeman.i needs one zeeman per site-orbital",
        ),
    ] {
        let path = scratch(name, &format!("{two_sites}{body}{SOLVER}"));
        let out = dry(&["lattice", path.as_str()]);
        assert_config_error(&out, &[message]);
    }
    let path = scratch(
        "lattice-zeeman-length",
        &format!("{two_sites}zeeman = [0.1, 0.2, 0.3]\nonsite = [0.0, 0.0]\n{SOLVER}"),
    );
    let out = dry(&["lattice", path.as_str()]);
    assert_config_error(
        &out,
        &["lattice.zeeman (line 3): expected 1 or 2 entries, found 3"],
    );
}

/// The driven frequency (V8 of the v4 plan): `omega` drives every q
/// point, `omega.i` one q point together with `omega.j` of `-q`, a
/// self-inverse q point alone; a q point without its opposite and a
/// frequency that is not positive after the drive are configuration
/// errors, and the form of `omega` against the drive is the one of `g`.
#[test]
fn holstein_frequency_drive() {
    // the frequency of every q point
    let path = scratch(
        "holstein-omega",
        &format!(
            "[holstein]\nnk = [4]\ng = 0.3\nomega = 1.0\n[[holstein.drive]]\ntarget = \"omega\"\n\
             v1 = 0.8\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        config_summary(&out),
        expected_summary_with("holstein", "base", 2, "out", "migdal")
    );
    // a pair of opposed q points alike (their frequencies are equal from
    // the initial state on), and a self-inverse q point alone
    let path = scratch(
        "holstein-omega-pair",
        &format!(
            "[holstein]\nnk = [4]\ng = [0.3, 0.3, 0.3, 0.3]\nomega = [1.0, 1.1, 1.2, 1.1]\n\
             [[holstein.drive]]\ntarget = \"omega.1\"\nv1 = 1.5\nt0 = 0.0\n\
             [[holstein.drive]]\ntarget = \"omega.3\"\nv1 = 1.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    let path = scratch(
        "holstein-omega-self-inverse",
        &format!(
            "[holstein]\nnk = [2]\nomega = [1.0, 1.1]\n[[holstein.drive]]\ntarget = \"omega.1\"\n\
             v1 = 1.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    // a q point without its opposite: driven alone, or unequal from the
    // initial state on
    let path = scratch(
        "holstein-omega-lone",
        &format!(
            "[holstein]\nnk = [4]\nomega = [1.0, 1.1, 1.2, 1.1]\n[[holstein.drive]]\n\
             target = \"omega.1\"\nv1 = 1.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "holstein.omega (line 3): omega at the q point 1 differs from the omega at the q point 3 (-q); drive omega, or omega.1 and omega.3 alike",
        ],
    );
    let path = scratch(
        "holstein-omega-unequal",
        &format!("[holstein]\nnk = [4]\nomega = [1.0, 1.1, 1.2, 1.3]\n{SOLVER}"),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "holstein.omega (line 3): omega at the q point 1 differs from the omega at the q point 3 (-q); drive omega, or omega.1 and omega.3 alike",
        ],
    );
    // not positive after the drive
    let path = scratch(
        "holstein-omega-zero",
        &format!(
            "[holstein]\nnk = [2]\ng = 0.3\n[[holstein.drive]]\ntarget = \"omega\"\nv1 = 0.0\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &["holstein.omega: omega at the q point 0 is 0, expected a positive frequency"],
    );
    // the form of omega against the drive, as for g
    let path = scratch(
        "holstein-omega-scalar",
        &format!(
            "[holstein]\nnk = [2]\ng = 0.3\n[[holstein.drive]]\ntarget = \"omega.0\"\nv1 = 1.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &["holstein.drive.0: drive of omega.i needs one omega per q point"],
    );
    let path = scratch(
        "holstein-omega-list",
        &format!(
            "[holstein]\nnk = [2]\ng = 0.3\nomega = [1.0, 1.1]\n[[holstein.drive]]\n\
             target = \"omega\"\nv1 = 1.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &["holstein.drive.0: drive of omega needs a constant omega; drive omega.i for one q point"],
    );
    let path = scratch(
        "holstein-omega-beyond",
        &format!(
            "[holstein]\nnk = [2]\ng = 0.3\nomega = [1.0, 1.1]\n[[holstein.drive]]\n\
             target = \"omega.2\"\nv1 = 1.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = dry(&["holstein", path.as_str()]);
    assert_config_error(
        &out,
        &["holstein.drive.0: drive of omega.i beyond the entries of the table"],
    );
}

// --- exit code 3: the run fails after the configuration was accepted ---

/// A failed run: exit code 3, the summary alone on stdout (it is printed
/// before the run) and the diagnostic of `fragment` on stderr.
fn assert_run_failure(out: &Output, fragment: &str) {
    assert_eq!(exit_code(out), EXIT_RUN, "{}", text(out));
    assert!(stdout(out).starts_with("model = "), "{}", stdout(out));
    assert!(!stdout(out).contains("run.file = "), "{}", stdout(out));
    assert!(
        stderr(out).contains(&format!("error: run failed: {fragment}")),
        "{fragment} missing from {}",
        stderr(out)
    );
}

/// The Hubbard dimer `t = -1` at `mu = 1` under GW on a small grid:
/// `cluster` completes the model table (the couplings and the drives),
/// `extra` the solver table; the run goes into a fresh directory of the
/// system temp dir. Returns the output of the binary.
fn dimer_run(tag: &str, cluster: &str, extra: &str) -> Output {
    let dir = env::temp_dir().join(format!("feynman-cli-{}-{tag}", id()));
    let _ = fs::remove_dir_all(&dir);
    let path = scratch(
        tag,
        &format!(
            "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = -1.0 }}]\nmu = 1.0\n\
             approximation = \"gw\"\n{cluster}\n[solver]\nnt = 4\nntau = 64\ntmax = 0.2\n\
             beta = 5.0\norder = 2\n{extra}\n[output]\ndir = \"{}\"\n",
            dir.display()
        ),
    );
    let out = run(&["cluster", path.as_str(), "--threads", "1"]);
    let _ = fs::remove_dir_all(&dir);
    out
}

/// The dimer at the constant coupling `U = 2`.
const STATIC: &str = "u = [2.0, 2.0]";

/// The dimer at `U = 0` on the quench `U: 0 -> 4` at `t = 0` on both
/// sites.
const QUENCH: &str = "u = [0.0, 0.0]\n\n[[cluster.drive]]\ntarget = \"u.0\"\nv1 = 4.0\nt0 = 0.0\n\
                      \n[[cluster.drive]]\ntarget = \"u.1\"\nv1 = 4.0\nt0 = 0.0";

/// The three names of `solver.method` are accepted and run: the dimer
/// under GW with every Matsubara solver of the library exits with 0 and
/// prints its summary; the auxiliary VIE2 of GW takes the fixed-point
/// solver under all of them (decision D2 of the v4 plan). The grid takes
/// `ntau = 64`: at 32 the conjugate-gradient solver does not reach the
/// tolerance of the Matsubara loop on this run.
#[test]
fn matsubara_method_names_run() {
    for method in ["fixpoint", "cg", "fourier"] {
        let out = dimer_run(
            &format!("method-{method}"),
            STATIC,
            &format!("method = \"{method}\"\n"),
        );
        assert_eq!(exit_code(&out), 0, "{method}: {}", text(&out));
        assert!(
            stdout(&out).starts_with("model = cluster\n"),
            "{}",
            stdout(&out)
        );
    }
}

/// An unknown name of `solver.method` is a configuration error.
#[test]
fn unknown_matsubara_method_name() {
    let path = scratch(
        "method-name",
        &format!("[cluster]{SOLVER}method = \"newton\"\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["solver.method (line 8): expected one of fixpoint, cg, fourier, found \"newton\""],
    );
}

/// The Matsubara loop that does not converge within its iteration cap is
/// a failed run.
#[test]
fn matsubara_non_convergence_is_a_run_failure() {
    let out = dimer_run("mats-iterations", STATIC, "mats_max_iter = 1\n");
    assert_run_failure(
        &out,
        "matsubara loop did not converge within 1 iterations (error ",
    );
}

/// The propagation that does not converge within its iteration cap is a
/// failed run (`step_tol = 1e-16` alone does not trigger it on a small
/// grid: the corrector reaches it there).
#[test]
fn propagation_non_convergence_is_a_run_failure() {
    let out = dimer_run("step-iterations", QUENCH, "step_max_iter = 1\n");
    assert_run_failure(
        &out,
        "propagation of KB step 4 (library step 3) did not converge within 1 iterations (error ",
    );
}

/// An output directory that cannot be created (its path is an existing
/// file) is a failed run.
#[test]
fn unwritable_output_directory_is_a_run_failure() {
    let file = env::temp_dir().join(format!("feynman-cli-{}-output-file", id()));
    fs::write(&file, "not a directory").unwrap();
    let path = scratch(
        "output-file",
        &format!(
            "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = -1.0 }}]\n{STATIC}\nmu = 1.0\n\
             approximation = \"gw\"\n[solver]\nnt = 4\nntau = 64\ntmax = 0.2\nbeta = 5.0\norder = 2\n\
             \n[output]\ndir = \"{}\"\n",
            file.display()
        ),
    );
    let out = run(&["cluster", path.as_str(), "--threads", "1"]);
    fs::remove_file(&file).unwrap();
    assert_run_failure(&out, &format!("cannot create `{}`: ", file.display()));
}

// --- v4 V3: the summary, `summary.txt`, the Sigma files, the dump of a
// --- failed run, the diagnostics and the options ---

/// The solver settings of the summary at their defaults, after the
/// `solver.mode` line (V3a).
const SOLVER_LINES: &str = "solver.base = free\nsolver.method = fixpoint\nsolver.mats_tol = 1e-10\n\
                            solver.mats_max_iter = 200\nsolver.mix = 0.5\n\
                            solver.anderson = 5\nsolver.start_tol = 1e-10\n\
                            solver.start_max_iter = 100\nsolver.step_tol = 1e-10\n\
                            solver.step_max_iter = 100\nsolver.step_mix = 1\n\
                            solver.residual_tol = 1e-08\nsolver.residual_stride = 1\nsolver.step_anderson = 0\n";

/// The solver table of the small dimer grid: four steps, so that the
/// propagation solves the library steps 3 and 4.
const SMALL_SOLVER: &str = "nt = 4\nntau = 64\ntmax = 0.2\nbeta = 5.0\norder = 2\n";

/// A dimer run into an output directory that is kept until the test
/// removes it.
struct Kept {
    /// The output of the binary.
    out: Output,

    /// The output of the binary with `--dry-run` on the same
    /// configuration.
    dry: Output,

    /// The output directory of the run.
    dir: PathBuf,
}

/// The Hubbard dimer `t = -1` at `mu = 1` on a small grid, as `dimer_run`,
/// into a kept directory: `cluster` completes the model table (the
/// approximation, the couplings and the drives), `solver` is the solver
/// table, `output` completes the `[output]` table, and `args` follow the
/// configuration file.
fn dimer_kept(tag: &str, cluster: &str, solver: &str, output: &str, args: &[&str]) -> Kept {
    let dir = env::temp_dir().join(format!("feynman-cli-{}-{tag}", id()));
    let _ = fs::remove_dir_all(&dir);
    let path = scratch(
        tag,
        &format!(
            "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = -1.0 }}]\nmu = 1.0\n\
             {cluster}\n[solver]\n{solver}\n[output]\ndir = \"{}\"\n{output}\n",
            dir.display()
        ),
    );
    // the memory budget is fixed: the summary of the run repeats the budget
    // of the dry run
    let mut full = vec![
        "cluster",
        path.as_str(),
        "--threads",
        "1",
        "--memory-budget",
        "1024",
    ];
    full.extend_from_slice(args);
    let out = run(&full);
    let dry = dry(&[
        "cluster",
        path.as_str(),
        "--threads",
        "1",
        "--memory-budget",
        "1024",
    ]);
    Kept { out, dry, dir }
}

/// The `run.file = <name>` lines of a report, in order.
fn file_lines(report: &str) -> Vec<&str> {
    report
        .lines()
        .filter_map(|line| line.strip_prefix("run.file = "))
        .collect()
}

/// The header lines of a table or of a block in the text format of the
/// library.
fn header(text: &str) -> String {
    text.lines()
        .take_while(|line| line.starts_with('#'))
        .collect::<Vec<&str>>()
        .join("\n")
}

/// V3a: the summary echoes the thirteen solver settings after
/// `solver.mode`, with their effective values: the defaults, then values
/// of the file; the line `solver.base` comes first (V7 of the v4 plan).
#[test]
fn summary_echoes_the_solver_settings() {
    let path = config("cluster-hf.toml");
    let out = dry(&["cluster", path.as_str(), "--threads", "3"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    let summary = stdout(&out);
    assert!(
        summary.contains(&format!(
            "solver.mode = self-consistent\n{SOLVER_LINES}output.dir = "
        )),
        "{summary}"
    );
    let path = scratch(
        "solver-echo",
        &format!(
            "[cluster]\napproximation = \"hf\"\nu = [2.0, 2.0]\n{SOLVER}method = \"cg\"\n\
             mats_tol = 2e-11\nanderson = 3\nstep_mix = 0.25\nresidual_tol = 1e-9\n"
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    // the fourteen lines after `solver.mode` (the base point, then the
    // settings), the floats as `fmt_g17` print them
    let expected = [
        "solver.base = free".to_string(),
        "solver.method = cg".to_string(),
        format!("solver.mats_tol = {}", fmt_g17(2e-11)),
        "solver.mats_max_iter = 200".to_string(),
        "solver.mix = 0.5".to_string(),
        "solver.anderson = 3".to_string(),
        "solver.start_tol = 1e-10".to_string(),
        "solver.start_max_iter = 100".to_string(),
        "solver.step_tol = 1e-10".to_string(),
        "solver.step_max_iter = 100".to_string(),
        format!("solver.step_mix = {}", fmt_g17(0.25)),
        format!("solver.residual_tol = {}", fmt_g17(1e-9)),
        "solver.residual_stride = 1".to_string(),
        "solver.step_anderson = 0".to_string(),
    ];
    let summary = stdout(&out);
    let lines: Vec<&str> = summary.lines().collect();
    let start = lines
        .iter()
        .position(|line| *line == "solver.mode = self-consistent")
        .unwrap()
        + 1;
    assert_eq!(lines[start..start + expected.len()], expected);
}

/// V3b: `summary.txt` is the first file of the output directory and the
/// first `run.file` line: the summary of the dry run and the version of
/// the crate; the report starts with the summary.
#[test]
fn summary_file_is_the_first_file() {
    let kept = dimer_kept(
        "summary-file",
        &format!("approximation = \"hf\"\n{STATIC}"),
        SMALL_SOLVER,
        "",
        &[],
    );
    let written = fs::read_to_string(kept.dir.join("summary.txt"));
    let _ = fs::remove_dir_all(&kept.dir);
    assert_eq!(exit_code(&kept.out), 0, "{}", text(&kept.out));
    let report = stdout(&kept.out);
    assert!(report.starts_with(&stdout(&kept.dry)), "{report}");
    assert_eq!(
        written.unwrap(),
        format!(
            "{}feynman.version = {}\n",
            stdout(&kept.dry),
            env!("CARGO_PKG_VERSION")
        )
    );
    assert_eq!(
        file_lines(&report),
        ["summary.txt", "density.txt", "energy.txt", "current.txt"]
    );
}

/// V3c: the files of `sigma_blocks` and `sigma_elements` follow the files
/// of `G` and carry the same headers; under the Hartree-Fock theory the
/// two-time self-energy is zero.
#[test]
fn sigma_files_follow_the_green_files_and_vanish_under_hf() {
    let kept = dimer_kept(
        "sigma-files",
        &format!("approximation = \"hf\"\n{STATIC}"),
        SMALL_SOLVER,
        "blocks = [0]\nelements = [{ k = 0, spin = 0, i = 1, j = 0 }]\n\
         sigma_blocks = [0]\nsigma_elements = [{ k = 0, spin = 0, i = 0, j = 1 }]\n",
        &[],
    );
    let report = stdout(&kept.out);
    let block = fs::read_to_string(kept.dir.join("sigma_k0_s0.txt"));
    let mut tables = Vec::new();
    for component in ["mat", "ret", "less", "lmix"] {
        let g = fs::read_to_string(kept.dir.join(format!("g_k0_s0_10_{component}.dat")));
        let sigma = fs::read_to_string(kept.dir.join(format!("sigma_k0_s0_01_{component}.dat")));
        tables.push((g.unwrap(), sigma.unwrap()));
    }
    let _ = fs::remove_dir_all(&kept.dir);
    assert_eq!(exit_code(&kept.out), 0, "{}", text(&kept.out));
    assert_eq!(
        file_lines(&report),
        [
            "summary.txt",
            "density.txt",
            "energy.txt",
            "current.txt",
            "g_k0_s0.txt",
            "g_k0_s0_10_mat.dat",
            "g_k0_s0_10_ret.dat",
            "g_k0_s0_10_less.dat",
            "g_k0_s0_10_lmix.dat",
            "sigma_k0_s0.txt",
            "sigma_k0_s0_01_mat.dat",
            "sigma_k0_s0_01_ret.dat",
            "sigma_k0_s0_01_less.dat",
            "sigma_k0_s0_01_lmix.dat",
        ]
    );
    // a cluster has one dense block: the spin block is 0; the two files
    // of a component carry the same header
    for (g, sigma) in &tables {
        assert_eq!(header(g), header(sigma), "{sigma}");
    }
    // every number of the self-energy is zero: the block counts a line
    // of four cells whose first two are indices, a table the cells after
    // the two times
    for line in block.unwrap().lines() {
        let cells: Vec<&str> = line.split_whitespace().collect();
        if cells.len() == 4 && cells[0].parse::<i64>().is_ok() {
            assert_eq!(cells[2].parse::<f64>().unwrap(), 0.0, "{line}");
            assert_eq!(cells[3].parse::<f64>().unwrap(), 0.0, "{line}");
        }
    }
    for (_, sigma) in &tables {
        for line in sigma.lines().filter(|line| !line.starts_with('#')) {
            for cell in line.split_whitespace().skip(2) {
                assert_eq!(cell.parse::<f64>().unwrap(), 0.0, "{line}");
            }
        }
    }
}

/// V3c: `sigma_blocks` and `sigma_elements` are checked against the model
/// like `blocks` and `elements`.
#[test]
fn sigma_selection_errors() {
    for (selection, key, message) in [
        (
            "sigma_blocks = [1]",
            "output.sigma_blocks.0 (line",
            "k point 1 out of range: the model has 1 k point(s)",
        ),
        (
            "sigma_elements = [{ k = 0, spin = 0, i = 0, j = 4 }]",
            "output.sigma_elements.0.j (line",
            "index 4 out of range: the block has the size 4",
        ),
        (
            "sigma_elements = [{ k = 0, spin = 1, i = 0, j = 0 }]",
            "output.sigma_elements.0.spin (line",
            "spin block 1 out of range: the model has 1 spin block(s)",
        ),
    ] {
        let path = scratch(
            "sigma-selection",
            &format!("[cluster]\nsites = 2\n{SOLVER}\n[output]\n{selection}\n"),
        );
        let out = dry(&["cluster", path.as_str()]);
        assert_config_error(&out, &[key, message]);
    }
}

/// V3d: a failed run leaves `failure.txt` (the error, the stage, the KB
/// step and its time) and the Green's blocks of `blocks` next to
/// `summary.txt`, no table, and exits with 3.
#[test]
fn failed_run_dumps_its_diagnostic_and_the_green_blocks() {
    let kept = dimer_kept(
        "failure-dump",
        &format!("approximation = \"gw\"\n{QUENCH}"),
        &format!("{SMALL_SOLVER}step_max_iter = 1\n"),
        "blocks = [0]\n",
        &[],
    );
    let failure = fs::read_to_string(kept.dir.join("failure.txt"));
    let block = feynman::output::read_block(&kept.dir.join("g_k0_s0.txt"));
    let mut names: Vec<String> = fs::read_dir(&kept.dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    let _ = fs::remove_dir_all(&kept.dir);
    assert_run_failure(
        &kept.out,
        "propagation of KB step 4 (library step 3) did not converge within 1 iterations (error ",
    );
    names.sort();
    assert_eq!(names, ["failure.txt", "g_k0_s0.txt", "summary.txt"]);
    assert!(block.is_ok(), "the Green's block does not read back");
    let failure = failure.unwrap();
    let lines: Vec<&str> = failure.lines().collect();
    assert_eq!(
        lines[..3],
        [
            "# the run stopped at the step below: no solution was produced",
            "# the Green's blocks written with this file hold the iterate of the",
            "# last completed iteration of that step",
        ]
    );
    assert!(lines[3].starts_with(
        "error = propagation of KB step 4 (library step 3) did not converge within 1 iterations (error "
    ));
    // the time of the library step 3 of the grid of four steps
    let rest = &lines[4..];
    assert_eq!(
        rest,
        [
            "stage = propagate",
            "kb_step = 4",
            &format!("t = {}", fmt_g17(3.0 * (0.2 / 4.0))),
        ]
    );
}

/// V3e: `--diagnostics` puts every event of the driver on stderr, among
/// them the equation residual of every tenth propagation step and of the
/// last one, and the timing and the iteration counts of the stages in
/// the report; without the option stderr carries the residual events
/// alone and the report has none of these lines. Both modes of the
/// solver are covered, with the second Born dimer.
#[test]
fn diagnostics_report_the_equation_residual_and_the_statistics() {
    for mode in ["self-consistent", "one-shot"] {
        let solver =
            format!("nt = 24\nntau = 64\ntmax = 1.2\nbeta = 5.0\norder = 2\nmode = \"{mode}\"\n");
        let cluster = format!("approximation = \"2b\"\n{STATIC}");
        // the same output directory for both runs: the summary carries it
        let on = dimer_kept(
            &format!("diagnostics-{mode}"),
            &cluster,
            &solver,
            "",
            &["--diagnostics"],
        );
        let _ = fs::remove_dir_all(&on.dir);
        let off = dimer_kept(&format!("diagnostics-{mode}"), &cluster, &solver, "", &[]);
        let _ = fs::remove_dir_all(&off.dir);
        assert_eq!(exit_code(&on.out), 0, "{mode}: {}", text(&on.out));
        assert_eq!(exit_code(&off.out), 0, "{mode}: {}", text(&off.out));
        // the equation residual at the steps 10, 20 and 24 (the last one)
        let err = stderr(&on.out);
        let residuals: Vec<&str> = err
            .lines()
            .filter(|line| line.starts_with("propagate equation residual"))
            .collect();
        assert_eq!(residuals.len(), 3, "{mode}: {err}");
        for (line, kb_step, step) in [
            (residuals[0], 11, 10),
            (residuals[1], 21, 20),
            (residuals[2], 25, 24),
        ] {
            assert!(
                line.starts_with(&format!(
                    "propagate equation residual kb_step {kb_step} (step {step}, "
                )),
                "{mode}: {err}"
            );
            let value = line.rsplit(" = ").next().unwrap();
            assert!(value.parse::<f64>().unwrap() <= 1e-10, "{mode}: {line}");
        }
        assert!(err.contains(" iteration "), "{mode}: {err}");
        assert!(err.contains("predictor kb_step "), "{mode}: {err}");
        // without the option: the residual events alone (the one-shot
        // mode checks no residual and prints nothing)
        let plain = stderr(&off.out);
        if mode == "self-consistent" {
            assert!(
                plain.contains("propagate residual kb_step "),
                "{mode}: {plain}"
            );
        } else {
            assert!(plain.is_empty(), "{mode}: {plain}");
        }
        for absent in ["iteration", "predictor", "equation residual"] {
            assert!(!plain.contains(absent), "{mode}: {plain}");
        }
        // the statistics in the report, and nothing else different
        let report = stdout(&on.out);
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
                report
                    .lines()
                    .any(|line| line.starts_with(&format!("{key} = "))),
                "{mode}: {key} missing from {report}"
            );
        }
        assert!(!stdout(&off.out).contains("run.time_"), "{mode}");
        let stripped: Vec<&str> = report
            .lines()
            .filter(|line| !(line.starts_with("run.time_") || line.starts_with("run.iter_")))
            .collect();
        assert_eq!(
            stripped,
            stdout(&off.out).lines().collect::<Vec<&str>>(),
            "{mode}"
        );
    }
}

/// V3f: `--help` and `-h` print the usage, `--version` and `-V` the
/// version, both with exit code 0 and also next to other arguments.
#[test]
fn help_and_version_options() {
    for flag in ["--help", "-h"] {
        let out = run(&[flag]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        assert!(
            stdout(&out).starts_with(
                "usage: feynman <cluster|lattice|holstein|hubbard-holstein|kanamori> <config.toml>\n"
            ),
            "{}",
            stdout(&out)
        );
        assert!(stdout(&out).contains("[--diagnostics]"), "{}", stdout(&out));
        assert!(
            stdout(&out).contains("[--memory-budget GiB]"),
            "{}",
            stdout(&out)
        );
        assert!(stderr(&out).is_empty(), "{}", stderr(&out));
        let out = run(&["foo", "x.toml", flag]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        assert!(stdout(&out).starts_with("usage: feynman"));
    }
    let version = format!("feynman {}\n", env!("CARGO_PKG_VERSION"));
    for flag in ["--version", "-V"] {
        let out = run(&[flag]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        assert_eq!(stdout(&out), version);
        let out = run(&["cluster", "x.toml", flag]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        assert_eq!(stdout(&out), version);
    }
}

/// V3f: `--opt=value` is the same as `--opt value` for the options that
/// take a value; an unknown option is rejected with or without a value,
/// and the two spellings share the slot of an option.
#[test]
fn option_value_may_follow_an_equals_sign() {
    let path = config("cluster-hf.toml");
    let spaced = dry(&[
        "cluster",
        path.as_str(),
        "--threads",
        "3",
        "--output-dir",
        "elsewhere",
        "--memory-budget",
        "4",
    ]);
    let inline = dry(&[
        "cluster",
        path.as_str(),
        "--threads=3",
        "--output-dir=elsewhere",
        "--memory-budget=4",
    ]);
    assert_eq!(exit_code(&spaced), 0, "{}", text(&spaced));
    assert_eq!(exit_code(&inline), 0, "{}", text(&inline));
    // the budget is fixed: the memory available on the machine changes
    // between two runs
    assert_eq!(stdout(&spaced), stdout(&inline));
    assert!(stdout(&inline).contains("solver.threads = 3\n"));
    assert!(stdout(&inline).contains("output.dir = elsewhere\n"));
    let out = dry(&["cluster", path.as_str(), "--threads=1", "--threads", "2"]);
    assert_usage_error(&out, "--threads: given twice");
    let out = dry(&["cluster", path.as_str(), "--threads", "1", "--threads=2"]);
    assert_usage_error(&out, "--threads: given twice");
    let out = dry(&["cluster", path.as_str(), "--foo=1"]);
    assert_usage_error(&out, "--foo=1: unknown option");
    let out = dry(&["cluster", path.as_str(), "--dry-run=1"]);
    assert_usage_error(&out, "--dry-run=1: unknown option");
}

/// The key `tph-full` of `[kanamori]` (V10a of the v4 plan): the
/// particle-hole ladder of the full antisymmetrized kernel. The run
/// prints it in the summary and its two-particle output takes the channel
/// `ph`; the `[cluster]` table refuses the key.
#[test]
fn tph_full_key() {
    let dir = env::temp_dir().join(format!("feynman-cli-{}-tph-full", id()));
    let _ = fs::remove_dir_all(&dir);
    let path = scratch(
        "tph-full",
        &format!(
            "[kanamori]\napproximation = \"tph-full\"\nsites = 1\norbitals = 2\n\
             u = [1.0, 1.0]\nup = [0.6, 0.6]\nj = [0.3, 0.3]\nmu = 1.0\n\
             [solver]\nnt = 10\nntau = 64\ntmax = 0.5\nbeta = 5.0\norder = 2\n\
             [observables]\nlist = [\"two_particle\"]\n\
             [observables.two_particle]\nt = [5]\nwindow = 2\nnfft = 64\n\
             quantity = \"chi\"\nchannel = \"ph\"\n\
             [output]\ndir = \"{}\"\n",
            dir.display()
        ),
    );
    let out = run(&["kanamori", path.as_str(), "--threads", "1"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    let report = stdout(&out);
    assert!(report.contains("approximation = tph-full\n"), "{report}");
    assert!(
        report.contains("observables.two_particle.channel = ph\n"),
        "{report}"
    );
    let text = fs::read_to_string(dir.join("two_particle.txt")).unwrap();
    assert_eq!(
        text.lines().next(),
        Some("# t quantity channel i j omega re im")
    );
    let _ = fs::remove_dir_all(&dir);

    // the `[cluster]` table refuses the key
    let path = scratch(
        "tph-full-cluster",
        &format!("[cluster]\napproximation = \"tph-full\"{SOLVER}\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.approximation (line 2): expected one of hf, 2b, gw, tpp, tph, flex, toa, found \"tph-full\"",
        ],
    );
}

/// V14 of the v4 plan: the level of the optical response against the
/// solver. The conserving response is refused in the one-shot mode and
/// together with `drude = true`, its amplitude `eps` is refused at the
/// bubble level, and a probe step keeps its sources out of the start-up
/// block (`t >= window + order + 1`); every case is a configuration error
/// that names its key. The same probe step is accepted at the bubble
/// level.
#[test]
fn optical_response_diagnostics() {
    let optics = |solver: &str, tail: &str| {
        format!(
            "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, r = [1], t = -0.6 }}]{solver}\
             \n[observables]\nlist = [\"optical_conductivity\"]\
             \n[observables.optical_conductivity]\nt = [10]\nwindow = 8\nnfft = 256\n\
             axis = [0]\n{tail}"
        )
    };
    // the one-shot mode
    let path = scratch(
        "optical-response-oneshot",
        &optics(
            &format!("{SOLVER}mode = \"one-shot\"\n"),
            "response = \"conserving\"\n",
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "observables.optical_conductivity.response",
            "the conserving response is defined in the self-consistent mode alone (solver.mode = \"self-consistent\")",
        ],
    );
    // the Drude estimate
    let path = scratch(
        "optical-response-drude",
        &optics(SOLVER, "response = \"conserving\"\ndrude = true\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "observables.optical_conductivity.drude",
            "the Drude estimate needs the response over the whole history and is not defined at the conserving level",
        ],
    );
    // the amplitude at the bubble level
    let path = scratch("optical-response-eps", &optics(SOLVER, "eps = 0.5\n"));
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "observables.optical_conductivity.eps",
            "the key is defined for `response = \"conserving\"` alone",
        ],
    );
    // a probe step whose sources would enter the start-up block: the step
    // 10 is below `window + order + 1 = 14` at the conserving level
    let path = scratch(
        "optical-response-step",
        &optics(SOLVER, "response = \"conserving\"\n"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "observables.optical_conductivity.t.0",
            "expected an integer in 14..=192, found 10",
        ],
    );
    // the same step at the bubble level
    let path = scratch("optical-response-bubble", &optics(SOLVER, ""));
    let out = dry(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
}

/// V14 of the v4 plan: a run at the conserving level. The summary echoes
/// the level and its amplitude, the report counts the probe solves (two
/// per source step of the plan: the probe step `20` and the window `8`
/// give the sources `12..=20`), and the optical file is written after
/// every other file.
#[test]
fn conserving_response_is_reported() {
    let dir = env::temp_dir().join(format!("feynman-cli-{}-conserving", id()));
    let _ = fs::remove_dir_all(&dir);
    let path = scratch(
        "conserving",
        &format!(
            "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, r = [1], t = -0.6 }}]\n\
             \n[solver]\nnt = 40\nntau = 64\ntmax = 2.0\nbeta = 5.0\norder = 4\n\
             \n[observables]\nlist = [\"optical_conductivity\"]\
             \n[observables.optical_conductivity]\nt = [20]\nwindow = 8\nnfft = 128\n\
             axis = [0]\nresponse = \"conserving\"\neps = 0.5\n\
             \n[output]\ndir = \"{}\"\n",
            dir.display()
        ),
    );
    let out = run(&["cluster", path.as_str(), "--threads", "1"]);
    let _ = fs::remove_dir_all(&dir);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    let report = stdout(&out);
    for line in [
        "observables.optical_conductivity.response = conserving".to_string(),
        format!("observables.optical_conductivity.eps = {}", fmt_g17(0.5)),
        "run.optical_probe_solves = 18".to_string(),
    ] {
        assert!(report.contains(&format!("{line}\n")), "{report}");
    }
    assert_eq!(
        file_lines(&report),
        [
            "summary.txt",
            "density.txt",
            "energy.txt",
            "current.txt",
            "optical_conductivity.txt",
        ]
    );
}

/// V15 of the v5 plan refused the conserving response on a phonon table,
/// V19 writes it there: the two phonon tables accept the level, and a
/// run of the Holstein table reports its probe solves and writes the
/// optical file after every other file, as on the `lattice` table.
#[test]
fn conserving_response_takes_the_phonon_tables() {
    let optics = "\n[observables]\nlist = [\"optical_conductivity\"]\
                  \n[observables.optical_conductivity]\nt = [10]\nwindow = 4\nnfft = 64\n";
    for (model, table) in [
        ("holstein", "[holstein]\nnk = [4]\ng = 0.2\n"),
        (
            "hubbard-holstein",
            "[hubbard-holstein]\nnk = [4]\ng = 0.2\nu = [1.0]\n",
        ),
    ] {
        let path = scratch(
            &format!("{model}-conserving"),
            &format!("{table}{SOLVER}{optics}response = \"conserving\"\n"),
        );
        let out = dry(&[model, path.as_str()]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        let path = scratch(
            &format!("{model}-bubble"),
            &format!("{table}{SOLVER}{optics}"),
        );
        let out = dry(&[model, path.as_str()]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
    }
    // a run of the Holstein table: the probe step `20` and the window
    // `8` give the sources `12..=20`, two solves each
    let dir = env::temp_dir().join(format!("feynman-cli-{}-holstein-conserving", id()));
    let _ = fs::remove_dir_all(&dir);
    let path = scratch(
        "holstein-conserving-run",
        &format!(
            "[holstein]\nnk = [4]\ng = 0.2\n\
             \n[solver]\nnt = 40\nntau = 64\ntmax = 2.0\nbeta = 5.0\norder = 4\n\
             \n[observables]\nlist = [\"optical_conductivity\"]\
             \n[observables.optical_conductivity]\nt = [20]\nwindow = 8\nnfft = 128\n\
             axis = [0]\nresponse = \"conserving\"\neps = 0.5\n\
             \n[output]\ndir = \"{}\"\n",
            dir.display()
        ),
    );
    let out = run(&["holstein", path.as_str(), "--threads", "1"]);
    let _ = fs::remove_dir_all(&dir);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    let report = stdout(&out);
    for line in [
        "observables.optical_conductivity.response = conserving".to_string(),
        "run.optical_probe_solves = 18".to_string(),
    ] {
        assert!(report.contains(&format!("{line}\n")), "{report}");
    }
    assert_eq!(
        file_lines(&report),
        [
            "summary.txt",
            "density.txt",
            "phonon.txt",
            "energy.txt",
            "current.txt",
            "optical_conductivity.txt",
        ]
    );
}

/// V15 of the v5 plan: a cluster or a Kanamori table with more than the
/// maximum number of spin-orbitals is a configuration error at the line
/// of `sites`, before the run.
#[test]
fn cluster_size_is_a_configuration_error() {
    let path = scratch(
        "cluster-size",
        &format!("[cluster]\nsites = 13\nhopping = [{{ i = 0, j = 1, t = 1.0 }}]\n{SOLVER}"),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.sites (line 2): expected at most 24 spin-orbitals (2 x sites x orbitals), found 26",
        ],
    );
    let path = scratch(
        "kanamori-size",
        &format!("[kanamori]\nsites = 7\norbitals = 2\n{SOLVER}"),
    );
    let out = dry(&["kanamori", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "kanamori.sites (line 2): expected at most 24 spin-orbitals (2 x sites x orbitals), found 28",
        ],
    );
}

/// V15 of the v5 plan: a coupling takes one drive. A drive whose target
/// repeats that of an earlier drive is a configuration error at the line
/// of its `target`; the same drives on distinct targets pass.
#[test]
fn a_repeated_drive_target_is_a_configuration_error() {
    let drive = |target: &str, v1: f64| {
        format!("[[cluster.drive]]\ntarget = \"{target}\"\nv1 = {v1}\nt0 = 0.0\n")
    };
    let path = scratch(
        "repeated-target",
        &format!(
            "[cluster]\nsites = 2\nu = [0.0, 0.0]\n{}{}{}{SOLVER}",
            drive("u.0", 2.0),
            drive("u.1", 2.0),
            drive("u.0", 1.0)
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.drive.2.target (line 13): drive 2 repeats the target of drive 0: a coupling takes one drive",
        ],
    );
    let path = scratch(
        "distinct-targets",
        &format!(
            "[cluster]\nsites = 2\nu = [0.0, 0.0]\n{}{}{SOLVER}",
            drive("u.0", 2.0),
            drive("u.1", 2.0)
        ),
    );
    let out = dry(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
}

/// V15 of the v5 plan: a table with one site-orbital (one q point) reads
/// the indexed target `zeeman.0` (`g.0`, `omega.0`) as the constant
/// target: a run with it equals the run with the bare target.
#[test]
fn single_entry_takes_the_indexed_target() {
    let run_of = |model: &str, table: &str, target: &str| -> String {
        let dir = env::temp_dir().join(format!("feynman-cli-{}-single-entry", id()));
        let _ = fs::remove_dir_all(&dir);
        let path = scratch(
            "single-entry",
            &format!(
                "{table}[[{model}.drive]]\ntarget = \"{target}\"\nv1 = 0.6\nt0 = 0.0\n\
                 \n[solver]\nnt = 20\nntau = 24\ntmax = 1.0\nbeta = 5.0\norder = 4\n\
                 \n[output]\ndir = \"{}\"\n",
                dir.display()
            ),
        );
        let out = run(&[model, path.as_str(), "--threads", "1"]);
        let density = fs::read_to_string(dir.join("density.txt"));
        let energy = fs::read_to_string(dir.join("energy.txt"));
        let _ = fs::remove_dir_all(&dir);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        format!("{}\n{}", density.unwrap(), energy.unwrap())
    };
    for (model, table, target) in [
        ("lattice", "[lattice]\nnk = [2]\nzeeman = 0.1\n", "zeeman"),
        (
            "holstein",
            "[holstein]\nnk = [1]\ng = 0.2\nomega = 1.0\n",
            "g",
        ),
        (
            "holstein",
            "[holstein]\nnk = [1]\ng = 0.2\nomega = 1.0\n",
            "omega",
        ),
    ] {
        assert_eq!(
            run_of(model, table, &format!("{target}.0")),
            run_of(model, table, target),
            "{model}: {target}.0 against {target}"
        );
    }
}

// --- v5 V18: the memory estimate of the summary and the precheck ---

/// The `memory.` block of a summary: the lines in gigabytes (`1e9`
/// bytes) of counts in bytes, the peak being the payload, the workspaces
/// and the process itself.
fn memory_block(payload: f64, workspaces: f64, budget: f64) -> String {
    format!(
        "memory.payload = {}\nmemory.workspaces = {}\nmemory.estimated_peak = {}\nmemory.budget = {}\n",
        fmt_g17(payload / 1e9),
        fmt_g17(workspaces / 1e9),
        fmt_g17((payload + workspaces + PROCESS) / 1e9),
        fmt_g17(budget / 1e9)
    )
}

/// The bytes of one contour of a `4 x 4` block on the small dimer grid:
/// `B = 5 x 6 + 65 x 6 = 420` blocks of `16` bytes.
const DIMER_CONTOUR: f64 = 16.0 * 420.0 * 16.0;

/// The bytes of one `DysonWorkspace` of the order 2 for `4 x 4` blocks
/// on the small dimer grid: `(3 k^2 + 5 k + 19 + 8 (ntau + 1) + 3 (nt + 1)) d^2`
/// is `576 x 16` blocks.
const DIMER_DYSON: f64 = 576.0 * 256.0;

/// The bytes of one `Vie2Workspace` of the order 2 for `4 x 4` blocks on
/// the small dimer grid: `(3 k^2 + 5 k + 15 + 6 (ntau + 1) + 2 (nt + 1)) d^2`
/// is `437 x 16` blocks.
const DIMER_VIE2: f64 = 437.0 * 256.0;

/// The bytes of the process itself that the peak of the estimate carries
/// on top of the counted objects.
const PROCESS: f64 = 4.5e6;

/// V18: the summary ends with the estimate of the peak memory: the dimer
/// under GW keeps the three sets of the driver and the five bosons of its
/// ladder, beside the Dyson workspace and the Vie2 workspace of the
/// ladder; the block follows the configuration lines, `summary.txt`
/// carries it with the budget of the command line, and the report of the
/// run starts with the summary of the dry run.
#[test]
fn memory_block_is_printed_and_written() {
    let kept = dimer_kept(
        "memory-block",
        &format!("approximation = \"gw\"\n{STATIC}"),
        SMALL_SOLVER,
        "",
        &[],
    );
    let written = fs::read_to_string(kept.dir.join("summary.txt"));
    let _ = fs::remove_dir_all(&kept.dir);
    assert_eq!(exit_code(&kept.out), 0, "{}", text(&kept.out));
    let block = memory_block(
        8.0 * DIMER_CONTOUR,
        DIMER_DYSON + DIMER_VIE2,
        1024.0 * 1024.0 * 1024.0 * 1024.0,
    );
    let summary = stdout(&kept.dry);
    assert_eq!(
        summary,
        format!("{}{block}", config_summary(&kept.dry)),
        "{summary}"
    );
    assert!(summary.contains("\noutput.dir = "), "{summary}");
    assert_eq!(
        written.unwrap(),
        format!("{summary}feynman.version = {}\n", env!("CARGO_PKG_VERSION"))
    );
    assert!(
        stdout(&kept.out).starts_with(&summary),
        "{}",
        stdout(&kept.out)
    );
}

/// V18: an estimate above the budget prints one warning on stderr before
/// the run and never stops it: the dry run and the run of the dimer under
/// GW exit with 0 at a budget of `1e-6` GiB, the run writes its files.
#[test]
fn memory_warning_never_rejects() {
    let dir = env::temp_dir().join(format!("feynman-cli-{}-memory-warning", id()));
    let _ = fs::remove_dir_all(&dir);
    let path = scratch(
        "memory-warning",
        &format!(
            "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = -1.0 }}]\nmu = 1.0\n\
             approximation = \"gw\"\n{STATIC}\n[solver]\n{SMALL_SOLVER}[output]\n\
             dir = \"{}\"\n",
            dir.display()
        ),
    );
    let args = [
        "cluster",
        path.as_str(),
        "--threads",
        "1",
        "--memory-budget",
        "0.000001",
    ];
    let dry_run = dry(&args);
    let run = run(&args);
    let _ = fs::remove_dir_all(&dir);
    let budget = 1e-6 * 1024.0 * 1024.0 * 1024.0;
    let (payload, workspaces) = (8.0 * DIMER_CONTOUR, DIMER_DYSON + DIMER_VIE2);
    let warning = format!(
        "warning: the run is estimated to keep {} GB at its peak, above the memory budget of {} GB\n",
        fmt_g17((payload + workspaces + PROCESS) / 1e9),
        fmt_g17(budget / 1e9)
    );
    // the dry run: the summary with its block, the warning alone on stderr
    assert_eq!(exit_code(&dry_run), 0, "{}", text(&dry_run));
    assert!(
        stdout(&dry_run).ends_with(&memory_block(payload, workspaces, budget)),
        "{}",
        stdout(&dry_run)
    );
    assert_eq!(stderr(&dry_run), warning);
    // the run: the same summary, the warning before the events of the
    // driver, the files written
    assert_eq!(exit_code(&run), 0, "{}", text(&run));
    assert!(
        stdout(&run).starts_with(&stdout(&dry_run)),
        "{}",
        stdout(&run)
    );
    assert!(stderr(&run).starts_with(&warning), "{}", stderr(&run));
    assert_eq!(
        file_lines(&stdout(&run)),
        ["summary.txt", "density.txt", "energy.txt", "current.txt"]
    );
}

/// V18: `--memory-budget` takes one finite float above zero, in GiB and
/// in both spellings; a value that is not one is a configuration error
/// naming the option, a missing value and a second occurrence are usage
/// errors; without the option the budget is the memory available on the
/// machine, a positive line where it can be read.
#[test]
fn memory_budget_option_is_validated() {
    let path = config("cluster-hf.toml");
    for value in ["abc", "0", "-1", "inf", "nan", "1e400"] {
        let out = dry(&["cluster", path.as_str(), "--memory-budget", value]);
        assert_config_error(
            &out,
            &[&format!(
                "--memory-budget: expected a float > 0, found `{value}`"
            )],
        );
    }
    let out = dry(&["cluster", path.as_str(), "--memory-budget"]);
    assert_usage_error(&out, "--memory-budget: missing value");
    let out = dry(&[
        "cluster",
        path.as_str(),
        "--memory-budget",
        "1",
        "--memory-budget=2",
    ]);
    assert_usage_error(&out, "--memory-budget: given twice");
    // one GiB in both spellings: `1073741824` bytes, no warning
    let line = format!("memory.budget = {}\n", fmt_g17(1073741824.0 / 1e9));
    for option in ["--memory-budget 1", "--memory-budget=1"] {
        let mut full = vec!["cluster", path.as_str()];
        full.extend(option.split(' '));
        let out = dry(&full);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        assert!(stdout(&out).contains(&line), "{}", stdout(&out));
        assert!(stderr(&out).is_empty(), "{}", stderr(&out));
    }
    // without the option
    let out = dry(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    let summary = stdout(&out);
    let budget = summary
        .lines()
        .find_map(|line| line.strip_prefix("memory.budget = "));
    assert!(
        budget.is_none_or(|budget| budget.parse::<f64>().is_ok_and(|gigabytes| gigabytes > 0.0)),
        "{}",
        stdout(&out)
    );
}

/// The solver block of the cases of `run.drift_sz`: 20 steps of `0.05`,
/// 64 Matsubara intervals, the order 2, one thread.
const SZ_SOLVER: &str =
    "\n[solver]\nnt = 20\nntau = 64\ntmax = 1.0\nbeta = 5.0\norder = 2\nthreads = 1\n";

/// The value of the report line `run.drift_sz` of the standard output.
fn drift_sz(out: &Output) -> f64 {
    stdout(out)
        .lines()
        .find_map(|line| line.strip_prefix("run.drift_sz = "))
        .expect("the line run.drift_sz")
        .parse::<f64>()
        .unwrap()
}

/// The Kanamori atom (two orbitals) and the Kanamori dimer in the second
/// Born approximation, polarized by the Zeeman field `0.4`, with the
/// spin-flip term `J: 0 -> 0.3` at `t = 0`: the measured `run.drift_sz`
/// (the quick build, 2026-12-11).
const SZ_KANAMORI_ATOM: f64 = 2.37933e-05;
const SZ_KANAMORI_DIMER: f64 = 7.40080e-05;

/// The ring of four cells with a bond `V` in GW, polarized by the Zeeman
/// field `0.4`, with the quench `U: 2 -> 3` at `t = 0`: the measured
/// `run.drift_sz`.
const SZ_RING_BONDS: f64 = 6.73813e-05;

/// V20 (d) of the v5 plan: the report line `run.drift_sz`, after
/// `run.drift_e`, on the five subcommands; `N_up` and `N_down` are
/// conserved by every term of the tables, so the line is `0` on the free
/// minimal inputs and a residual of the solve on a par with `run.drift_n`
/// after a quench: at most three times its measured value on a polarized
/// Kanamori atom and dimer whose spin-flip term is switched on at
/// `t = 0`, and on a polarized ring with a bond `V`
/// (`docs/theory/lattice.md`, section 10).
#[test]
fn run_drift_sz_line() {
    for model in MODELS {
        let dir = env::temp_dir().join(format!("feynman-cli-{}-sz-{model}", id()));
        let path = config(&format!("{model}.toml"));
        let out = run(&[model, path.as_str(), "--output-dir", dir.to_str().unwrap()]);
        let _ = fs::remove_dir_all(&dir);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        let text = stdout(&out);
        let lines: Vec<&str> = text.lines().collect();
        let e = lines
            .iter()
            .position(|line| line.starts_with("run.drift_e = "))
            .unwrap();
        assert!(
            lines[e + 1].starts_with("run.drift_sz = "),
            "{}",
            stdout(&out)
        );
        assert_eq!(drift_sz(&out), 0.0, "{model}: {}", stdout(&out));
    }

    // the polarized cases after a quench: a fresh directory per run
    let atom = "[kanamori]\napproximation = \"2b\"\nsites = 1\norbitals = 2\n\
                onsite = [0.0, 0.0]\nhopping = [{ i = 0, j = 1, t = 0.5 }]\n\
                u = [0.5, 0.5]\nup = [0.3, 0.3]\nj = [0.0, 0.0]\nzeeman = [0.4, 0.4]\n\
                mu = 0.5\n[[kanamori.drive]]\ntarget = \"j.0\"\nv1 = 0.3\nt0 = 0.0\n\
                [[kanamori.drive]]\ntarget = \"j.1\"\nv1 = 0.3\nt0 = 0.0\n";
    let dimer = "[kanamori]\napproximation = \"2b\"\nsites = 2\norbitals = 1\n\
                 hopping = [{ i = 0, j = 1, t = 1.0 }]\nu = [0.5, 0.5]\nup = [0.3, 0.3]\n\
                 j = [0.0, 0.0]\nzeeman = [0.4, 0.4]\nmu = 0.5\n\
                 [[kanamori.drive]]\ntarget = \"j.0\"\nv1 = 0.3\nt0 = 0.0\n\
                 [[kanamori.drive]]\ntarget = \"j.1\"\nv1 = 0.3\nt0 = 0.0\n";
    let ring = "[lattice]\napproximation = \"gw\"\nnk = [4]\n\
                hopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [2.0]\n\
                v = [{ oi = 0, oj = 0, r = [1], v = 0.5 }]\nzeeman = [0.4]\nmu = 1.0\n\
                [[lattice.drive]]\ntarget = \"u.0\"\nv1 = 3.0\nt0 = 0.0\n";
    let cases = [
        ("kanamori", atom, SZ_KANAMORI_ATOM),
        ("kanamori", dimer, SZ_KANAMORI_DIMER),
        ("lattice", ring, SZ_RING_BONDS),
    ];
    for (n, (model, table, measured)) in cases.iter().enumerate() {
        let scratch = scratch(
            &format!("sz-{n}"),
            &format!("{table}{SZ_SOLVER}[output]\ndir = \"out\"\n"),
        );
        let dir = env::temp_dir().join(format!("feynman-cli-{}-sz-run-{n}", id()));
        let out = run(&[
            model,
            scratch.as_str(),
            "--output-dir",
            dir.to_str().unwrap(),
        ]);
        let _ = fs::remove_dir_all(&dir);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        let value = drift_sz(&out);
        eprintln!("run.drift_sz of case {n}: {value:.3e} (measured {measured:.3e})");
        assert!(
            value <= 3.0 * measured,
            "case {n}: run.drift_sz {value:.3e}"
        );
    }
}

/// V34 of the v5 plan: a standard output that is closed early (`| head
/// -1`) ends the program with the exit code 4 and one line on stderr,
/// not with a panic. The reading end is closed as soon as the child
/// runs; an attempt whose summary was written before that ends with 0,
/// so the case repeats the attempt until a write fails (twenty times at
/// most) and accepts no other outcome.
#[test]
fn closed_stdout_is_exit_4_and_not_a_panic() {
    let input = config("cluster.toml");
    let mut met = false;
    for _ in 0..20 {
        let mut child = Command::new(BIN)
            .args(["--dry-run", "cluster", &input])
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        // the reader of the summary goes away
        drop(child.stdout.take());
        let out = child.wait_with_output().unwrap();
        let err = stderr(&out);
        assert!(!err.contains("panicked"), "{err}");
        match exit_code(&out) {
            EXIT_OUTPUT => {
                assert_eq!(err.lines().count(), 1, "{err}");
                assert!(err.contains("could not write to stdout"), "{err}");
                met = true;
                break;
            }
            0 => {}
            other => panic!("exit code {other}: {err}"),
        }
    }
    assert!(met, "the closed pipe was not met in twenty attempts");
}
