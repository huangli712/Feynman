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
use std::process::{Command, id};

use feynman::config::default_threads;

const BIN: &str = env!("CARGO_BIN_EXE_feynman");

/// Exit code of a configuration file error.
const EXIT_CONFIG: i32 = 1;

/// Exit code of a command-line usage error.
const EXIT_USAGE: i32 = 2;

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

fn stdout(out: &Output) -> String {
    String::from_utf8(out.stdout.clone()).unwrap()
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
    format!(
        "model = {model}\nprofile = {profile}\nsolver.nt = 200\nsolver.ntau = 200\n\
         solver.tmax = 5\nsolver.beta = 10\nsolver.order = 5\nsolver.threads = {threads}\n\
         output.dir = {dir}\n"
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
        let out = run(&[model, &config(&format!("{model}.toml")), "--threads", "8"]);
        assert_eq!(exit_code(&out), 0, "{}", text(&out));
        assert_eq!(
            stdout(&out),
            expected_summary(model, "base", 8, "out"),
            "{model}"
        );
        assert!(stderr(&out).is_empty());
    }
}

#[test]
fn threads_default_to_the_available_cores() {
    let out = run(&["cluster", &config("cluster.toml")]);
    assert_eq!(exit_code(&out), 0);
    assert_eq!(
        stdout(&out),
        expected_summary("cluster", "base", default_threads(), "out")
    );
}

#[test]
fn command_line_overrides_output_dir_and_threads() {
    let out = run(&[
        "cluster",
        &config("cluster.toml"),
        "--threads",
        "3",
        "--output-dir",
        "results",
    ]);
    assert_eq!(exit_code(&out), 0);
    assert_eq!(
        stdout(&out),
        expected_summary("cluster", "base", 3, "results")
    );
}

#[test]
fn options_may_precede_the_positionals() {
    let out = run(&[
        "--output-dir",
        "results",
        "cluster",
        &config("cluster.toml"),
        "--threads",
        "3",
    ]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        stdout(&out),
        expected_summary("cluster", "base", 3, "results")
    );
}

// --- C.7: the four preset rules ---

#[test]
fn rule_1_base_when_no_profile_flag_and_no_quick_preset() {
    let path = scratch("rule1", &format!("[cluster]{SOLVER}"));
    let out = run(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0);
    assert_eq!(
        stdout(&out),
        expected_summary("cluster", "base", default_threads(), "out")
    );
}

#[test]
fn rule_2_requesting_a_missing_preset_fails() {
    let path = scratch("rule2", &format!("[cluster]{SOLVER}"));
    let out = run(&["cluster", path.as_str(), "--profile", "quick"]);
    assert_config_error(&out, &["--profile: preset `quick` is not defined"]);
    let out = run(&["cluster", path.as_str(), "--profile", "other"]);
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
    let out = run(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        stdout(&out),
        expected_summary("cluster", "quick", 3, "preset-dir")
    );
    let out = run(&[
        "cluster",
        path.as_str(),
        "--threads",
        "4",
        "--output-dir",
        "cli-dir",
    ]);
    assert_eq!(
        stdout(&out),
        expected_summary("cluster", "quick", 4, "cli-dir")
    );
}

#[test]
fn rule_4_unselected_preset_with_unknown_key_fails() {
    let path = scratch(
        "rule4",
        &format!("[cluster]{SOLVER}\n[profile.release]\n[profile.release.solver]\nfoo = 1\n"),
    );
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["profile.release.solver.foo (line 11): unknown key"]);
}

#[test]
fn quick_preset_is_selected_by_default_and_overrides_the_base() {
    let path = scratch(
        "quick",
        &format!("[cluster]{SOLVER}\n[profile.quick]\n[profile.quick.solver]\nnt = 300\n"),
    );
    let out = run(&["cluster", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0);
    assert_eq!(
        stdout(&out),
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
    let out = run(&[
        "cluster",
        path.as_str(),
        "--profile",
        "release",
        "--threads",
        "2",
    ]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        stdout(&out),
        expected_summary("cluster", "release", 2, "out")
            .replace("solver.ntau = 200", "solver.ntau = 78")
    );
}

// --- C.4: every error class reports the key path and the line ---

#[test]
fn duplicate_key() {
    let path = scratch(
        "dup-key",
        &format!("[cluster]\nsites = 1\nsites = 2\n{SOLVER}"),
    );
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.sites (line 3): key is defined twice"]);
}

#[test]
fn duplicate_table_header() {
    let path = scratch("dup-table", "[solver]\n[solver]\n");
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["solver (line 2): table is declared twice"]);
}

#[test]
fn scalar_and_table_conflict() {
    let path = scratch("conflict", &format!("[cluster]\na = 1\na.b = 2\n{SOLVER}"));
    let out = run(&["cluster", path.as_str()]);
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
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &["cluster.a (line 3): an inline table cannot be extended"],
    );
}

#[test]
fn syntax_error_reports_the_line() {
    let path = scratch("syntax", "[solver]\nnt = 01\n");
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["solver.nt (line 2): invalid number `01`"]);
}

#[test]
fn unknown_key() {
    let path = scratch("unknown-key", &format!("[cluster]{SOLVER}foo = 1\n"));
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["solver.foo (line 8): unknown key"]);
}

#[test]
fn unknown_table() {
    let path = scratch("unknown-table", &format!("[extra]\n[cluster]{SOLVER}"));
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["extra (line 1): unknown table"]);
}

#[test]
fn table_of_another_subcommand() {
    let path = scratch("other-model", &format!("[lattice]\n[cluster]{SOLVER}"));
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["lattice (line 1): unknown subcommand table"]);
}

#[test]
fn missing_required_table() {
    let path = scratch(
        "no-model",
        "[solver]\nnt = 1\nntau = 1\ntmax = 1.0\nbeta = 1.0\norder = 1\n",
    );
    let out = run(&["kanamori", path.as_str()]);
    assert_config_error(&out, &["kanamori: missing required table"]);
}

#[test]
fn missing_required_key_reports_the_table() {
    let path = scratch(
        "no-key",
        "[cluster]\n\n[solver]\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\n",
    );
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["solver.order: missing required key"]);
}

#[test]
fn type_mismatch() {
    let path = scratch(
        "type",
        "[cluster]\n\n[solver]\nnt = 1.5\nntau = 200\ntmax = \"x\"\nbeta = 10.0\norder = 5\n",
    );
    let out = run(&["cluster", path.as_str()]);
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
    let out = run(&["cluster", path.as_str()]);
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
    let out = run(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        stdout(&out),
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
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["profile.quick.solver.bar (line 10): unknown key"]);
}

#[test]
fn missing_file() {
    let out = run(&["cluster", "/no/such/dir/config.toml"]);
    assert_config_error(&out, &["/no/such/dir/config.toml"]);
}

#[test]
fn bad_threads_on_the_command_line() {
    let path = config("cluster.toml");
    let out = run(&["cluster", path.as_str(), "--threads", "abc"]);
    assert_config_error(&out, &["--threads: expected an integer >= 1, found `abc`"]);
    let out = run(&["cluster", path.as_str(), "--threads", "0"]);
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
        let out = run(&["cluster", path.as_str()]);
        assert_config_error(&out, &[fragment]);
    }

    // the odd value comes from the selected preset: its line is reported
    let path = scratch(
        "grid-preset",
        &format!("[cluster]{SOLVER}[profile.quick.solver]\nntau = 203\n"),
    );
    let out = run(&["cluster", path.as_str()]);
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
    let out = run(&["cluster", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        stdout(&out),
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
    let out = run(&[]);
    assert_usage_error(&out, "expected a subcommand and a configuration file");
}

#[test]
fn unknown_subcommand() {
    let out = run(&["foo", "x.toml"]);
    assert_usage_error(&out, "unknown subcommand `foo`");
}

#[test]
fn unknown_option() {
    let out = run(&["cluster", "x.toml", "--foo"]);
    assert_usage_error(&out, "--foo: unknown option");
}

#[test]
fn option_without_value() {
    let out = run(&["cluster", "x.toml", "--threads"]);
    assert_usage_error(&out, "--threads: missing value");
    let out = run(&["cluster", "x.toml", "--profile"]);
    assert_usage_error(&out, "--profile: missing value");
}

#[test]
fn option_given_twice() {
    let out = run(&["cluster", "x.toml", "--threads", "1", "--threads", "2"]);
    assert_usage_error(&out, "--threads: given twice");
}

#[test]
fn too_many_positionals() {
    let out = run(&["cluster", "x.toml", "extra"]);
    assert_usage_error(&out, "unexpected argument `extra`");
}

#[test]
fn missing_config_path() {
    let out = run(&["cluster"]);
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
    let out = run(&["cluster", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(stdout(&out), expected_summary("cluster", "base", 2, "out"));
}

#[test]
fn cluster_bond_and_length_errors() {
    let path = scratch(
        "cluster-bond",
        &format!("[cluster]\nsites = 2\nv = [{{ i = 1, j = 0, v = 0.5 }}]\n{SOLVER}"),
    );
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.v.0: expected i < j, found 1, 0"]);

    let path = scratch(
        "cluster-length",
        &format!("[cluster]\nsites = 1\nu = [1.0, 2.0]\n{SOLVER}"),
    );
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.u (line 3): expected 1 entries, found 2"]);

    let path = scratch(
        "cluster-range",
        &format!("[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 3, t = 1.0 }}]\n{SOLVER}"),
    );
    let out = run(&["cluster", path.as_str()]);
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
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.drive.0.target (line 5): expected onsite.i | hopping.k | u.i | v.k | mu, found \"x.0\"",
        ],
    );

    let path = scratch(
        "cluster-step",
        &format!(
            "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"u.0\"\n\
             v1 = 0.0\nt0 = 0.0\nt1 = 1.0\n{SOLVER}"
        ),
    );
    let out = run(&["cluster", path.as_str()]);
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
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.drive.0.t1: a sin2 ramp needs t1 > t0"]);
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
    let out = run(&["cluster", path.as_str()]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(
        stdout(&out),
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
    let out = run(&["kanamori", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(stdout(&out), expected_summary("kanamori", "base", 2, "out"));
}

#[test]
fn kanamori_table_errors() {
    // the [cluster] table does not know the Kanamori lists
    let path = scratch(
        "kanamori-in-cluster",
        &format!("[cluster]\nsites = 1\norbitals = 2\nj = [0.3, 0.3]\n{SOLVER}"),
    );
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.j (line 4): unknown key"]);
    // nor their drive targets
    let path = scratch(
        "kanamori-target-cluster",
        &format!(
            "[cluster]\nsites = 1\nu = [1.0]\n[[cluster.drive]]\ntarget = \"j.0\"\n\
             v1 = 0.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "cluster.drive.0.target (line 5): expected onsite.i | hopping.k | u.i | v.k | mu, found \"j.0\"",
        ],
    );
    // the length of up
    let path = scratch(
        "kanamori-length",
        &format!("[kanamori]\nsites = 1\norbitals = 2\nup = [1.2]\n{SOLVER}"),
    );
    let out = run(&["kanamori", path.as_str()]);
    assert_config_error(&out, &["kanamori.up (line 4): expected 2 entries, found 1"]);
    // a drive beyond the entries of j
    let path = scratch(
        "kanamori-beyond",
        &format!(
            "[kanamori]\nsites = 1\norbitals = 2\nj = [0.3, 0.3]\n[[kanamori.drive]]\n\
             target = \"j.2\"\nv1 = 0.5\nt0 = 0.0\n{SOLVER}"
        ),
    );
    let out = run(&["kanamori", path.as_str()]);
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
    let out = run(&["lattice", path.as_str(), "--threads", "2"]);
    assert_eq!(exit_code(&out), 0, "{}", text(&out));
    assert_eq!(stdout(&out), expected_summary("lattice", "base", 2, "out"));
}

#[test]
fn lattice_table_errors() {
    // the [cluster] table does not know the k grid
    let path = scratch(
        "lattice-in-cluster",
        &format!("[cluster]\nsites = 1\nnk = [2]\n{SOLVER}"),
    );
    let out = run(&["cluster", path.as_str()]);
    assert_config_error(&out, &["cluster.nk (line 3): unknown key"]);
    // the dimensions against nk
    let path = scratch(
        "lattice-dim",
        &format!("[lattice]\nnk = [2, 2]\nlattice = [[1.0, 0.0]]\n{SOLVER}"),
    );
    let out = run(&["lattice", path.as_str()]);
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
    let out = run(&["lattice", path.as_str()]);
    assert_config_error(&out, &["lattice.lattice: the lattice vectors are singular"]);
    // the length of u against sites * orbitals
    let path = scratch(
        "lattice-length",
        &format!("[lattice]\nnk = [2]\nbasis = [[0.0], [0.5]]\nu = [1.0]\n{SOLVER}"),
    );
    let out = run(&["lattice", path.as_str()]);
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
    let out = run(&["lattice", path.as_str()]);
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
    let out = run(&["lattice", path.as_str()]);
    assert_config_error(
        &out,
        &["lattice.drive.0: drive of hopping.1 beyond the entries of the table"],
    );
    // the field table needs every key
    let path = scratch(
        "lattice-field",
        &format!("[lattice]\nnk = [2]\n[lattice.field]\ne0 = 1.0\nomega = 8.0\n{SOLVER}"),
    );
    let out = run(&["lattice", path.as_str()]);
    assert_config_error(
        &out,
        &[
            "lattice.field.t0: missing required key",
            "lattice.field.width: missing required key",
        ],
    );
}
