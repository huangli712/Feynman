//
// Project : QuYuan (曲院)
// File    : src/app/feynman.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the single command-line entry point of the crate
//

//!
//! Command-line entry point:
//! `feynman <subcommand> <config> [--profile quick|release] [--threads N]
//! [--output-dir DIR] [--memory-budget GiB] [--dry-run] [--diagnostics]`;
//! `--opt=value` is the same as `--opt value`.
//!
//! The binary prints the summary of the effective configuration (appendix
//! C.6) and runs it with the approximation of the `approximation` key of
//! the model table; the report of the run (`run::*` lines) follows and
//! the tables go to `output.dir`. The summary is flushed before the run
//! starts, so it is on stdout when the run fails. `--dry-run` stops after
//! the summary. The residual events of the driver go to stderr; with
//! `--diagnostics` every event of the driver does, and the report carries
//! timing and the iteration counts of the stages.
//!
//! The summary ends with the estimate of the peak memory of the run
//! (`run::memory`): `memory.payload`, `memory.workspaces` and
//! `memory.estimated_peak` in gigabytes, and `memory.budget`, the option
//! `--memory-budget` in GiB or else the memory available on the machine
//! (no line and no precheck without one). An estimate above the budget
//! prints one warning on stderr and never stops the run.
//!
//! Exit codes: 0 on success (also for `--help` and `--version`), 1 for
//! configuration file errors, 2 for command-line usage errors, 3 for a
//! failed run, 4 when the summary, the usage, the version or the report
//! could not be written to stdout (a closed pipe).
//!

use std::env;
use std::fs;
use std::io::{self, Write};
use std::path::PathBuf;
use std::process::ExitCode;

use feynman::config::{Diag, Model, Overrides, Preset};
use feynman::driver::{Diagnostics, LogEvent, Phase};

use feynman::config::{parse, resolve};
use feynman::run::execute_with_budget;
use feynman::run::memory::{budget, estimate};

const USAGE: &str = concat!(
    "usage: feynman <cluster|lattice|holstein|hubbard-holstein|kanamori> <config.toml>\n",
    "               [--profile quick|release] [--threads N] [--output-dir DIR] [--memory-budget GiB] [--dry-run]\n",
    "               [--diagnostics]\n",
    "options: --help, -h       print this usage and exit\n",
    "         --version, -V    print the version and exit\n",
    "         --opt=value      the same as --opt value"
);

/// Exit code of a configuration file error.
const EXIT_CONFIG: u8 = 1;

/// Exit code of a command-line usage error.
const EXIT_USAGE: u8 = 2;

/// Exit code of a failed run.
const EXIT_RUN: u8 = 3;

/// Exit code of an output that could not be written to stdout.
const EXIT_OUTPUT: u8 = 4;

/// The options that take a value, as `--opt value` or `--opt=value`.
const VALUE_OPTIONS: [&str; 4] = ["--profile", "--threads", "--output-dir", "--memory-budget"];

/// Parsed command line.
struct CommandLine {
    model: Model,

    path: PathBuf,

    preset: Preset,

    overrides: Overrides,

    /// The memory budget of the precheck in GiB, as given.
    memory_budget: Option<String>,

    dry_run: bool,

    diagnostics: bool,
}

/// What the command line could not do.
enum Failure {
    /// The command line is malformed: the diagnostic and the usage go to
    /// stderr.
    Usage(Diag),

    /// The configuration is rejected, in the file or in the overrides;
    /// the summary was not printed. `path` is the configuration file, the
    /// prefix of the diagnostics that do not name an option.
    Config { path: PathBuf, diags: Vec<Diag> },

    /// The run failed; the summary is on stdout already.
    Run(String),

    /// The summary, the usage, the version or the report could not be
    /// written to stdout (a closed pipe); the message goes to stderr.
    Output(String),
}

fn parse_args(args: Vec<String>) -> Result<CommandLine, Diag> {
    let mut positional: Vec<String> = Vec::new();
    let mut preset: Option<String> = None;
    let mut overrides = Overrides::default();
    let mut memory_budget: Option<String> = None;
    let mut dry_run = false;
    let mut diagnostics = false;
    // stores the value of an option that takes one; `--opt value` and
    // `--opt=value` share the slot
    let mut take = |name: &str, value: String| -> Result<(), Diag> {
        let slot = match name {
            "--profile" => &mut preset,
            "--threads" => &mut overrides.threads,
            "--memory-budget" => &mut memory_budget,
            _ => &mut overrides.output_dir,
        };
        if slot.is_some() {
            return Err(Diag::nowhere(name, "given twice"));
        }
        *slot = Some(value);
        Ok(())
    };
    let mut args = args.into_iter();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--dry-run" => dry_run = true,
            "--diagnostics" => diagnostics = true,
            "--profile" | "--threads" | "--output-dir" | "--memory-budget" => {
                let value = args
                    .next()
                    .ok_or_else(|| Diag::nowhere(&arg, "missing value"))?;
                take(&arg, value)?;
            }
            other => {
                let valued = other.starts_with("--").then(|| other.split_once('='));
                let Some((name, value)) = valued
                    .flatten()
                    .filter(|(name, _)| VALUE_OPTIONS.contains(name))
                else {
                    if other.starts_with("--") {
                        return Err(Diag::nowhere(other, "unknown option"));
                    }
                    positional.push(other.to_string());
                    continue;
                };
                take(name, value.to_string())?;
            }
        }
    }
    let [name, path] = positional.as_slice() else {
        if let Some(extra) = positional.get(2) {
            return Err(Diag::nowhere("", format!("unexpected argument `{extra}`")));
        }
        return Err(Diag::nowhere(
            "",
            "expected a subcommand and a configuration file",
        ));
    };
    let model = Model::from_name(name)
        .ok_or_else(|| Diag::nowhere(name, format!("unknown subcommand `{name}`")))?;
    Ok(CommandLine {
        model,
        path: PathBuf::from(path),
        preset: preset.map_or(Preset::Default, Preset::Named),
        overrides,
        dry_run,
        memory_budget,
        diagnostics,
    })
}

/// Writes `text` to stdout and flushes it: a write that fails (the
/// consumer of the output closed the pipe) is reported through
/// `Failure::Output` instead of a panic.
fn emit(text: &str) -> Result<(), Failure> {
    let mut out = io::stdout().lock();
    out.write_all(text.as_bytes())
        .and_then(|()| out.flush())
        .map_err(|e| Failure::Output(e.to_string()))
}

/// Runs the command line `args`: `--help` prints the usage and
/// `--version` the version; otherwise the configuration is resolved and
/// its summary printed, and without `--dry-run` the run follows and its
/// report is appended. The summary is flushed before the run starts.
fn run(args: Vec<String>) -> Result<(), Failure> {
    if args.iter().any(|arg| arg == "--help" || arg == "-h") {
        emit(&format!("{USAGE}\n"))?;
        return Ok(());
    }
    if args.iter().any(|arg| arg == "--version" || arg == "-V") {
        emit(&format!("feynman {}\n", env!("CARGO_PKG_VERSION")))?;
        return Ok(());
    }
    let cli = parse_args(args).map_err(Failure::Usage)?;
    // the diagnostics of the configuration carry the path of the file
    let rejected = |diags: Vec<Diag>| Failure::Config {
        path: cli.path.clone(),
        diags,
    };
    let text = fs::read_to_string(&cli.path).map_err(|e| {
        rejected(vec![Diag::nowhere(
            &cli.path.display().to_string(),
            e.to_string(),
        )])
    })?;
    let root = parse(&text).map_err(|d| rejected(vec![d]))?;
    let config = resolve(&root, cli.model, cli.preset.clone(), &cli.overrides).map_err(rejected)?;
    // the budget of the precheck: the option in GiB, else the memory
    // available on the machine; read once, the summary of the run repeats
    // the value
    let budget = match cli.memory_budget.as_deref() {
        Some(value) => {
            let gib = value
                .parse::<f64>()
                .ok()
                .filter(|gib| gib.is_finite() && *gib > 0.0)
                .ok_or_else(|| {
                    rejected(vec![Diag::nowhere(
                        "--memory-budget",
                        format!("expected a float > 0, found `{value}`"),
                    )])
                })?;
            budget(Some(gib))
        }
        None => budget(None),
    };
    emit(&config.to_string())?;
    let memory = estimate(&config);
    if let Some(memory) = &memory {
        emit(&memory.summary(budget).to_string())?;
    }
    // the summary reached stdout before the warning and the run: `emit`
    // flushes
    // the warning of the precheck, the estimate above the budget; it never
    // stops the run
    if let Some(warning) = memory.and_then(|memory| memory.warning(budget)) {
        eprintln!("{warning}");
    }
    if !cli.dry_run {
        // the residual of every accepted stage on stderr, in the style of
        // the examples of the library; with --diagnostics every event
        let mut log = |event: &LogEvent| {
            if cli.diagnostics || event.phase == Phase::Residual {
                eprintln!("{event}");
            }
        };
        let diagnostics = Diagnostics {
            on: cli.diagnostics,
        };
        let report = execute_with_budget(&config, &mut log, diagnostics, budget)
            .map_err(|e| Failure::Run(e.to_string()))?;
        emit(&report.to_string())?;
    }
    Ok(())
}

fn main() -> ExitCode {
    match run(env::args().skip(1).collect()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(Failure::Usage(diag)) => {
            eprintln!("error: {diag}");
            eprintln!("{USAGE}");
            ExitCode::from(EXIT_USAGE)
        }
        Err(Failure::Config { path, diags }) => {
            for diag in diags {
                // command-line diagnostics name their option, not the file
                let prefix = if diag.path.starts_with("--") || diag.path.is_empty() {
                    String::new()
                } else {
                    format!("{}: ", path.display())
                };
                eprintln!("error: {prefix}{diag}");
            }
            ExitCode::from(EXIT_CONFIG)
        }
        Err(Failure::Run(message)) => {
            eprintln!("error: run failed: {message}");
            ExitCode::from(EXIT_RUN)
        }
        Err(Failure::Output(message)) => {
            eprintln!("error: could not write to stdout: {message}");
            ExitCode::from(EXIT_OUTPUT)
        }
    }
}
