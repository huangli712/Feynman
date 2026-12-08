//
// Project : QuYuan (曲院)
// File    : src/app/feynman.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the single command-line entry point of the crate
//

//!
//! Command-line entry point:
//! `feynman <subcommand> <config> [--profile quick|release] [--threads N]
//! [--output-dir DIR] [--dry-run] [--diagnostics]`; `--opt=value` is the
//! same as `--opt value`.
//!
//! The binary prints the summary of the effective configuration (appendix
//! C.6) and runs it with the approximation of the `approximation` key of
//! the model table; the report of the run (`run::*` lines) follows and
//! the tables go to `output.dir`. The summary is flushed before the run
//! starts, so it is on stdout when the run fails. `--dry-run` stops after
//! the summary. The residual events of the driver go to stderr; with
//! `--diagnostics` every event of the driver does, and the report carries
//! the timing and the iteration counts of the stages.
//!
//! Exit codes: 0 on success (also for `--help` and `--version`), 1 for
//! configuration file errors, 2 for command-line usage errors, 3 for a
//! failed run.
//!

use std::env;
use std::fs;
use std::io::{self, Write};
use std::path::PathBuf;
use std::process::ExitCode;

use feynman::config::{Diag, Model, Overrides, Preset};
use feynman::driver::{Diagnostics, LogEvent, Phase};

use feynman::config::{parse, resolve};
use feynman::run::execute_with;

const USAGE: &str = concat!(
    "usage: feynman <cluster|lattice|holstein|hubbard-holstein|kanamori> <config.toml>\n",
    "               [--profile quick|release] [--threads N] [--output-dir DIR] [--dry-run]\n",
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

/// The options that take a value, as `--opt value` or `--opt=value`.
const VALUE_OPTIONS: [&str; 3] = ["--profile", "--threads", "--output-dir"];

/// Parsed command line.
struct CommandLine {
    model: Model,

    path: PathBuf,

    preset: Preset,

    overrides: Overrides,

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
}

fn parse_args(args: Vec<String>) -> Result<CommandLine, Diag> {
    let mut positional: Vec<String> = Vec::new();
    let mut preset: Option<String> = None;
    let mut overrides = Overrides::default();
    let mut dry_run = false;
    let mut diagnostics = false;
    // stores the value of an option that takes one; `--opt value` and
    // `--opt=value` share the slot
    let mut take = |name: &str, value: String| -> Result<(), Diag> {
        let slot = match name {
            "--profile" => &mut preset,
            "--threads" => &mut overrides.threads,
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
            "--profile" | "--threads" | "--output-dir" => {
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
        diagnostics,
    })
}

/// Runs the command line `args`: `--help` prints the usage and
/// `--version` the version; otherwise the configuration is resolved and
/// its summary printed, and without `--dry-run` the run follows and its
/// report is appended. The summary is flushed before the run starts.
fn run(args: Vec<String>) -> Result<(), Failure> {
    if args.iter().any(|arg| arg == "--help" || arg == "-h") {
        println!("{USAGE}");
        return Ok(());
    }
    if args.iter().any(|arg| arg == "--version" || arg == "-V") {
        println!("feynman {}", env!("CARGO_PKG_VERSION"));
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
    print!("{config}");
    if !cli.dry_run {
        // the summary reaches stdout before the run starts
        let _ = io::stdout().flush();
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
        let report = execute_with(&config, &mut log, diagnostics)
            .map_err(|e| Failure::Run(e.to_string()))?;
        print!("{report}");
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
    }
}
