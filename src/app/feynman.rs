//
// Project : QuYuan (曲院)
// File    : src/app/feynman.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the single command-line entry point of the crate
//

//!
//! Command-line entry point:
//! `feynman <subcommand> <config> [--profile quick|release] [--threads N]
//! [--output-dir DIR] [--dry-run]`.
//!
//! The binary prints the summary of the effective configuration (appendix
//! C.6), then runs it with the approximation of the `approximation` key of
//! the model table and prints the report of the run (`run::*` lines); the
//! tables go to `output.dir`. `--dry-run` stops after the summary. The
//! residual events of the driver go to stderr.
//!
//! Exit codes: 0 on success, 1 for configuration file errors, 2 for
//! command-line usage errors, 3 for a failed run.
//!

use std::env;
use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;

use feynman::config::{Diag, Model, Overrides, Preset};
use feynman::driver::{LogEvent, Phase};

use feynman::config::{parse, resolve};
use feynman::run::execute;

const USAGE: &str = "usage: feynman <cluster|lattice|holstein|hubbard-holstein|kanamori> <config.toml> \
                      [--profile quick|release] [--threads N] [--output-dir DIR] [--dry-run]";

/// Exit code of a configuration file error.
const EXIT_CONFIG: u8 = 1;

/// Exit code of a command-line usage error.
const EXIT_USAGE: u8 = 2;

/// Exit code of a failed run.
const EXIT_RUN: u8 = 3;

/// Parsed command line.
struct CommandLine {
    model: Model,

    path: PathBuf,

    preset: Preset,

    overrides: Overrides,

    dry_run: bool,
}

fn parse_args(args: Vec<String>) -> Result<CommandLine, Diag> {
    let mut positional: Vec<String> = Vec::new();
    let mut preset: Option<String> = None;
    let mut overrides = Overrides::default();
    let mut dry_run = false;
    let mut args = args.into_iter();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--dry-run" => dry_run = true,
            "--profile" | "--threads" | "--output-dir" => {
                let value = args
                    .next()
                    .ok_or_else(|| Diag::nowhere(&arg, "missing value"))?;
                let slot = match arg.as_str() {
                    "--profile" => &mut preset,
                    "--threads" => &mut overrides.threads,
                    _ => &mut overrides.output_dir,
                };
                if slot.is_some() {
                    return Err(Diag::nowhere(&arg, "given twice"));
                }
                *slot = Some(value);
            }
            other if other.starts_with("--") => {
                return Err(Diag::nowhere(other, "unknown option"));
            }
            other => positional.push(other.to_string()),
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
    })
}

/// Resolves the configuration and renders the summary; without
/// `--dry-run` the run follows and its report is appended.
fn run(cli: &CommandLine) -> Result<String, Vec<Diag>> {
    let text = fs::read_to_string(&cli.path).map_err(|e| {
        vec![Diag::nowhere(
            &cli.path.display().to_string(),
            e.to_string(),
        )]
    })?;
    let root = parse(&text).map_err(|d| vec![d])?;
    let config = resolve(&root, cli.model, cli.preset.clone(), &cli.overrides)?;
    if cli.dry_run {
        return Ok(config.to_string());
    }
    // the residual of every accepted stage on stderr, in the style of the
    // examples of the library
    let mut log = |event: &LogEvent| {
        if event.phase == Phase::Residual {
            eprintln!("{event}");
        }
    };
    let report = execute(&config, &mut log)
        .map_err(|e| vec![Diag::nowhere("", format!("run failed: {e}"))])?;
    Ok(format!("{config}{report}"))
}

fn main() -> ExitCode {
    let cli = match parse_args(env::args().skip(1).collect()) {
        Ok(cli) => cli,
        Err(diag) => {
            eprintln!("error: {diag}");
            eprintln!("{USAGE}");
            return ExitCode::from(EXIT_USAGE);
        }
    };
    match run(&cli) {
        Ok(text) => {
            print!("{text}");
            ExitCode::SUCCESS
        }
        Err(diags) => {
            let failed = diags.iter().any(|d| d.message.starts_with("run failed"));
            for diag in diags {
                // command-line diagnostics name their option, not the file
                let prefix = if diag.path.starts_with("--") || diag.path.is_empty() {
                    String::new()
                } else {
                    format!("{}: ", cli.path.display())
                };
                eprintln!("error: {prefix}{diag}");
            }
            ExitCode::from(if failed { EXIT_RUN } else { EXIT_CONFIG })
        }
    }
}
