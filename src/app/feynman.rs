//
// Project : QuYuan (曲院)
// File    : src/app/feynman.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the single command-line entry point of the crate
//

//! Command-line entry point:
//! `feynman <subcommand> <config> [--profile quick|release] [--threads N] [--output-dir DIR]`.
//!
//! Exit codes: 0 on success, 1 for configuration file errors, 2 for
//! command-line usage errors.

use std::env;
use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;

use feynman::config::typed::{Model, Overrides, Preset};
use feynman::config::value::Diag;

use feynman::config::toml::parse;
use feynman::config::typed::resolve;

const USAGE: &str = "usage: feynman <cluster|lattice|holstein|hubbard-holstein|kanamori> <config.toml> \
                     [--profile quick|release] [--threads N] [--output-dir DIR]";

/// Exit code of a configuration file error.
const EXIT_CONFIG: u8 = 1;

/// Exit code of a command-line usage error.
const EXIT_USAGE: u8 = 2;

/// Parsed command line.
struct CommandLine {
    model: Model,

    path: PathBuf,

    preset: Preset,

    overrides: Overrides,
}

fn parse_args(args: Vec<String>) -> Result<CommandLine, Diag> {
    let mut positional: Vec<String> = Vec::new();
    let mut preset: Option<String> = None;
    let mut overrides = Overrides::default();
    let mut args = args.into_iter();
    while let Some(arg) = args.next() {
        match arg.as_str() {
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
    })
}

/// Resolves the configuration and renders the summary.
fn run(cli: &CommandLine) -> Result<String, Vec<Diag>> {
    let text = fs::read_to_string(&cli.path).map_err(|e| {
        vec![Diag::nowhere(
            &cli.path.display().to_string(),
            e.to_string(),
        )]
    })?;
    let root = parse(&text).map_err(|d| vec![d])?;
    let config = resolve(&root, cli.model, cli.preset.clone(), &cli.overrides)?;
    Ok(config.to_string())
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
        Ok(summary) => {
            print!("{summary}");
            ExitCode::SUCCESS
        }
        Err(diags) => {
            for diag in diags {
                // command-line diagnostics name their option, not the file
                let prefix = if diag.path.starts_with("--") {
                    String::new()
                } else {
                    format!("{}: ", cli.path.display())
                };
                eprintln!("error: {prefix}{diag}");
            }
            ExitCode::from(EXIT_CONFIG)
        }
    }
}
