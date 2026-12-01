//! Typed configuration of PLAN.md appendix C.2: schema validation, presets,
//! command-line overrides and defaults (appendix C.3 and C.4).

use std::fmt;
use std::num::NonZeroUsize;
use std::thread::available_parallelism;

use super::merge::merge;
use super::value::{Diag, Entry, Table, Value, join_path};

/// The five subcommands; each one owns exactly one model table.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    /// Finite real-space cluster.
    Cluster,
    /// k-space lattice.
    Lattice,
    /// Lattice Holstein (Migdal).
    Holstein,
    /// Lattice Hubbard-Holstein.
    HubbardHolstein,
    /// Multi-orbital Kanamori cluster.
    Kanamori,
}

impl Model {
    /// Every subcommand.
    pub const ALL: [Model; 5] = [
        Model::Cluster,
        Model::Lattice,
        Model::Holstein,
        Model::HubbardHolstein,
        Model::Kanamori,
    ];

    /// Name of the subcommand and of its model table.
    pub fn name(self) -> &'static str {
        match self {
            Model::Cluster => "cluster",
            Model::Lattice => "lattice",
            Model::Holstein => "holstein",
            Model::HubbardHolstein => "hubbard-holstein",
            Model::Kanamori => "kanamori",
        }
    }

    /// Subcommand with this name, if any.
    pub fn from_name(name: &str) -> Option<Model> {
        Model::ALL.into_iter().find(|model| model.name() == name)
    }
}

/// Effective `[solver]` values.
#[derive(Clone, Debug, PartialEq)]
pub struct Solver {
    /// Number of real-time steps, at least 1.
    pub nt: i64,
    /// Number of Matsubara points, at least 1.
    pub ntau: i64,
    /// Real-time extent, positive.
    pub tmax: f64,
    /// Inverse temperature, positive.
    pub beta: f64,
    /// Integrator order, 1 to 5.
    pub order: i64,
    /// Number of threads, at least 1; defaults to the available cores.
    pub threads: usize,
}

/// Effective `[output]` values.
#[derive(Clone, Debug, PartialEq)]
pub struct Output {
    /// Output directory, `"out"` by default.
    pub dir: String,
}

/// Effective configuration of one run.
#[derive(Clone, Debug, PartialEq)]
pub struct Config {
    /// Subcommand the configuration belongs to.
    pub model: Model,
    /// Preset in effect: `quick`, `release` or `base`.
    pub preset: String,
    /// Effective solver settings.
    pub solver: Solver,
    /// Effective output settings.
    pub output: Output,
}

impl fmt::Display for Config {
    /// The summary printed by the binary (appendix C.6).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = &self.solver;
        writeln!(f, "model = {}", self.model.name())?;
        writeln!(f, "profile = {}", self.preset)?;
        writeln!(f, "solver.nt = {}", s.nt)?;
        writeln!(f, "solver.ntau = {}", s.ntau)?;
        writeln!(f, "solver.tmax = {}", kadanoffbaym::io::fmt_g17(s.tmax))?;
        writeln!(f, "solver.beta = {}", kadanoffbaym::io::fmt_g17(s.beta))?;
        writeln!(f, "solver.order = {}", s.order)?;
        writeln!(f, "solver.threads = {}", s.threads)?;
        writeln!(f, "output.dir = {}", self.output.dir)
    }
}

/// Which preset to apply.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Preset {
    /// No `--profile`: `quick` when the file defines it, otherwise the
    /// base configuration alone.
    Default,
    /// `--profile NAME`; the preset must exist in the file.
    Named(String),
}

/// Raw command-line overrides.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Overrides {
    /// `--threads N`, unparsed.
    pub threads: Option<String>,
    /// `--output-dir DIR`.
    pub output_dir: Option<String>,
}

/// Number of threads when neither the file nor the command line says.
pub fn default_threads() -> usize {
    available_parallelism().map(NonZeroUsize::get).unwrap_or(1)
}

/// Validates the configuration tree of `model` and resolves presets,
/// overrides and defaults in the order of appendix C.3.
pub fn resolve(
    root: &Table,
    model: Model,
    preset: Preset,
    overrides: &Overrides,
) -> Result<Config, Vec<Diag>> {
    let mut diags = Vec::new();

    let profiles = profile_table(root, &mut diags);
    read_instance(root, "", model, true, &mut diags);
    if let Some(profiles) = profiles {
        check_profiles(profiles, model, &mut diags);
    }

    let (name, overlay) = select_preset(profiles, preset, &mut diags);
    let threads = check_threads(overrides, &mut diags);
    if !diags.is_empty() {
        return Err(diags);
    }

    let mut merged = root.clone();
    merged.entries.retain(|entry| entry.key != "profile");
    if let Some(overlay) = overlay {
        merge(&mut merged, overlay);
    }
    let instance = read_instance(&merged, "", model, true, &mut diags);
    let (Some(mut solver), output) = (instance.solver, instance.output) else {
        return Err(diags);
    };
    if let Some(threads) = threads {
        solver.threads = threads;
    }
    let dir = match (overrides.output_dir.clone(), output) {
        (Some(dir), _) => dir,
        (None, Some(output)) => output.dir,
        (None, None) => "out".to_string(),
    };
    Ok(Config {
        model,
        preset: name,
        solver,
        output: Output { dir },
    })
}

/// Returns the `[profile]` table when present.
fn profile_table<'a>(root: &'a Table, diags: &mut Vec<Diag>) -> Option<&'a Table> {
    let entry = root.entry("profile")?;
    match entry.value.as_table() {
        Some(table) => Some(table),
        None => {
            diags.push(Diag::at(
                "profile",
                entry.line,
                format!("expected a table, found {}", entry.value.type_name()),
            ));
            None
        }
    }
}

/// Validates every preset in the file as a partial instance, selected or not.
fn check_profiles(profiles: &Table, model: Model, diags: &mut Vec<Diag>) {
    for entry in &profiles.entries {
        let path = join_path("profile", &entry.key);
        match (entry.key.as_str(), entry.value.as_table()) {
            ("quick" | "release", Some(table)) => {
                read_instance(table, &path, model, false, diags);
            }
            ("quick" | "release", None) => diags.push(Diag::at(
                &path,
                entry.line,
                format!("expected a table, found {}", entry.value.type_name()),
            )),
            _ => diags.push(Diag::at(&path, entry.line, "unknown preset")),
        }
    }
}

/// Picks the preset; returns its name and table (`("base", None)` when the
/// base configuration stands alone).
fn select_preset<'a>(
    profiles: Option<&'a Table>,
    preset: Preset,
    diags: &mut Vec<Diag>,
) -> (String, Option<&'a Table>) {
    let find = |name: &str| {
        profiles
            .and_then(|table| table.get(name))
            .and_then(Value::as_table)
    };
    match &preset {
        Preset::Default => match find("quick") {
            Some(table) => ("quick".to_string(), Some(table)),
            None => ("base".to_string(), None),
        },
        Preset::Named(name) => match find(name) {
            Some(table) => (name.clone(), Some(table)),
            None => {
                diags.push(Diag::nowhere(
                    "--profile",
                    format!("preset `{name}` is not defined in the configuration file"),
                ));
                (String::new(), None)
            }
        },
    }
}

/// `--threads` value; must be an integer of at least 1.
fn check_threads(overrides: &Overrides, diags: &mut Vec<Diag>) -> Option<usize> {
    let raw = overrides.threads.as_deref()?;
    match raw
        .parse::<i64>()
        .ok()
        .filter(|n| *n >= 1)
        .and_then(|n| usize::try_from(n).ok())
    {
        Some(n) => Some(n),
        None => {
            diags.push(Diag::nowhere(
                "--threads",
                format!("expected an integer >= 1, found `{raw}`"),
            ));
            None
        }
    }
}

/// Typed values read from one instance.
struct Instance {
    solver: Option<Solver>,
    output: Option<Output>,
}

/// Reads the instance under `prefix` against the schema of `model`; when
/// `required` is set, missing tables and keys are reported. Only an
/// instance at the root (`prefix` empty) may carry the `profile` table.
fn read_instance(
    table: &Table,
    prefix: &str,
    model: Model,
    required: bool,
    diags: &mut Vec<Diag>,
) -> Instance {
    let mut instance = Instance {
        solver: None,
        output: None,
    };
    let mut model_seen = false;
    for entry in &table.entries {
        if prefix.is_empty() && entry.key == "profile" {
            continue;
        }
        let path = join_path(prefix, &entry.key);
        let name = entry.key.as_str();
        match (name, entry.value.as_table()) {
            ("solver", Some(solver)) => {
                let (partial, present) = read_solver(solver, &path, diags);
                instance.solver = if required {
                    partial.complete(&present, &path, diags)
                } else {
                    None
                };
            }
            ("output", Some(output)) => {
                instance.output = read_output(output, &path, diags).map(|dir| Output {
                    dir: dir.unwrap_or_else(|| "out".to_string()),
                });
            }
            (_, Some(_)) if name == model.name() => {
                check_model_table(&entry.value, &path, diags);
                model_seen = true;
            }
            (_, Some(_)) => {
                let is_other_model = Model::from_name(name).is_some_and(|m| m != model);
                let kind = if is_other_model {
                    "subcommand table"
                } else {
                    "table"
                };
                diags.push(Diag::at(&path, entry.line, format!("unknown {kind}")));
            }
            (_, None) if is_schema_table(name, model) => diags.push(Diag::at(
                &path,
                entry.line,
                format!("expected a table, found {}", entry.value.type_name()),
            )),
            (_, None) => diags.push(Diag::at(&path, entry.line, "unknown key")),
        }
    }
    if required {
        if !table.entries.iter().any(|entry| entry.key == "solver") {
            diags.push(Diag::nowhere(
                &join_path(prefix, "solver"),
                "missing required table",
            ));
        }
        if !model_seen {
            diags.push(Diag::nowhere(
                &join_path(prefix, model.name()),
                "missing required table",
            ));
        }
    }
    instance
}

fn is_schema_table(name: &str, model: Model) -> bool {
    matches!(name, "solver" | "output") || name == model.name()
}

/// P0 declares no model fields: every key of the model table is unknown.
fn check_model_table(model: &Value, path: &str, diags: &mut Vec<Diag>) {
    let Some(table) = model.as_table() else {
        return;
    };
    for entry in &table.entries {
        diags.push(Diag::at(
            &join_path(path, &entry.key),
            entry.line,
            "unknown key",
        ));
    }
}

/// Solver fields as read; `None` when absent or invalid.
#[derive(Default)]
struct PartialSolver {
    nt: Option<i64>,
    ntau: Option<i64>,
    tmax: Option<f64>,
    beta: Option<f64>,
    order: Option<i64>,
    threads: Option<usize>,
}

impl PartialSolver {
    /// Reports every required key that is absent from `present` and yields
    /// the solver with the thread default filled in. Keys that are present
    /// but invalid were already reported while reading.
    fn complete(self, present: &[&str], path: &str, diags: &mut Vec<Diag>) -> Option<Solver> {
        for key in ["nt", "ntau", "tmax", "beta", "order"] {
            if !present.contains(&key) {
                diags.push(Diag::nowhere(&join_path(path, key), "missing required key"));
            }
        }
        Some(Solver {
            nt: self.nt?,
            ntau: self.ntau?,
            tmax: self.tmax?,
            beta: self.beta?,
            order: self.order?,
            threads: self.threads.unwrap_or_else(default_threads),
        })
    }
}

/// Reads the solver fields; returns them together with the names of the
/// known keys that are present.
fn read_solver<'a>(
    table: &'a Table,
    path: &str,
    diags: &mut Vec<Diag>,
) -> (PartialSolver, Vec<&'a str>) {
    let mut partial = PartialSolver::default();
    let mut present = Vec::new();
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        match entry.key.as_str() {
            "nt" => partial.nt = integer_at_least(entry, &key_path, 1, diags),
            "ntau" => partial.ntau = integer_at_least(entry, &key_path, 1, diags),
            "order" => partial.order = integer_in_range(entry, &key_path, 1, 5, diags),
            "threads" => {
                partial.threads = integer_at_least(entry, &key_path, 1, diags)
                    .and_then(|n| usize::try_from(n).ok());
            }
            "tmax" => partial.tmax = positive_float(entry, &key_path, diags),
            "beta" => partial.beta = positive_float(entry, &key_path, diags),
            _ => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
        }
        if matches!(
            entry.key.as_str(),
            "nt" | "ntau" | "tmax" | "beta" | "order" | "threads"
        ) {
            present.push(entry.key.as_str());
        }
    }
    (partial, present)
}

/// Reads `[output]`; `None` when the table itself is invalid, otherwise
/// the `dir` value, which is optional.
fn read_output(table: &Table, path: &str, diags: &mut Vec<Diag>) -> Option<Option<String>> {
    let mut dir = None;
    for entry in &table.entries {
        if entry.key == "dir" {
            match &entry.value {
                Value::String(s) => dir = Some(s.clone()),
                other => diags.push(Diag::at(
                    &join_path(path, "dir"),
                    entry.line,
                    format!("expected string, found {}", other.type_name()),
                )),
            }
        } else {
            diags.push(Diag::at(
                &join_path(path, &entry.key),
                entry.line,
                "unknown key",
            ));
        }
    }
    Some(dir)
}

fn integer_at_least(entry: &Entry, path: &str, min: i64, diags: &mut Vec<Diag>) -> Option<i64> {
    let Value::Integer(n) = entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected integer, found {}", entry.value.type_name()),
        ));
        return None;
    };
    if n < min {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected an integer >= {min}, found {n}"),
        ));
        return None;
    }
    Some(n)
}

fn integer_in_range(
    entry: &Entry,
    path: &str,
    lo: i64,
    hi: i64,
    diags: &mut Vec<Diag>,
) -> Option<i64> {
    let Value::Integer(n) = entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected integer, found {}", entry.value.type_name()),
        ));
        return None;
    };
    if !(lo..=hi).contains(&n) {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected an integer in {lo}..={hi}, found {n}"),
        ));
        return None;
    }
    Some(n)
}

fn positive_float(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<f64> {
    let x = match entry.value {
        Value::Float(x) => x,
        Value::Integer(n) => n as f64,
        _ => {
            diags.push(Diag::at(
                path,
                entry.line,
                format!("expected float, found {}", entry.value.type_name()),
            ));
            return None;
        }
    };
    if x <= 0.0 {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected a float > 0, found {x}"),
        ));
        return None;
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::toml::parse;

    /// Lines 1-8; `[solver]` is the open table afterwards.
    const MINIMAL: &str =
        "[cluster]\n\n[solver]\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\norder = 5\n";

    fn resolve_text(text: &str) -> Result<Config, Vec<Diag>> {
        resolve(
            &parse(text).unwrap(),
            Model::Cluster,
            Preset::Default,
            &Overrides::default(),
        )
    }

    fn ok(text: &str) -> Config {
        resolve_text(text).unwrap()
    }

    fn errs(text: &str) -> Vec<Diag> {
        resolve_text(text).unwrap_err()
    }

    fn with_named(text: &str, name: &str, overrides: &Overrides) -> Result<Config, Vec<Diag>> {
        resolve(
            &parse(text).unwrap(),
            Model::Cluster,
            Preset::Named(name.to_string()),
            overrides,
        )
    }

    #[test]
    fn minimal_config_resolves_with_defaults() {
        let config = ok(MINIMAL);
        assert_eq!(config.model, Model::Cluster);
        assert_eq!(config.preset, "base");
        assert_eq!(
            config.solver,
            Solver {
                nt: 200,
                ntau: 200,
                tmax: 5.0,
                beta: 10.0,
                order: 5,
                threads: default_threads(),
            }
        );
        assert_eq!(config.output.dir, "out");
    }

    #[test]
    fn summary_lists_every_field() {
        let threads = default_threads();
        assert_eq!(
            ok(MINIMAL).to_string(),
            format!(
                "model = cluster\nprofile = base\nsolver.nt = 200\nsolver.ntau = 200\n\
                 solver.tmax = 5\nsolver.beta = 10\nsolver.order = 5\nsolver.threads = {threads}\n\
                 output.dir = out\n"
            )
        );
    }

    #[test]
    fn integer_literal_fills_a_float_field() {
        assert_eq!(
            ok(&MINIMAL.replace("tmax = 5.0", "tmax = 5")).solver.tmax,
            5.0
        );
    }

    #[test]
    fn every_subcommand_accepts_its_own_table() {
        for model in Model::ALL {
            let text = format!(
                "[{}]\n\n[solver]\nnt = 1\nntau = 1\ntmax = 1.0\nbeta = 1.0\norder = 1\n",
                model.name()
            );
            let root = parse(&text).unwrap();
            let config = resolve(&root, model, Preset::Default, &Overrides::default()).unwrap();
            assert_eq!(config.model, model);
            assert_eq!(Model::from_name(model.name()), Some(model));
        }
        assert_eq!(Model::from_name("nope"), None);
    }

    #[test]
    fn unknown_root_key_and_table() {
        let diags = errs(&format!("stray = 1\n[extra]\n{MINIMAL}"));
        assert_eq!(
            diags,
            vec![
                Diag::at("stray", 1, "unknown key"),
                Diag::at("extra", 2, "unknown table"),
            ]
        );
    }

    #[test]
    fn other_subcommand_table_is_rejected() {
        let diags = errs(&format!("[lattice]\n{MINIMAL}"));
        assert_eq!(
            diags,
            vec![Diag::at("lattice", 1, "unknown subcommand table")]
        );
    }

    #[test]
    fn missing_required_tables() {
        let diags = errs("[solver]\nnt = 1\n");
        assert_eq!(
            diags,
            vec![
                Diag::nowhere("solver.ntau", "missing required key"),
                Diag::nowhere("solver.tmax", "missing required key"),
                Diag::nowhere("solver.beta", "missing required key"),
                Diag::nowhere("solver.order", "missing required key"),
                Diag::nowhere("cluster", "missing required table"),
            ]
        );
    }

    #[test]
    fn missing_required_key_reports_the_full_path() {
        let diags = errs("[cluster]\n\n[solver]\nnt = 200\n");
        assert_eq!(
            diags[0],
            Diag::nowhere("solver.ntau", "missing required key")
        );
        assert_eq!(diags.len(), 4);
    }

    #[test]
    fn type_errors_report_path_and_line() {
        let diags = errs("[cluster]\n\n[solver]\nnt = 1.5\nntau = \"x\"\norder = true\n");
        assert_eq!(
            diags[0],
            Diag::at("solver.nt", 4, "expected integer, found float")
        );
        assert_eq!(
            diags[1],
            Diag::at("solver.ntau", 5, "expected integer, found string")
        );
        assert_eq!(
            diags[2],
            Diag::at("solver.order", 6, "expected integer, found boolean")
        );
    }

    #[test]
    fn range_errors() {
        // (solver body, path, message, line of the offending key)
        let cases = [
            (
                "nt = 0\nntau = 1\ntmax = 1.0\nbeta = 1.0\norder = 1\n",
                "solver.nt",
                "expected an integer >= 1, found 0",
                4,
            ),
            (
                "nt = 1\nntau = 0\ntmax = 1.0\nbeta = 1.0\norder = 1\n",
                "solver.ntau",
                "expected an integer >= 1, found 0",
                5,
            ),
            (
                "nt = 1\nntau = 1\ntmax = 0.0\nbeta = 1.0\norder = 1\n",
                "solver.tmax",
                "expected a float > 0, found 0",
                6,
            ),
            (
                "nt = 1\nntau = 1\ntmax = 1.0\nbeta = -1.0\norder = 1\n",
                "solver.beta",
                "expected a float > 0, found -1",
                7,
            ),
            (
                "nt = 1\nntau = 1\ntmax = 1.0\nbeta = 1.0\norder = 0\n",
                "solver.order",
                "expected an integer in 1..=5, found 0",
                8,
            ),
            (
                "nt = 1\nntau = 1\ntmax = 1.0\nbeta = 1.0\norder = 6\n",
                "solver.order",
                "expected an integer in 1..=5, found 6",
                8,
            ),
            (
                "nt = 1\nntau = 1\ntmax = 1.0\nbeta = 1.0\norder = 1\nthreads = 0\n",
                "solver.threads",
                "expected an integer >= 1, found 0",
                9,
            ),
        ];
        for (body, path, message, line) in cases {
            let text = format!("[cluster]\n\n[solver]\n{body}");
            assert_eq!(errs(&text), vec![Diag::at(path, line, message)], "{body}");
        }
    }

    #[test]
    fn unknown_keys_in_schema_tables() {
        let text = "[cluster]\nsites = 2\n\n[solver]\nnt = 1\nntau = 1\ntmax = 1.0\nbeta = 1.0\norder = 1\nextra = 1\n\n[output]\nfile = \"x\"\n";
        assert_eq!(
            errs(text),
            vec![
                Diag::at("cluster.sites", 2, "unknown key"),
                Diag::at("solver.extra", 10, "unknown key"),
                Diag::at("output.file", 13, "unknown key"),
            ]
        );
    }

    #[test]
    fn output_type_errors() {
        let text = format!("{}[output]\ndir = 3\n", MINIMAL);
        assert_eq!(
            errs(&text),
            vec![Diag::at("output.dir", 10, "expected string, found integer")]
        );
    }

    #[test]
    fn schema_tables_must_be_tables() {
        let diags = errs(&format!("output = 1\n{MINIMAL}"));
        assert_eq!(
            diags[0],
            Diag::at("output", 1, "expected a table, found integer")
        );
        let diags = errs("cluster = 1\n[solver]\n");
        assert_eq!(
            diags[0],
            Diag::at("cluster", 1, "expected a table, found integer")
        );
        let diags = errs("solver = 1\n[cluster]\n");
        assert_eq!(
            diags[0],
            Diag::at("solver", 1, "expected a table, found integer")
        );
    }

    // --- presets ---

    #[test]
    fn default_preset_is_quick_when_present() {
        let text = format!("{MINIMAL}[profile.quick]\n[profile.quick.solver]\nnt = 300\n");
        let config = ok(&text);
        assert_eq!(config.preset, "quick");
        assert_eq!(config.solver.nt, 300);
        assert_eq!(config.solver.ntau, 200);
    }

    #[test]
    fn default_without_quick_is_base() {
        assert_eq!(ok(MINIMAL).preset, "base");
        let text = format!("{MINIMAL}[profile.release]\n[profile.release.solver]\nnt = 7\n");
        let config = ok(&text);
        assert_eq!(config.preset, "base");
        assert_eq!(config.solver.nt, 200);
    }

    #[test]
    fn named_preset_is_applied() {
        let text = format!("{MINIMAL}[profile.release]\n[profile.release.solver]\nnt = 7\n");
        let config = with_named(&text, "release", &Overrides::default()).unwrap();
        assert_eq!(config.preset, "release");
        assert_eq!(config.solver.nt, 7);
    }

    #[test]
    fn named_preset_must_exist() {
        let diags = with_named(MINIMAL, "quick", &Overrides::default()).unwrap_err();
        assert_eq!(
            diags,
            vec![Diag::nowhere(
                "--profile",
                "preset `quick` is not defined in the configuration file"
            )]
        );
        let text = format!("{MINIMAL}[profile.quick]\n");
        let diags = with_named(&text, "release", &Overrides::default()).unwrap_err();
        assert_eq!(diags[0].path, "--profile");
    }

    #[test]
    fn preset_may_add_an_optional_key() {
        let text = format!(
            "{MINIMAL}[profile.quick]\n[profile.quick.solver]\nthreads = 3\n[profile.quick.output]\ndir = \"p\"\n"
        );
        let config = ok(&text);
        assert_eq!(config.solver.threads, 3);
        assert_eq!(config.output.dir, "p");
    }

    #[test]
    fn command_line_beats_preset_and_base() {
        let overrides = Overrides {
            threads: Some("4".to_string()),
            output_dir: Some("q".to_string()),
        };
        let with_preset = format!(
            "{MINIMAL}[profile.quick]\n[profile.quick.solver]\nthreads = 3\n[profile.quick.output]\ndir = \"p\"\n"
        );
        for text in [MINIMAL.to_string(), with_preset] {
            let config = resolve(
                &parse(&text).unwrap(),
                Model::Cluster,
                Preset::Default,
                &overrides,
            )
            .unwrap();
            assert_eq!(config.solver.threads, 4);
            assert_eq!(config.output.dir, "q");
        }
    }

    #[test]
    fn bad_command_line_threads() {
        for raw in ["0", "-1", "abc", "1.5", ""] {
            let overrides = Overrides {
                threads: Some(raw.to_string()),
                output_dir: None,
            };
            let diags = resolve(
                &parse(MINIMAL).unwrap(),
                Model::Cluster,
                Preset::Default,
                &overrides,
            )
            .unwrap_err();
            assert_eq!(
                diags,
                vec![Diag::nowhere(
                    "--threads",
                    format!("expected an integer >= 1, found `{raw}`")
                )],
                "{raw}"
            );
        }
    }

    #[test]
    fn unselected_preset_with_unknown_key_is_rejected() {
        let text = format!("{MINIMAL}[profile.release]\n[profile.release.solver]\nfoo = 1\n");
        assert_eq!(
            errs(&text),
            vec![Diag::at("profile.release.solver.foo", 11, "unknown key")]
        );
    }

    #[test]
    fn preset_range_and_type_checks() {
        let text = format!("{MINIMAL}[profile.quick]\n[profile.quick.solver]\norder = 9\n");
        assert_eq!(
            errs(&text),
            vec![Diag::at(
                "profile.quick.solver.order",
                11,
                "expected an integer in 1..=5, found 9"
            )]
        );
        let text = format!("{MINIMAL}[profile.quick.solver]\nnt = \"x\"\n");
        assert_eq!(
            errs(&text),
            vec![Diag::at(
                "profile.quick.solver.nt",
                10,
                "expected integer, found string"
            )]
        );
    }

    #[test]
    fn preset_may_omit_required_keys() {
        let text = format!("{MINIMAL}[profile.quick.solver]\nthreads = 2\n");
        assert_eq!(ok(&text).solver.threads, 2);
    }

    #[test]
    fn preset_rejects_other_subcommand_table_and_unknown_preset() {
        let text = format!("{MINIMAL}[profile.quick.lattice]\n[profile.other]\n");
        assert_eq!(
            errs(&text),
            vec![
                Diag::at("profile.quick.lattice", 9, "unknown subcommand table"),
                Diag::at("profile.other", 10, "unknown preset"),
            ]
        );
    }

    #[test]
    fn preset_may_carry_the_model_table() {
        let text = format!("{MINIMAL}[profile.quick.cluster]\n");
        assert_eq!(ok(&text).preset, "quick");
    }

    #[test]
    fn required_keys_must_be_in_the_base_file() {
        let text = "[cluster]\n[profile.quick]\n[profile.quick.solver]\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\norder = 5\n";
        let diags = errs(text);
        assert!(diags.contains(&Diag::nowhere("solver", "missing required table")));
    }

    #[test]
    fn profile_scalar_is_rejected() {
        let diags = errs(&format!("profile = 1\n{MINIMAL}"));
        assert_eq!(
            diags[0],
            Diag::at("profile", 1, "expected a table, found integer")
        );
        let diags = errs(&format!("profile.quick = 1\n{MINIMAL}"));
        assert_eq!(
            diags[0],
            Diag::at("profile.quick", 1, "expected a table, found integer")
        );
    }

    #[test]
    fn all_errors_are_collected_in_file_order() {
        let diags = errs("[cluster]\n\n[solver]\nnt = 0\nfoo = 1\n");
        let paths: Vec<&str> = diags.iter().map(|d| d.path.as_str()).collect();
        assert_eq!(
            paths,
            vec![
                "solver.nt",
                "solver.foo",
                "solver.ntau",
                "solver.tmax",
                "solver.beta",
                "solver.order",
            ]
        );
    }
}
