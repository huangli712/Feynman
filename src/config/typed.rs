//
// Project : QuYuan (曲院)
// File    : src/config/typed.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : typed configuration of PLAN.md appendix C.2: schema validation,
//           presets, command-line overrides and defaults
//

//! Typed configuration of PLAN.md appendix C.2: schema validation, presets,
//! command-line overrides and defaults (appendix C.3 and C.4).

use std::cmp::Ordering;
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::num::NonZeroUsize;

use std::thread::available_parallelism;

use kadanoffbaym::io::fmt_g17;

use crate::config::cluster::{ClusterSpec, Target};
use crate::config::holstein::HolsteinSpec;
use crate::config::lattice::LatticeSpec;
use crate::config::observables::{
    ObservableKind, Observables, OpticalSpec, Response, TwoParticleSpec,
};
use crate::config::value::{Diag, Entry, Table, Value};
use crate::greens::{MomentumGrid, QPointIdx};
use crate::model::{DriveShape, HolsteinError, MAX_SPIN_ORBITALS};
use crate::sigma::{AuxChannel, AuxQuantity, KPointHubbardHolstein};

use crate::config::cluster::{CLUSTER_APPROXIMATIONS, KANAMORI_APPROXIMATIONS};

use crate::config::holstein::{HOLSTEIN_APPROXIMATIONS, HUBBARD_HOLSTEIN_APPROXIMATIONS};

use crate::config::lattice::LATTICE_APPROXIMATIONS;

use crate::config::cluster::read_cluster;
use crate::config::holstein::read_holstein;
use crate::config::lattice::read_lattice;
use crate::config::merge::merge;
use crate::config::observables::read_observables;
use crate::config::value::join_path;

/// Which preset to apply.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Preset {
    /// No `--profile`: `quick` when the file defines it, otherwise the
    /// base configuration alone.
    Default,

    /// `--profile NAME`; the preset must exist in the file.
    Named(String),
}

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

/// Matsubara solver of the library, selected by `solver.method`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MatsubaraSolver {
    /// Preconditioned residual corrections, the library default.
    Fixpoint,

    /// Conjugate gradient.
    Cg,

    /// Frequency-domain solution.
    Fourier,
}

impl MatsubaraSolver {
    /// Every method, in the order of the configuration documentation.
    pub const ALL: [MatsubaraSolver; 3] = [
        MatsubaraSolver::Fixpoint,
        MatsubaraSolver::Cg,
        MatsubaraSolver::Fourier,
    ];

    /// Name of the method in the configuration file.
    pub fn name(self) -> &'static str {
        match self {
            MatsubaraSolver::Fixpoint => "fixpoint",
            MatsubaraSolver::Cg => "cg",
            MatsubaraSolver::Fourier => "fourier",
        }
    }

    /// Method with this name, if any.
    pub fn from_name(name: &str) -> Option<MatsubaraSolver> {
        MatsubaraSolver::ALL
            .into_iter()
            .find(|method| method.name() == name)
    }
}

/// Mode of the solve, selected by `solver.mode`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// The self-consistent loops of the driver (`solve_with_sigma`).
    SelfConsistent,

    /// One evaluation of the self-energy on the free propagator
    /// (`oneshot`).
    OneShot,
}

impl Mode {
    /// Every mode, in the order of the configuration documentation.
    pub const ALL: [Mode; 2] = [Mode::SelfConsistent, Mode::OneShot];

    /// Name of the mode in the configuration file.
    pub fn name(self) -> &'static str {
        match self {
            Mode::SelfConsistent => "self-consistent",
            Mode::OneShot => "one-shot",
        }
    }

    /// Mode with this name, if any.
    pub fn from_name(name: &str) -> Option<Mode> {
        Mode::ALL.into_iter().find(|mode| mode.name() == name)
    }
}

/// Effective `[solver]` values.
#[derive(Clone, Debug, PartialEq)]
pub struct Solver {
    /// Number of real-time steps, at least the solver order.
    pub nt: i64,

    /// Number of Matsubara intervals: even and at least `min_ntau()`.
    pub ntau: i64,

    /// Real-time extent, positive.
    pub tmax: f64,

    /// Inverse temperature, positive.
    pub beta: f64,

    /// Integrator order, 1 to 5.
    pub order: i64,

    /// Number of threads, at least 1; defaults to the available cores.
    pub threads: usize,

    /// Matsubara solver, `fixpoint` by default.
    pub method: MatsubaraSolver,

    /// Mode of the solve, `self-consistent` by default.
    pub mode: Mode,

    /// Base point of the one-shot mode (`solver.base`): `"free"`, the
    /// free propagator, or the name of an approximation of the model
    /// table, whose self-consistent solution is the base point.
    pub base: String,

    /// Convergence threshold of the Matsubara loop.
    pub mats_tol: f64,

    /// Maximal number of Matsubara iterations.
    pub mats_max_iter: i64,

    /// Linear mixing parameter of the Matsubara loop, in `(0, 1]`.
    pub mix: f64,

    /// Memory of the Anderson acceleration of the Matsubara loop, the
    /// number of stored iterations; `0` keeps the linear mixing alone.
    pub anderson: i64,

    /// Convergence threshold of the start-up block.
    pub start_tol: f64,

    /// Maximal number of start-up iterations.
    pub start_max_iter: i64,

    /// Convergence threshold of one propagation step.
    pub step_tol: f64,

    /// Maximal number of corrector iterations per step.
    pub step_max_iter: i64,

    /// Linear mixing parameter of the corrector loop, in `(0, 1]`; `1` is no mixing.
    pub step_mix: f64,

    /// Threshold of the nonlinear residual checked after every stage.
    pub residual_tol: f64,

    /// Stride of the residual check of the propagation: every
    /// `residual_stride`-th step from the first propagation step, no step
    /// with `0`. The Matsubara stage and the start-up block are always
    /// checked.
    pub residual_stride: i64,

    /// The number of stored iterations of the Anderson acceleration of
    /// the corrector loop of a propagation step (G11); `0` keeps the
    /// linear mixing of `step_mix` alone.
    pub step_anderson: i64,
}

impl Solver {
    /// Default Matsubara solver.
    pub const DEFAULT_METHOD: MatsubaraSolver = MatsubaraSolver::Fixpoint;

    /// Default of `mode`.
    /// Default of `mode`.
    pub const DEFAULT_MODE: Mode = Mode::SelfConsistent;

    /// Default of `base`.
    pub const DEFAULT_BASE: &'static str = "free";

    /// Default of the three convergence thresholds `mats_tol`, `start_tol`
    /// and `step_tol`.
    pub const DEFAULT_TOL: f64 = 1e-10;

    /// Default of `mats_max_iter`.
    pub const DEFAULT_MATS_MAX_ITER: i64 = 200;

    /// Default of `start_max_iter` and `step_max_iter`.
    pub const DEFAULT_MAX_ITER: i64 = 100;

    /// Default of `mix`.
    pub const DEFAULT_MIX: f64 = 0.5;

    /// Default of `anderson`.
    pub const DEFAULT_ANDERSON: i64 = 5;

    /// Default of `step_mix`: no mixing.
    pub const DEFAULT_STEP_MIX: f64 = 1.0;

    /// Default of `residual_tol`.
    pub const DEFAULT_RESIDUAL_TOL: f64 = 1e-8;

    /// Default of `residual_stride`.
    pub const DEFAULT_RESIDUAL_STRIDE: i64 = 1;

    /// Default of `step_anderson`.
    pub const DEFAULT_STEP_ANDERSON: i64 = 0;

    /// Smallest number of Matsubara intervals the grid accepts: even and
    /// at least both 4 (the Matsubara seed) and the solver order (the
    /// start-up and the time stepping).
    pub fn min_ntau(&self) -> i64 {
        (self.order.max(4) + 1) / 2 * 2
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

    method: Option<MatsubaraSolver>,

    mode: Option<Mode>,

    base: Option<String>,

    mats_tol: Option<f64>,

    mats_max_iter: Option<i64>,

    mix: Option<f64>,

    anderson: Option<i64>,

    start_tol: Option<f64>,

    start_max_iter: Option<i64>,

    step_tol: Option<f64>,

    step_max_iter: Option<i64>,

    step_mix: Option<f64>,

    residual_tol: Option<f64>,

    residual_stride: Option<i64>,

    step_anderson: Option<i64>,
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
            method: self.method.unwrap_or(Solver::DEFAULT_METHOD),
            mode: self.mode.unwrap_or(Solver::DEFAULT_MODE),
            base: self
                .base
                .unwrap_or_else(|| Solver::DEFAULT_BASE.to_string()),
            mats_tol: self.mats_tol.unwrap_or(Solver::DEFAULT_TOL),
            mats_max_iter: self.mats_max_iter.unwrap_or(Solver::DEFAULT_MATS_MAX_ITER),
            mix: self.mix.unwrap_or(Solver::DEFAULT_MIX),
            anderson: self.anderson.unwrap_or(Solver::DEFAULT_ANDERSON),
            start_tol: self.start_tol.unwrap_or(Solver::DEFAULT_TOL),
            start_max_iter: self.start_max_iter.unwrap_or(Solver::DEFAULT_MAX_ITER),
            step_tol: self.step_tol.unwrap_or(Solver::DEFAULT_TOL),
            step_max_iter: self.step_max_iter.unwrap_or(Solver::DEFAULT_MAX_ITER),
            step_mix: self.step_mix.unwrap_or(Solver::DEFAULT_STEP_MIX),
            residual_tol: self.residual_tol.unwrap_or(Solver::DEFAULT_RESIDUAL_TOL),
            residual_stride: self
                .residual_stride
                .unwrap_or(Solver::DEFAULT_RESIDUAL_STRIDE),
            step_anderson: self.step_anderson.unwrap_or(Solver::DEFAULT_STEP_ANDERSON),
        })
    }
}

/// One selected element of `[output]`: the element `(i, j)` of the spin
/// block `spin` of the k point `k`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ElementSpec {
    /// The k point.
    pub k: usize,

    /// The spin block.
    pub spin: usize,

    /// The row of the element.
    pub i: usize,

    /// The column of the element.
    pub j: usize,
}

/// Effective `[output]` values.
#[derive(Clone, Debug, PartialEq)]
pub struct Output {
    /// Output directory, `"out"` by default.
    pub dir: String,

    /// The k points whose Green's block is written in the text format of
    /// the library (`g_k{k}.txt`); none by default.
    pub blocks: Vec<usize>,

    /// The elements whose four components are written as tables
    /// (`g_k{k}_s{spin}_{i}{j}_{component}.txt`); none by default.
    pub elements: Vec<ElementSpec>,

    /// The k points whose self-energy block is written in the text
    /// format of the library (`sigma_k{k}_s{spin}.txt`); none by default.
    pub sigma_blocks: Vec<usize>,

    /// The elements of the self-energy whose four components are written
    /// as tables (`sigma_k{k}_s{spin}_{i}{j}_{component}.dat`); none by
    /// default.
    pub sigma_elements: Vec<ElementSpec>,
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

    /// The typed model table of the `cluster` and `kanamori` subcommands.
    pub cluster: Option<ClusterSpec>,

    /// The typed model table of the `lattice` subcommand.
    pub lattice: Option<LatticeSpec>,

    /// The chemical-potential shift, the phonon keys `g` and `omega`
    /// (`[holstein]` and `[hubbard-holstein]` only).
    pub holstein: Option<HolsteinSpec>,

    /// The typed `[observables]` table; nothing is enabled by default.
    pub observables: Observables,
}

impl Config {
    /// The name of the approximation of the model table (`hf` by default
    /// for the electron tables, `migdal` for `[holstein]` and `2b+migdal`
    /// for `[hubbard-holstein]`).
    pub fn approximation(&self) -> &str {
        self.cluster
            .as_ref()
            .map(|c| c.approximation.as_str())
            .or(self.lattice.as_ref().map(|l| l.approximation.as_str()))
            .or(self
                .holstein
                .as_ref()
                .map(|h| h.lattice.approximation.as_str()))
            .unwrap_or("hf")
    }
}

impl Display for Config {
    /// The summary printed by the binary (appendix C.6).
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        let s = &self.solver;
        writeln!(f, "model = {}", self.model.name())?;
        writeln!(f, "profile = {}", self.preset)?;
        writeln!(f, "approximation = {}", self.approximation())?;
        writeln!(f, "solver.nt = {}", s.nt)?;
        writeln!(f, "solver.ntau = {}", s.ntau)?;
        writeln!(f, "solver.tmax = {}", fmt_g17(s.tmax))?;
        writeln!(f, "solver.beta = {}", fmt_g17(s.beta))?;
        writeln!(f, "solver.order = {}", s.order)?;
        writeln!(f, "solver.threads = {}", s.threads)?;
        writeln!(f, "solver.mode = {}", s.mode.name())?;
        writeln!(f, "solver.base = {}", s.base)?;
        writeln!(f, "solver.method = {}", s.method.name())?;
        writeln!(f, "solver.mats_tol = {}", fmt_g17(s.mats_tol))?;
        writeln!(f, "solver.mats_max_iter = {}", s.mats_max_iter)?;
        writeln!(f, "solver.mix = {}", fmt_g17(s.mix))?;
        writeln!(f, "solver.anderson = {}", s.anderson)?;
        writeln!(f, "solver.start_tol = {}", fmt_g17(s.start_tol))?;
        writeln!(f, "solver.start_max_iter = {}", s.start_max_iter)?;
        writeln!(f, "solver.step_tol = {}", fmt_g17(s.step_tol))?;
        writeln!(f, "solver.step_max_iter = {}", s.step_max_iter)?;
        writeln!(f, "solver.step_mix = {}", fmt_g17(s.step_mix))?;
        writeln!(f, "solver.residual_tol = {}", fmt_g17(s.residual_tol))?;
        writeln!(f, "solver.residual_stride = {}", s.residual_stride)?;
        writeln!(f, "solver.step_anderson = {}", s.step_anderson)?;
        writeln!(f, "output.dir = {}", self.output.dir)?;
        self.observables.summary(f)
    }
}

/// Raw command-line overrides.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Overrides {
    /// `--threads N`, unparsed.
    pub threads: Option<String>,

    /// `--output-dir DIR`.
    pub output_dir: Option<String>,
}

/// Typed values read from one instance.
struct Instance {
    solver: Option<Solver>,

    output: Option<Output>,

    cluster: Option<ClusterSpec>,

    lattice: Option<LatticeSpec>,

    holstein: Option<HolsteinSpec>,

    observables: Option<Observables>,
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
    let Instance {
        solver,
        output,
        cluster,
        lattice,
        holstein,
        observables,
    } = instance;
    let (Some(mut solver), output, cluster, lattice, holstein, observables) =
        (solver, output, cluster, lattice, holstein, observables)
    else {
        return Err(diags);
    };
    if let Some(threads) = threads {
        solver.threads = threads;
    }
    check_grid(&solver, &merged, &mut diags);
    let mut output = output.unwrap_or(Output {
        dir: "out".to_string(),
        blocks: Vec::new(),
        elements: Vec::new(),
        sigma_blocks: Vec::new(),
        sigma_elements: Vec::new(),
    });
    if let Some(dir) = overrides.output_dir.clone() {
        output.dir = dir;
    }
    check_selection(
        &output,
        cluster.as_ref(),
        lattice.as_ref(),
        holstein.as_ref(),
        &merged,
        &mut diags,
    );
    check_approximation(
        model,
        cluster.as_ref(),
        lattice.as_ref(),
        holstein.as_ref(),
        &merged,
        &mut diags,
    );
    check_base(
        &solver,
        model,
        cluster.as_ref(),
        lattice.as_ref().or(holstein.as_ref().map(|h| &h.lattice)),
        &merged,
        &mut diags,
    );
    check_size(
        cluster.as_ref(),
        lattice.as_ref(),
        model,
        &merged,
        &mut diags,
    );
    check_field(cluster.as_ref(), &mut diags);
    check_drives(
        &solver,
        model,
        cluster.as_ref(),
        lattice.as_ref(),
        holstein.as_ref(),
        &merged,
        &mut diags,
    );
    let observables = observables.unwrap_or_default();
    check_observables(
        &observables,
        model,
        &solver,
        cluster.as_ref(),
        lattice.as_ref(),
        holstein.as_ref(),
        &merged,
        &mut diags,
    );
    if !diags.is_empty() {
        return Err(diags);
    }
    Ok(Config {
        model,
        preset: name,
        solver,
        output,
        cluster,
        lattice,
        holstein,
        observables,
    })
}

/// Checks the selected blocks and elements of `[output]` (`blocks`,
/// `elements`, `sigma_blocks`, `sigma_elements`) against the k points and
/// the block of the model: a cluster is one k point with one dense block
/// of the two spins, a lattice has `nk` k points and two spin blocks of
/// the size of the site-orbitals.
fn check_selection(
    output: &Output,
    cluster: Option<&ClusterSpec>,
    lattice: Option<&LatticeSpec>,
    holstein: Option<&HolsteinSpec>,
    root: &Table,
    diags: &mut Vec<Diag>,
) {
    let (nk, block, spins) = match lattice.or(holstein.map(|h| &h.lattice)) {
        Some(spec) => (spec.nk.iter().product(), spec.n_site_orbitals(), 2),
        None => (1, cluster.map_or(0, |c| 2 * c.n_site_orbitals()), 1),
    };
    let lines = |key: &str| {
        root.entry("output")
            .and_then(|e| e.value.as_table())
            .map(|t| t.line_of(key))
    };
    let report = |path: String, line: Option<usize>, msg: String, diags: &mut Vec<Diag>| {
        diags.push(match line {
            Some(line) => Diag::at(&path, line, msg),
            None => Diag::nowhere(&path, msg),
        });
    };
    for (name, list) in [
        ("blocks", &output.blocks),
        ("sigma_blocks", &output.sigma_blocks),
    ] {
        let line = lines(name);
        for (n, k) in list.iter().enumerate() {
            if *k >= nk {
                report(
                    format!("output.{name}.{n}"),
                    line,
                    format!("k point {k} out of range: the model has {nk} k point(s)"),
                    diags,
                );
            }
        }
    }
    for (name, list) in [
        ("elements", &output.elements),
        ("sigma_elements", &output.sigma_elements),
    ] {
        let line = lines(name);
        for (n, e) in list.iter().enumerate() {
            let path = format!("output.{name}.{n}");
            if e.k >= nk {
                report(
                    format!("{path}.k"),
                    line,
                    format!(
                        "k point {} out of range: the model has {nk} k point(s)",
                        e.k
                    ),
                    diags,
                );
            }
            if e.spin >= spins {
                report(
                    format!("{path}.spin"),
                    line,
                    format!(
                        "spin block {} out of range: the model has {spins} spin block(s)",
                        e.spin
                    ),
                    diags,
                );
            }
            for (key, index) in [("i", e.i), ("j", e.j)] {
                if index >= block {
                    report(
                        format!("{path}.{key}"),
                        line,
                        format!("index {index} out of range: the block has the size {block}"),
                        diags,
                    );
                }
            }
        }
    }
}

/// Checks the enabled observables against the model and the grid of the
/// merged configuration: the support of the model, the probe steps
/// (`window <= t <= nt - window`; the probe steps of the optical response
/// begin at the solver order), the k points and the site-orbitals. The
/// diagnostics point at the lines of the merged values.
#[allow(clippy::too_many_arguments)]
fn check_observables(
    observables: &Observables,
    model: Model,
    solver: &Solver,
    cluster: Option<&ClusterSpec>,
    lattice: Option<&LatticeSpec>,
    holstein: Option<&HolsteinSpec>,
    root: &Table,
    diags: &mut Vec<Diag>,
) {
    let (nk, site_orbitals) = match lattice.or(holstein.map(|h| &h.lattice)) {
        Some(spec) => (spec.nk.iter().product(), spec.n_site_orbitals()),
        None => (1, cluster.map_or(0, |c| c.n_site_orbitals())),
    };
    let table = root.entry("observables").and_then(|e| e.value.as_table());
    let line_of = |key: &str| table.map_or(0, |t| t.line_of(key));
    // the approximation of an electronic table, for its auxiliary blocks
    let approximation = cluster.map(|c| c.approximation.as_str()).or_else(|| {
        lattice
            .or(holstein.map(|h| &h.lattice))
            .map(|l| l.approximation.as_str())
    });
    let report = |path: String, line: usize, msg: String, diags: &mut Vec<Diag>| {
        diags.push(Diag::at(&path, line, msg));
    };
    for (n, spec) in observables.list.iter().enumerate() {
        let name = spec.kind.name();
        if !spec.kind.supports(model) {
            report(
                format!("observables.list.{n}"),
                line_of("list"),
                format!("not defined for the {} table", model.name()),
                diags,
            );
            continue;
        }
        // the total double occupancy of a lattice under the Kanamori
        // lists: its uniform Hubbard `U` is not defined and the channel of
        // the interaction energy is not resolved under the lists
        // (`docs/theory/channels.md`, section 4; V24 of the v5 plan)
        if model == Model::Lattice
            && spec.kind == ObservableKind::DoubleOccupancyTotal
            && lattice.is_some_and(LatticeSpec::has_kanamori)
        {
            report(
                format!("observables.list.{n}"),
                line_of("list"),
                "not available with the Kanamori lists of the lattice: the channel of the interaction energy is not resolved under them (docs/theory/channels.md, section 4)".to_string(),
                diags,
            );
            continue;
        }
        let sub_line = |key: &str| {
            table
                .and_then(|t| t.entry(name))
                .and_then(|e| e.value.as_table())
                .map_or(0, |s| s.line_of(key))
        };
        if matches!(model, Model::Cluster | Model::Kanamori) {
            // `k` selects the k points of a lattice-type model: a cluster
            // table has none (V20 of the v5 plan)
            if !spec.ks.is_empty() {
                report(
                    format!("observables.{name}.k"),
                    sub_line("k"),
                    "a cluster has no k points".to_string(),
                    diags,
                );
            }
        } else {
            for (i, &k) in spec.ks.iter().enumerate() {
                if k >= nk {
                    report(
                        format!("observables.{name}.k.{i}"),
                        sub_line("k"),
                        format!("k point {k} out of range: the model has {nk} k point(s)"),
                        diags,
                    );
                }
            }
        }
        for (i, &orb) in spec.orbs.iter().enumerate() {
            if orb >= site_orbitals {
                report(
                    format!("observables.{name}.orbs.{i}"),
                    sub_line("orbs"),
                    format!(
                        "site-orbital {orb} out of range: the model has {site_orbitals} site-orbital(s)"
                    ),
                    diags,
                );
            }
        }
        // the selection of the two-particle quantities and of the
        // equal-time correlations: the channels the approximation keeps
        // (V6e of the v4 plan, V20 of the v5 plan)
        for (selection, label) in [
            (&spec.two_particle, "two_particle"),
            (&spec.equal_time, "equal_time"),
        ] {
            let Some(tp) = selection else {
                continue;
            };
            let name = approximation.unwrap_or_default();
            match auxiliary_channels(model, approximation) {
                None => report(
                    format!("observables.list.{n}"),
                    line_of("list"),
                    format!("not defined for the approximation `{name}`"),
                    diags,
                ),
                Some(kept) => {
                    check_two_particle(tp, label, model, name, kept, nk, &sub_line, &report, diags)
                }
            }
        }
        // the axes of the optical conductivity against the model (V11 of
        // the v4 plan)
        if let Some(o) = &spec.optical {
            let has_axis = table
                .and_then(|t| t.entry(name))
                .and_then(|e| e.value.as_table())
                .is_some_and(|s| s.entry("axis").is_some());
            check_optical(
                o,
                model,
                has_axis,
                cluster,
                lattice.or(holstein.map(|h| &h.lattice)),
                &sub_line,
                diags,
            );
        }
        // the level of the optical response against the solver (V14 of
        // the v4 plan)
        if let Some(o) = &spec.optical {
            let has_eps = table
                .and_then(|t| t.entry(name))
                .and_then(|e| e.value.as_table())
                .is_some_and(|s| s.entry("eps").is_some());
            check_response(o, solver, name, has_eps, &sub_line, diags);
        }
        // the Pade spectrum has no probe step and no window: its values
        // were checked when the sub-table was read
        let Some(w) = &spec.wigner else {
            continue;
        };
        // the segment integral of the optical response starts up on the
        // solver order: its probe steps begin there; a probe step of the
        // conserving response keeps its sources out of the start-up block
        let conserving = spec
            .optical
            .as_ref()
            .is_some_and(|o| o.response == Response::Conserving);
        let lo = if spec.kind == ObservableKind::OpticalConductivity && conserving {
            w.window as i64 + solver.order + 1
        } else if spec.kind == ObservableKind::OpticalConductivity {
            w.window.max(solver.order as usize) as i64
        } else {
            w.window as i64
        };
        let hi = solver.nt - w.window as i64;
        for (i, &t) in w.t.iter().enumerate() {
            if !(lo..=hi).contains(&t) {
                report(
                    format!("observables.{name}.t.{i}"),
                    sub_line("t"),
                    format!("expected an integer in {lo}..={hi}, found {t}"),
                    diags,
                );
            }
        }
    }
}

/// The diagnostics of the axes of `optical_conductivity` out of range:
/// `dim` is the number of the allowed axes and `what` names them.
fn report_axes(
    optical: &OpticalSpec,
    dim: usize,
    what: &str,
    line_of: &impl Fn(&str) -> usize,
    diags: &mut Vec<Diag>,
) {
    let name = ObservableKind::OpticalConductivity.name();
    for (i, &x) in optical.axes.iter().enumerate() {
        if x >= dim {
            let path = if optical.axes.len() == 1 {
                format!("observables.{name}.axis")
            } else {
                format!("observables.{name}.axis.{i}")
            };
            diags.push(Diag::at(
                &path,
                line_of("axis"),
                format!("expected an integer in 0..={}, found {x}: {what}", dim - 1),
            ));
        }
    }
}

/// Checks the keys of `optical_conductivity` against the model (V11 of
/// the v4 plan): the axes stay below the dimension of a lattice-type
/// model; on a cluster or a Kanamori table the key `axis` is required,
/// every hopping carries its key vector `r`, and the axes stay below the
/// number of Cartesian components of the key vectors (a cluster without
/// hoppings has no current and takes any axis).
fn check_optical(
    optical: &OpticalSpec,
    model: Model,
    has_axis: bool,
    cluster: Option<&ClusterSpec>,
    lattice: Option<&LatticeSpec>,
    line_of: &impl Fn(&str) -> usize,
    diags: &mut Vec<Diag>,
) {
    let name = ObservableKind::OpticalConductivity.name();
    if let Some(spec) = lattice {
        let dim = spec.nk.len();
        report_axes(
            optical,
            dim,
            &format!("the lattice has {dim} dimension(s)"),
            line_of,
            diags,
        );
        return;
    }
    let Some(c) = cluster else {
        return;
    };
    if !has_axis {
        diags.push(Diag::nowhere(
            &format!("observables.{name}.axis"),
            "missing required key",
        ));
    }
    if c.hopping.is_empty() {
        return;
    }
    let dim = c
        .hopping_r
        .iter()
        .find(|r| !r.is_empty())
        .map_or(0, Vec::len);
    for k in 0..c.hopping.len() {
        if c.hopping_r.get(k).is_none_or(|r| r.is_empty()) {
            diags.push(Diag::nowhere(
                &format!("{}.hopping.{k}", model.name()),
                format!("the observable `{name}` needs the key vector `r` of the hopping"),
            ));
        }
    }
    if dim > 0 {
        report_axes(
            optical,
            dim,
            &format!("the key vectors of the hoppings have {dim} Cartesian component(s)"),
            line_of,
            diags,
        );
    }
}

/// Checks the level of the optical response against the solver (V14 of
/// the v4 plan): the conserving response is defined in the
/// self-consistent mode alone and takes no Drude estimate (the estimate
/// needs the response over the whole history), and the amplitude `eps`
/// belongs to the conserving level alone; `has_eps` tells whether the key
/// is given.
fn check_response(
    optical: &OpticalSpec,
    solver: &Solver,
    name: &str,
    has_eps: bool,
    line_of: &impl Fn(&str) -> usize,
    diags: &mut Vec<Diag>,
) {
    let conserving = optical.response == Response::Conserving;
    if conserving && solver.mode != Mode::SelfConsistent {
        diags.push(Diag::at(
            &format!("observables.{name}.response"),
            line_of("response"),
            "the conserving response is defined in the self-consistent mode alone (solver.mode = \"self-consistent\")".to_string(),
        ));
    }
    if conserving && optical.drude {
        diags.push(Diag::at(
            &format!("observables.{name}.drude"),
            line_of("drude"),
            "the Drude estimate needs the response over the whole history and is not defined at the conserving level".to_string(),
        ));
    }
    if !conserving && has_eps {
        diags.push(Diag::at(
            &format!("observables.{name}.eps"),
            line_of("eps"),
            "the key is defined for `response = \"conserving\"` alone".to_string(),
        ));
    }
}
/// Checks the approximation of the model table against the interaction it
/// is defined for, on the merged configuration. The approximations that
/// take the on-site `U` alone (the momentum-space TOA and FLEX; the
/// cluster FLEX and TOA; the cross diagram of Hubbard-Holstein) reject a
/// non-local `V` bond, as their constructors do: the criterion is the one
/// of `has_v`, the list of bonds after the merge is not empty, a bond of
/// value zero included. The momentum-space second Born, TPP and TPH take
/// the bonds (`docs/theory/kpoint_ladder.md`, section 6); TPP and TPH
/// reject a bond between a site-orbital and itself whose cell vector and
/// its reverse join the same two cells (`2 r = 0`, the nearest-neighbour
/// bond of a ring of two sites has no pair basis), on the line of `v`.
/// Migdal ignores
/// the on-site `U` and the bonds `V` of `[holstein]`. The other
/// diagnostics point at the lines of the `u` and `v` keys of the merged
/// table.
/// The density channel of a cluster or of a Kanamori vertex.
const CLUSTER_GW: [AuxChannel; 1] = [AuxChannel::Gw];

/// The particle-particle ladder of a cluster or of a lattice.
const PP: [AuxChannel; 1] = [AuxChannel::Pair];

/// The particle-hole ladder of a cluster or of a lattice.
const PH: [AuxChannel; 1] = [AuxChannel::Hole];

/// The two ladders of TOA.
const LADDERS: [AuxChannel; 2] = [AuxChannel::Pair, AuxChannel::Hole];

/// The channels of FLEX on a cluster or on a Kanamori vertex.
const CLUSTER_FLEX: [AuxChannel; 3] = [AuxChannel::Gw, AuxChannel::Pair, AuxChannel::Hole];

/// The channels of GW on a lattice: the spin-summed and the spin-difference susceptibility, the synthesized screened interaction.
const LATTICE_GW: [AuxChannel; 3] = [AuxChannel::Charge, AuxChannel::Spin, AuxChannel::Gw];

/// The channels of FLEX on a lattice.
const LATTICE_FLEX: [AuxChannel; 5] = [
    AuxChannel::Charge,
    AuxChannel::Spin,
    AuxChannel::Gw,
    AuxChannel::Pair,
    AuxChannel::Hole,
];

/// The channels of the auxiliary two-time blocks the approximation
/// keeps on the model (`SelfEnergy::auxiliaries`): `None` when it keeps
/// none (the Hartree-Fock and the second Born approximations), empty for
/// the phonon polarization of the phonon tables, which has no channel
/// (alone on `[holstein]` and under the second Born names of
/// `[hubbard-holstein]`); under the names of GW and the ladders of
/// `[hubbard-holstein]` the channels of the electronic part, with the
/// phonon polarization besides (V25b of the v5 plan).
fn auxiliary_channels(model: Model, approximation: Option<&str>) -> Option<&'static [AuxChannel]> {
    match model {
        Model::Cluster | Model::Kanamori => match approximation {
            Some("gw") => Some(&CLUSTER_GW),
            Some("tpp") => Some(&PP),
            Some("tph") => Some(&PH),
            Some("tph-full") => Some(&PH),
            Some("flex") => Some(&CLUSTER_FLEX),
            Some("toa") => Some(&LADDERS),
            _ => None,
        },
        Model::Lattice => match approximation {
            Some("gw") => Some(&LATTICE_GW),
            Some("tpp") => Some(&PP),
            Some("tph") => Some(&PH),
            Some("flex") => Some(&LATTICE_FLEX),
            Some("toa") => Some(&LADDERS),
            _ => None,
        },
        Model::Holstein => Some(&[]),
        Model::HubbardHolstein => match approximation {
            // the channels of the electronic part, those of `[lattice]`
            Some("gw+migdal" | "gw+migdal+cross") => Some(&LATTICE_GW),
            Some("tpp+migdal" | "tpp+migdal+cross") => Some(&PP),
            Some("tph+migdal" | "tph+migdal+cross") => Some(&PH),
            // the second Born names: the phonon polarization alone
            _ => Some(&[]),
        },
    }
}

/// Checks the selection of `two_particle` (V6e of the v4 plan) and of
/// `equal_time` (V20 of the v5 plan: the observable `label`, whose
/// quantity is `chi` alone): the
/// approximation `name` must keep the selected channels (`kept`), an
/// electronic table needs the channel, the phonon polarization (a selection
/// without a channel) has neither a screened part, a channel nor elements,
/// a cluster has no q points and the q points are in range. On
/// `[hubbard-holstein]` a selection with a channel takes the two-particle
/// blocks of the electronic part under the rules of `[lattice]` (V25b of
/// the v5 plan).
#[allow(clippy::too_many_arguments)]
fn check_two_particle(
    tp: &TwoParticleSpec,
    label: &str,
    model: Model,
    name: &str,
    kept: &[AuxChannel],
    nk: usize,
    line_of: &impl Fn(&str) -> usize,
    report: &impl Fn(String, usize, String, &mut Vec<Diag>),
    diags: &mut Vec<Diag>,
) {
    let phonons = matches!(model, Model::Holstein | Model::HubbardHolstein);
    // the phonon polarization of a phonon table: the selection without a
    // channel; with a channel the blocks of the electronic part (V25b)
    let polarization = phonons && tp.channels.is_empty();
    for (i, quantity) in tp.quantities.iter().enumerate() {
        if polarization && *quantity != AuxQuantity::Chi {
            report(
                format!("observables.{label}.quantity.{i}"),
                line_of("quantity"),
                "`screened` is not defined for the phonon polarization".to_string(),
                diags,
            );
        } else if label == "equal_time" && *quantity != AuxQuantity::Chi {
            report(
                format!("observables.{label}.quantity.{i}"),
                line_of("quantity"),
                "`equal_time` writes `chi` alone: `screened` is not a correlation function"
                    .to_string(),
                diags,
            );
        }
    }
    if polarization {
        if !tp.elements.is_empty() {
            report(
                format!("observables.{label}.elements"),
                line_of("elements"),
                "a phonon mode is a scalar, its element (0, 0) alone".to_string(),
                diags,
            );
        }
    } else if tp.channels.is_empty() {
        diags.push(Diag::nowhere(
            &format!("observables.{label}.channel"),
            "missing required key",
        ));
    } else if model == Model::Holstein {
        // `[holstein]` keeps the phonon polarization alone under its name
        report(
            format!("observables.{label}.channel"),
            line_of("channel"),
            "the phonon polarization has no channel".to_string(),
            diags,
        );
    }
    for (i, channel) in tp.channels.iter().enumerate() {
        // `[holstein]` is reported above, on the key without its index
        if model != Model::Holstein && !kept.contains(channel) {
            report(
                format!("observables.{label}.channel.{i}"),
                line_of("channel"),
                format!(
                    "the `{name}` approximation of the {} table keeps no `{}` channel",
                    model.name(),
                    channel.name()
                ),
                diags,
            );
        }
    }
    // a lattice keeps `gw` for the screened interaction alone: `chi`
    // needs one of the two susceptibilities in the selection
    let density = tp
        .channels
        .iter()
        .any(|c| matches!(c, AuxChannel::Charge | AuxChannel::Spin));
    // the rule holds for the electronic part of `[hubbard-holstein]` too (V25b)
    if matches!(model, Model::Lattice | Model::HubbardHolstein)
        && kept.contains(&AuxChannel::Gw)
        && tp.quantities.contains(&AuxQuantity::Chi)
        && !density
        && let Some(i) = tp.channels.iter().position(|c| *c == AuxChannel::Gw)
    {
        report(
            format!("observables.{label}.channel.{i}"),
            line_of("channel"),
            "`chi` of a lattice has the channels `charge` and `spin` alone; `gw` selects the screened interaction".to_string(),
            diags,
        );
    }
    if matches!(model, Model::Cluster | Model::Kanamori) && !tp.qs.is_empty() {
        report(
            format!("observables.{label}.q"),
            line_of("q"),
            "a cluster has no q points".to_string(),
            diags,
        );
    }
    for (i, &q) in tp.qs.iter().enumerate() {
        if q >= nk {
            report(
                format!("observables.{label}.q.{i}"),
                line_of("q"),
                format!("q point {q} out of range: the model has {nk} q point(s)"),
                diags,
            );
        }
    }
}

/// Reports the model combinations the approximation `name` cannot run.
/// The constructors of the approximations panic on them, so the
/// configuration layer reports them first: for the `approximation` key of
/// the model table and for the base point of the one-shot mode
/// (`solver.base`). `report` receives the key of the table the message
/// belongs to and the message.
fn check_electronic(
    name: &str,
    cluster: Option<&ClusterSpec>,
    lattice: Option<&LatticeSpec>,
    report: &mut dyn FnMut(&str, String),
) {
    // the `V` bonds of a lattice table after the merge
    let has_v = |spec: &LatticeSpec| {
        spec.lattice()
            .map_or(!spec.v.is_empty(), |lattice| lattice.has_v())
    };
    // the Kanamori lists of a lattice table after the merge, a non-zero
    // list or a listed pair (`Lattice::has_kanamori`)
    let has_kanamori = |spec: &LatticeSpec| spec.has_kanamori();
    if let Some(spec) = lattice
        && ["toa", "flex"].contains(&name)
        && has_kanamori(spec)
    {
        report(
            "up",
            format!(
                "approximation \"{name}\" takes the on-site U alone: the lattice has Kanamori lists (hf, gw, 2b, tpp and tph take them)"
            ),
        );
    }
    // the lists take no non-local bond: the vertex of the cell is the
    // on-site Kanamori vertex (`docs/theory/kpoint-kanamori.md`, section 1)
    if let Some(spec) = lattice
        && !spec.v.is_empty()
        && has_kanamori(spec)
    {
        report(
            "v",
            "the Kanamori lists of the lattice take no non-local V bond: the vertex of the cell is the on-site Kanamori vertex".to_string(),
        );
    }
    if let Some(spec) = lattice
        && ["toa", "flex"].contains(&name)
        && has_v(spec)
    {
        report(
            "v",
            format!(
                "approximation \"{name}\" takes the on-site U alone: the lattice has a non-local V term (hf, gw, 2b, tpp and tph take it)"
            ),
        );
    }
    // the ladders of a lattice take no bond between a site-orbital and
    // itself whose cell vector and its reverse join the same two cells (the
    // nearest-neighbour bond of a ring of two sites): its two oriented
    // instances are the same pair, which the pair basis would count twice
    if let Some(spec) = lattice
        && ["tpp", "tph"].contains(&name)
        && spec.lattice().is_ok_and(|lattice| {
            let grid = lattice.grid();
            lattice.bonds().iter().any(|term| {
                let back: Vec<i64> = term.r.iter().map(|x| -x).collect();
                term.a == term.b && grid.multi(grid.index(&term.r)) == grid.multi(grid.index(&back))
            })
        })
    {
        report(
            "v",
            format!(
                "approximation \"{name}\" takes no bond between a site-orbital and itself whose cell vector and its reverse join the same two cells: the ring of two sites has no pair basis (hf, gw and 2b take it)"
            ),
        );
    }
    if let Some(spec) = cluster
        && ["flex", "toa"].contains(&name)
        && !spec.v.is_empty()
    {
        report(
            "v",
            format!(
                "approximation \"{name}\" takes the on-site U alone: the cluster has a non-local V bond (hf, 2b, gw, tpp and tph take it; on `[kanamori]` also `tph-full`)"
            ),
        );
    }
}

#[allow(clippy::too_many_arguments)]
fn check_approximation(
    model: Model,
    cluster: Option<&ClusterSpec>,
    lattice: Option<&LatticeSpec>,
    holstein: Option<&HolsteinSpec>,
    root: &Table,
    diags: &mut Vec<Diag>,
) {
    let table = root.entry(model.name()).and_then(|e| e.value.as_table());
    let report = |key: &str, msg: String, diags: &mut Vec<Diag>| {
        let path = join_path(model.name(), key);
        let line = table.map_or(0, |t| t.line_of(key));
        if line == 0 {
            diags.push(Diag::nowhere(&path, msg));
        } else {
            diags.push(Diag::at(&path, line, msg));
        }
    };
    // the combinations of the approximation of the table, on the keys of
    // the table
    let name = cluster
        .map(|spec| spec.approximation.as_str())
        .or(lattice.map(|spec| spec.approximation.as_str()))
        .or(holstein.map(|spec| spec.lattice.approximation.as_str()));
    // a name of the combination of the phonon table stands for its
    // electronic approximation on the lattice of the table: the checks of
    // the electronic approximation run on that lattice (V25 of the v5 plan)
    let (name, lattice) = match (name, holstein) {
        (Some(name), Some(spec))
            if lattice.is_none() && KPointHubbardHolstein::parts(name).is_some() =>
        {
            let electronic = KPointHubbardHolstein::parts(name).map_or(name, |(x, _)| x);
            (Some(electronic), Some(&spec.lattice))
        }
        _ => (name, lattice),
    };
    if let Some(name) = name {
        check_electronic(name, cluster, lattice, &mut |key, msg| {
            report(key, msg, diags)
        });
    }
    let Some(spec) = holstein else {
        return;
    };
    // the phonon tables take a density-density lattice: the vertex of a
    // cell with the Kanamori lists is not built there (V24 of the v5 plan)
    if spec.lattice.has_kanamori() {
        report(
            "up",
            "the phonon tables take no Kanamori lists: the lattice table takes them (hf, 2b, gw, tpp and tph)".to_string(),
            diags,
        );
    }
    // a coupling is non-zero when its base value or the value after its drive is
    let driven = |base: f64, target: Target| {
        base != 0.0
            || spec
                .lattice
                .drives
                .iter()
                .any(|d| d.target == target && d.v1 != 0.0)
    };
    // the driven frequencies: positive after the drive, and the same at
    // `q` and `-q` (`X_q = b_q + b^dag_{-q}`); the constructor of the model
    // enforces both
    let frequencies = spec.frequencies();
    if let Some((q, w)) = frequencies
        .iter()
        .enumerate()
        .find(|(_, w)| w.v1.partial_cmp(&0.0) != Some(Ordering::Greater))
    {
        report(
            "omega",
            HolsteinError::FrequencyNotPositive { q, omega: w.v1 }.to_string(),
            diags,
        );
    }
    let grid = MomentumGrid::new(spec.lattice.nk.clone());
    for (q, w) in frequencies.iter().enumerate() {
        let minus_q = grid.opposite(QPointIdx(q)).0;
        if w != &frequencies[minus_q] {
            report(
                "omega",
                HolsteinError::FrequencyPair { q, minus_q }.to_string(),
                diags,
            );
        }
    }
    // the exchange term and the ring of the cross diagram take a bond of a
    // site-orbital to itself alone (V21b of the v5 plan): every name of the
    // table with the cross diagram (V25 of the v5 plan)
    if model == Model::HubbardHolstein
        && let Some((electronic, true)) = KPointHubbardHolstein::parts(&spec.lattice.approximation)
        && let Some(term) = spec.lattice.v.iter().find(|term| term.a != term.b)
    {
        let name = &spec.lattice.approximation;
        report(
            "v",
            format!(
                "approximation \"{name}\" takes a bond of a site-orbital to itself alone: the bond of the site-orbitals {} and {} joins two site-orbitals ({electronic}+migdal takes it)",
                term.a, term.b
            ),
            diags,
        );
    }
    if model == Model::Holstein {
        if (0..spec.lattice.u.len()).any(|i| driven(spec.lattice.u[i], Target::U(i))) {
            report(
                "u",
                "approximation \"migdal\" ignores the on-site U: the key u has no effect (the hubbard-holstein subcommand takes it)".to_string(),
                diags,
            );
        }
        if (0..spec.lattice.v.len()).any(|k| driven(spec.lattice.v[k].value, Target::V(k))) {
            report(
                "v",
                "approximation \"migdal\" ignores the non-local bonds: the key v has no effect"
                    .to_string(),
                diags,
            );
        }
    }
}

/// Validates `solver.base` on the merged tree `root` (V7 of the v4 plan):
/// the key is allowed in the one-shot mode alone; its value is `"free"`
/// or the name of an approximation of the model table, one the run layer
/// can schedule (the combinations of [`check_electronic`], on which the
/// constructors would panic). Every diagnostic names `solver.base` and
/// the line of the key.
fn check_base(
    solver: &Solver,
    model: Model,
    cluster: Option<&ClusterSpec>,
    lattice: Option<&LatticeSpec>,
    root: &Table,
    diags: &mut Vec<Diag>,
) {
    let path = "solver.base";
    let line = root
        .entry("solver")
        .and_then(|e| e.value.as_table())
        .map_or(0, |t| t.line_of("base"));
    if line == 0 {
        return;
    }
    let report = |msg: String, diags: &mut Vec<Diag>| diags.push(Diag::at(path, line, msg));
    if solver.mode != Mode::OneShot {
        report(
            "the base point is selected in the one-shot mode alone (solver.mode = \"one-shot\")"
                .to_string(),
            diags,
        );
        return;
    }
    if solver.base == Solver::DEFAULT_BASE {
        return;
    }
    let names: &[&str] = match model {
        Model::Cluster => CLUSTER_APPROXIMATIONS,
        Model::Kanamori => KANAMORI_APPROXIMATIONS,
        Model::Lattice => LATTICE_APPROXIMATIONS,
        Model::Holstein => HOLSTEIN_APPROXIMATIONS,
        Model::HubbardHolstein => HUBBARD_HOLSTEIN_APPROXIMATIONS,
    };
    if !names.contains(&solver.base.as_str()) {
        report(
            format!(
                "expected \"{}\" or one of {}, found \"{}\"",
                Solver::DEFAULT_BASE,
                names.join(", "),
                solver.base
            ),
            diags,
        );
        return;
    }
    // a name of the combination of the phonon table stands for its
    // electronic approximation (V25 of the v5 plan)
    let electronic =
        KPointHubbardHolstein::parts(&solver.base).map_or(solver.base.as_str(), |(x, _)| x);
    check_electronic(electronic, cluster, lattice, &mut |_, msg| {
        report(msg, diags)
    });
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
        cluster: None,
        lattice: None,
        holstein: None,
        observables: None,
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
                instance.output = read_output(output, &path, diags);
            }
            ("observables", Some(table)) => {
                instance.observables = read_observables(table, &path, diags);
            }
            (_, Some(table)) if name == model.name() => {
                match model {
                    Model::Cluster | Model::Kanamori => {
                        instance.cluster =
                            read_cluster(table, &path, required, model == Model::Kanamori, diags);
                    }
                    Model::Lattice => {
                        instance.lattice = read_lattice(
                            table,
                            &path,
                            required,
                            false,
                            LATTICE_APPROXIMATIONS,
                            diags,
                        );
                    }
                    Model::Holstein => {
                        instance.holstein =
                            read_holstein(table, &path, required, HOLSTEIN_APPROXIMATIONS, diags);
                    }
                    Model::HubbardHolstein => {
                        instance.holstein = read_holstein(
                            table,
                            &path,
                            required,
                            HUBBARD_HOLSTEIN_APPROXIMATIONS,
                            diags,
                        );
                    }
                }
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
    matches!(name, "solver" | "output" | "observables") || name == model.name()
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
            "method" => partial.method = method_value(entry, &key_path, diags),
            "mode" => partial.mode = mode_value(entry, &key_path, diags),
            "base" => partial.base = string_value(entry, &key_path, diags),
            "mats_tol" => partial.mats_tol = positive_float(entry, &key_path, diags),
            "mats_max_iter" => partial.mats_max_iter = integer_at_least(entry, &key_path, 1, diags),
            "mix" => partial.mix = unit_fraction(entry, &key_path, diags),
            "anderson" => partial.anderson = integer_at_least(entry, &key_path, 0, diags),
            "start_tol" => partial.start_tol = positive_float(entry, &key_path, diags),
            "start_max_iter" => {
                partial.start_max_iter = integer_at_least(entry, &key_path, 1, diags)
            }
            "step_tol" => partial.step_tol = positive_float(entry, &key_path, diags),
            "step_max_iter" => partial.step_max_iter = integer_at_least(entry, &key_path, 1, diags),
            "step_mix" => partial.step_mix = unit_fraction(entry, &key_path, diags),
            "residual_tol" => partial.residual_tol = positive_float(entry, &key_path, diags),
            "residual_stride" => {
                partial.residual_stride = integer_at_least(entry, &key_path, 0, diags)
            }
            "step_anderson" => partial.step_anderson = integer_at_least(entry, &key_path, 0, diags),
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

/// Reads `[output]`: the directory (`"out"` by default), the k points
/// `blocks` whose Green's block is written in the text format of the
/// library, and the elements `elements = [{ k, spin, i, j }]` whose four
/// components are written as tables; `sigma_blocks` and `sigma_elements`
/// select the same files of the self-energy. `None` when a list is
/// invalid.
fn read_output(table: &Table, path: &str, diags: &mut Vec<Diag>) -> Option<Output> {
    let mut output = Output {
        dir: "out".to_string(),
        blocks: Vec::new(),
        elements: Vec::new(),
        sigma_blocks: Vec::new(),
        sigma_elements: Vec::new(),
    };
    let mut ok = true;
    for entry in &table.entries {
        let key_path = join_path(path, &entry.key);
        match entry.key.as_str() {
            "dir" => match &entry.value {
                Value::String(s) => output.dir = s.clone(),
                other => diags.push(Diag::at(
                    &key_path,
                    entry.line,
                    format!("expected string, found {}", other.type_name()),
                )),
            },
            "blocks" => match index_array(entry, &key_path, diags) {
                Some(list) => output.blocks = list,
                None => ok = false,
            },
            "elements" => match element_array(entry, &key_path, diags) {
                Some(list) => output.elements = list,
                None => ok = false,
            },
            "sigma_blocks" => match index_array(entry, &key_path, diags) {
                Some(list) => output.sigma_blocks = list,
                None => ok = false,
            },
            "sigma_elements" => match element_array(entry, &key_path, diags) {
                Some(list) => output.sigma_elements = list,
                None => ok = false,
            },
            _ => diags.push(Diag::at(&key_path, entry.line, "unknown key")),
        }
    }
    ok.then_some(output)
}

/// An array of indices, integers of at least zero; `None` when not an
/// array or an element is invalid.
fn index_array(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<usize>> {
    let Value::Array(items) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected array, found {}", entry.value.type_name()),
        ));
        return None;
    };
    let mut out = Vec::with_capacity(items.len());
    let mut ok = true;
    for (k, item) in items.iter().enumerate() {
        match item {
            Value::Integer(n) if *n >= 0 => out.push(*n as usize),
            Value::Integer(n) => {
                diags.push(Diag::nowhere(
                    &join_path(path, &k.to_string()),
                    format!("expected an integer >= 0, found {n}"),
                ));
                ok = false;
            }
            other => {
                diags.push(Diag::nowhere(
                    &join_path(path, &k.to_string()),
                    format!("expected integer, found {}", other.type_name()),
                ));
                ok = false;
            }
        }
    }
    ok.then_some(out)
}

/// An array of inline tables `{ k, spin, i, j }` of indices; `None` when
/// not an array or an element is invalid.
fn element_array(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Vec<ElementSpec>> {
    let Value::Array(items) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected array, found {}", entry.value.type_name()),
        ));
        return None;
    };
    let mut out = Vec::with_capacity(items.len());
    let mut ok = true;
    for (k, item) in items.iter().enumerate() {
        let item_path = join_path(path, &k.to_string());
        let Value::Table(table) = item else {
            diags.push(Diag::nowhere(
                &item_path,
                format!(
                    "expected an inline table {{ k, spin, i, j }}, found {}",
                    item.type_name()
                ),
            ));
            ok = false;
            continue;
        };
        for sub in &table.entries {
            if !["k", "spin", "i", "j"].contains(&sub.key.as_str()) {
                diags.push(Diag::nowhere(
                    &join_path(&item_path, &sub.key),
                    "unknown key",
                ));
                ok = false;
            }
        }
        let mut index = |key: &str| -> Option<usize> {
            let sub_path = join_path(&item_path, key);
            match table.entry(key) {
                Some(sub) => match sub.value {
                    Value::Integer(n) if n >= 0 => Some(n as usize),
                    Value::Integer(n) => {
                        diags.push(Diag::nowhere(
                            &sub_path,
                            format!("expected an integer >= 0, found {n}"),
                        ));
                        None
                    }
                    ref other => {
                        diags.push(Diag::nowhere(
                            &sub_path,
                            format!("expected integer, found {}", other.type_name()),
                        ));
                        None
                    }
                },
                None => {
                    diags.push(Diag::nowhere(&sub_path, "missing required key"));
                    None
                }
            }
        };
        match (index("k"), index("spin"), index("i"), index("j")) {
            (Some(k), Some(spin), Some(i), Some(j)) => out.push(ElementSpec { k, spin, i, j }),
            _ => ok = false,
        }
    }
    ok.then_some(out)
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
    let x = float_value(entry, path, diags)?;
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

/// A mixing parameter: a float in `(0, 1]`.
fn unit_fraction(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<f64> {
    let x = float_value(entry, path, diags)?;
    if !(0.0 < x && x <= 1.0) {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected a float in (0, 1], found {x}"),
        ));
        return None;
    }
    Some(x)
}

/// The value of a float field; an integer literal is accepted.
fn float_value(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<f64> {
    match entry.value {
        Value::Float(x) => Some(x),
        Value::Integer(n) => Some(n as f64),
        _ => {
            diags.push(Diag::at(
                path,
                entry.line,
                format!("expected float, found {}", entry.value.type_name()),
            ));
            None
        }
    }
}

/// The value of a field naming one of `names`: the string is looked up
/// by `from_name`.
fn named_value<T>(
    entry: &Entry,
    path: &str,
    diags: &mut Vec<Diag>,
    names: &str,
    from_name: impl Fn(&str) -> Option<T>,
) -> Option<T> {
    let Value::String(name) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected string, found {}", entry.value.type_name()),
        ));
        return None;
    };
    from_name(name).or_else(|| {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected one of {names}, found \"{name}\""),
        ));
        None
    })
}

/// The value of `solver.method`: one of the three method names.
fn method_value(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<MatsubaraSolver> {
    named_value(
        entry,
        path,
        diags,
        "fixpoint, cg, fourier",
        MatsubaraSolver::from_name,
    )
}

/// The value of `solver.mode`: one of the two mode names.
fn mode_value(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<Mode> {
    named_value(
        entry,
        path,
        diags,
        "self-consistent, one-shot",
        Mode::from_name,
    )
}

/// The value of a string field (`solver.base`).
fn string_value(entry: &Entry, path: &str, diags: &mut Vec<Diag>) -> Option<String> {
    let Value::String(name) = &entry.value else {
        diags.push(Diag::at(
            path,
            entry.line,
            format!("expected string, found {}", entry.value.type_name()),
        ));
        return None;
    };
    Some(name.clone())
}

/// Checks the grid of the merged `[solver]` table against the solver
/// order: the start-up block needs `nt >= order` real-time steps, and the
/// Matsubara seed, the start-up and the time stepping of every Matsubara
/// solver need an even number of at least `min_ntau()` intervals. The
/// diagnostics point at the lines of the merged values.
fn check_grid(solver: &Solver, merged: &Table, diags: &mut Vec<Diag>) {
    let line = |key: &str| match merged.entry("solver").and_then(|e| e.value.as_table()) {
        Some(table) => table.line_of(key),
        None => 0,
    };
    if solver.nt < solver.order {
        diags.push(Diag::at(
            "solver.nt",
            line("nt"),
            format!(
                "expected an integer >= order ({}), found {}",
                solver.order, solver.nt
            ),
        ));
    }
    let min = solver.min_ntau();
    if solver.ntau % 2 != 0 || solver.ntau < min {
        diags.push(Diag::at(
            "solver.ntau",
            line("ntau"),
            format!("expected an even integer >= {min}, found {}", solver.ntau),
        ));
    }
}

/// Checks the size of a cluster or a Kanamori table against the maximum
/// number of spin-orbitals of the model layer (V15 of the v5 plan): the
/// run would fail on the constructor of the cluster, so the count is
/// reported on the merged instance, at the line of `sites` (of `orbitals`
/// when the table has one site). The cell of a lattice under the Kanamori
/// lists is a cluster too (`Lattice::cell`, V24 of the v5 plan): its count
/// is reported at the line of `basis` (of `orbitals` for one site).
fn check_size(
    cluster: Option<&ClusterSpec>,
    lattice: Option<&LatticeSpec>,
    model: Model,
    merged: &Table,
    diags: &mut Vec<Diag>,
) {
    // the count, the key it is reported at, and whether it is a cell
    let (n, key, cell) = match (cluster, lattice) {
        (Some(spec), _) => (
            2 * spec.n_site_orbitals(),
            (if spec.sites == 1 { "orbitals" } else { "sites" }),
            false,
        ),
        (None, Some(spec)) if spec.has_kanamori() => (
            2 * spec.n_site_orbitals(),
            (if spec.n_sites() == 1 {
                "orbitals"
            } else {
                "basis"
            }),
            true,
        ),
        _ => return,
    };
    if n <= MAX_SPIN_ORBITALS {
        return;
    }
    let line = merged
        .entry(model.name())
        .and_then(|e| e.value.as_table())
        .map_or(0, |t| t.line_of(key));
    let path = join_path(model.name(), key);
    let message = if cell {
        format!(
            "expected at most {MAX_SPIN_ORBITALS} spin-orbitals in a cell under the Kanamori lists (2 x sites x orbitals), found {n}"
        )
    } else {
        format!(
            "expected at most {MAX_SPIN_ORBITALS} spin-orbitals (2 x sites x orbitals), found {n}"
        )
    };
    if line == 0 {
        diags.push(Diag::nowhere(&path, message));
    } else {
        diags.push(Diag::at(&path, line, message));
    }
}

/// A Peierls pulse of the cluster acts on the hoppings that carry a key
/// vector `r`: without any, the field would not act and is reported on
/// the key `cluster.field`.
fn check_field(cluster: Option<&ClusterSpec>, diags: &mut Vec<Diag>) {
    if let Some(cluster) = cluster
        && cluster.field.is_some()
        && cluster.hopping_r.is_empty()
    {
        diags.push(Diag::nowhere(
            "cluster.field",
            "a Peierls pulse needs the key vector r of at least one hopping",
        ));
    }
}

/// Checks the drives and the field of the merged model table against the
/// grid: a ramp (every shape but a step) needs `0 <= t0 < t1 <= tmax` and
/// a step `0 <= t0 <= tmax`; a coupling takes one drive, so a drive whose
/// target repeats that of an earlier drive is reported (V15 of the v5
/// plan); the width of a pulse is positive, and the direction of the
/// field has the dimension of the model and is not zero. The diagnostics
/// point at the lines of the merged values.
#[allow(clippy::too_many_arguments)]
fn check_drives(
    solver: &Solver,
    model: Model,
    cluster: Option<&ClusterSpec>,
    lattice: Option<&LatticeSpec>,
    holstein: Option<&HolsteinSpec>,
    merged: &Table,
    diags: &mut Vec<Diag>,
) {
    let (drives, field) = match (cluster, lattice, holstein) {
        (Some(c), None, None) => (c.drives.as_slice(), c.field.as_ref()),
        (None, Some(l), None) => (l.drives.as_slice(), l.field.as_ref()),
        (None, None, Some(h)) => (h.lattice.drives.as_slice(), h.lattice.field.as_ref()),
        _ => return,
    };
    let name = model.name();
    let table = merged.entry(name).and_then(|e| e.value.as_table());
    let drive_tables = table
        .and_then(|t| t.entry("drive"))
        .and_then(|e| match &e.value {
            Value::TableArray(tables) => Some(tables.as_slice()),
            _ => None,
        });
    let tmax = solver.tmax;
    for (k, drive) in drives.iter().enumerate() {
        let path =
            |key: &str| join_path(&join_path(&join_path(name, "drive"), &k.to_string()), key);
        let line = |key: &str| {
            drive_tables
                .and_then(|tables| tables.get(k))
                .map_or(0, |t| t.line_of(key))
        };
        // a coupling takes one drive: the model builder would let the
        // first drive of a repeated target act alone
        if let Some(j) = drives[..k]
            .iter()
            .position(|other| other.target == drive.target)
        {
            let key_path = path("target");
            let message =
                format!("drive {k} repeats the target of drive {j}: a coupling takes one drive");
            if line("target") == 0 {
                diags.push(Diag::nowhere(&key_path, message));
            } else {
                diags.push(Diag::at(&key_path, line("target"), message));
            }
        }
        if !(0.0..=tmax).contains(&drive.t0) {
            diags.push(Diag::at(
                &path("t0"),
                line("t0"),
                format!("expected 0 <= t0 <= tmax ({tmax}), found t0 = {}", drive.t0),
            ));
        }
        if !matches!(drive.shape, DriveShape::Step) && drive.t1 > tmax {
            diags.push(Diag::at(
                &path("t1"),
                line("t1"),
                format!("expected t1 <= tmax ({tmax}), found t1 = {}", drive.t1),
            ));
        }
    }
    let Some(pulse) = field else {
        return;
    };
    let field_path = |key: &str| join_path(&join_path(name, "field"), key);
    let field_table = table
        .and_then(|t| t.entry("field"))
        .and_then(|e| e.value.as_table());
    let line = |key: &str| field_table.map_or(0, |t| t.line_of(key));
    if pulse.table.is_empty() && pulse.width <= 0.0 {
        diags.push(Diag::at(
            &field_path("width"),
            line("width"),
            format!("expected width > 0, found width = {}", pulse.width),
        ));
    }
    // the direction of the field: as many components as the displacements
    // of the model (the key vectors of a cluster, the lattice vectors
    // otherwise) and not zero
    if !pulse.axis.is_empty() {
        let dimension = match (cluster, lattice, holstein) {
            (Some(c), None, None) => c.hopping_r.iter().find(|r| !r.is_empty()).map(|r| r.len()),
            (None, Some(l), None) => Some(l.lattice.len()),
            (None, None, Some(h)) => Some(h.lattice.lattice.len()),
            _ => None,
        };
        if dimension.is_some_and(|dim| pulse.axis.len() != dim) {
            diags.push(Diag::at(
                &field_path("axis"),
                line("axis"),
                format!(
                    "expected {} component(s), the dimension of the model, found {}",
                    dimension.unwrap_or(0),
                    pulse.axis.len()
                ),
            ));
        } else if pulse.axis.iter().all(|x| *x == 0.0) {
            diags.push(Diag::at(
                &field_path("axis"),
                line("axis"),
                "expected a direction that is not zero".to_string(),
            ));
        }
    }
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::Path;

    use super::*;

    use crate::config::cluster::{CLUSTER_APPROXIMATIONS, KANAMORI_APPROXIMATIONS};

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
                method: MatsubaraSolver::Fixpoint,
                mats_tol: 1e-10,
                mats_max_iter: 200,
                mix: 0.5,
                anderson: 5,
                mode: Solver::DEFAULT_MODE,
                base: "free".to_string(),
                start_tol: 1e-10,
                start_max_iter: 100,
                step_tol: 1e-10,
                step_max_iter: 100,
                step_mix: 1.0,
                residual_tol: 1e-8,
                residual_stride: 1,
                step_anderson: 0,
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
                "model = cluster\nprofile = base\napproximation = hf\nsolver.nt = 200\nsolver.ntau = 200\n\
                 solver.tmax = 5\nsolver.beta = 10\nsolver.order = 5\nsolver.threads = {threads}\n\
                 solver.mode = self-consistent\n\
                 solver.base = free\n\
                 solver.method = fixpoint\nsolver.mats_tol = 1e-10\nsolver.mats_max_iter = 200\n\
                 solver.mix = 0.5\nsolver.anderson = 5\nsolver.start_tol = 1e-10\n\
                 solver.start_max_iter = 100\nsolver.step_tol = 1e-10\nsolver.step_max_iter = 100\n\
                 solver.step_mix = 1\nsolver.residual_tol = 1e-08\nsolver.residual_stride = 1\nsolver.step_anderson = 0\noutput.dir = out\n"
            )
        );
    }

    /// The `[solver]` table of `MINIMAL` on its own, for the other models.
    const SOLVER_TABLE: &str =
        "[solver]\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\norder = 5\n";

    /// Resolves `text` as `model` with the defaults of the command line.
    fn resolve_as(text: &str, model: Model) -> Result<Config, Vec<Diag>> {
        resolve(
            &parse(text).unwrap(),
            model,
            Preset::Default,
            &Overrides::default(),
        )
    }

    /// `solver.base` (V7 of the v4 plan): the default `"free"` and the
    /// summary line after `solver.mode`; the key is allowed in the one-shot
    /// mode alone; its value is `"free"` or an approximation of the model
    /// table that the run layer can schedule. Every diagnostic names
    /// `solver.base`.
    #[test]
    fn base_is_validated() {
        assert_eq!(ok(MINIMAL).solver.base, "free");
        let one_shot = |solver: &str| format!("{MINIMAL}mode = \"one-shot\"\n{solver}");
        for base in ["free", "hf", "gw"] {
            let config = ok(&one_shot(&format!("base = \"{base}\"\n")));
            assert_eq!(config.solver.base, base);
            assert!(
                config
                    .to_string()
                    .contains(&format!("solver.mode = one-shot\nsolver.base = {base}\n")),
                "{config}"
            );
        }
        // the key is allowed in the one-shot mode alone
        let diags = errs(&format!("{MINIMAL}base = \"gw\"\n"));
        assert!(
            diags.len() == 1
                && diags[0].path == "solver.base"
                && diags[0].line == Some(9)
                && diags[0].message.contains("one-shot mode alone"),
            "{diags:?}"
        );
        // an unknown name
        let diags = errs(&one_shot("base = \"linear\"\n"));
        assert!(
            diags.len() == 1
                && diags[0].path == "solver.base"
                && diags[0].line == Some(10)
                && diags[0].message.contains(
                    "expected \"free\" or one of hf, 2b, gw, tpp, tph, flex, toa, found \"linear\""
                ),
            "{diags:?}"
        );
        // a name of another table: `hf` on Holstein
        let text = format!(
            "[holstein]\nnk = [2]\ng = 0.3\nomega = 1.0\n{SOLVER_TABLE}mode = \"one-shot\"\nbase = \"hf\"\n"
        );
        let diags = resolve_as(&text, Model::Holstein).unwrap_err();
        assert!(
            diags.iter().any(|d| d.path == "solver.base"
                && d.message
                    .contains("expected \"free\" or one of migdal, found \"hf\"")),
            "{diags:?}"
        );
        // the base takes the combinations of the approximation: TOA on a
        // lattice with a bond is reported on `solver.base`
        let bond = "v = [{ oi = 0, oj = 0, r = [1], v = 0.5 }]\n";
        let lattice_text = |base: &str| {
            format!(
                "[lattice]\napproximation = \"2b\"\nnk = [4]\nu = [1.0]\n{bond}{SOLVER_TABLE}mode = \"one-shot\"\nbase = \"{base}\"\n"
            )
        };
        let diags = resolve_as(&lattice_text("toa"), Model::Lattice).unwrap_err();
        assert!(
            diags.iter().any(|d| d.path == "solver.base"
                && d.message.contains("\"toa\" takes the on-site U alone")),
            "{diags:?}"
        );
        let config = resolve_as(&lattice_text("gw"), Model::Lattice).unwrap();
        assert_eq!(config.solver.base, "gw");
    }
    /// The key `approximation` of the model tables: the default is the
    /// first name of the table, every name of the table is accepted, a
    /// name of another table or an unknown name is reported.
    #[test]
    fn approximation_names() {
        assert_eq!(ok(MINIMAL).approximation(), "hf");
        for (model, table, names) in [
            (Model::Cluster, "cluster", CLUSTER_APPROXIMATIONS),
            (Model::Kanamori, "kanamori", KANAMORI_APPROXIMATIONS),
            (Model::Lattice, "lattice", LATTICE_APPROXIMATIONS),
            (Model::Holstein, "holstein", HOLSTEIN_APPROXIMATIONS),
            (
                Model::HubbardHolstein,
                "hubbard-holstein",
                HUBBARD_HOLSTEIN_APPROXIMATIONS,
            ),
        ] {
            for name in names {
                let text = format!("[{table}]\napproximation = \"{name}\"\n{SOLVER_TABLE}");
                let config = resolve_as(&text, model).unwrap();
                assert_eq!(config.approximation(), *name);
            }
            let text = format!("[{table}]\napproximation = \"bogus\"\n{SOLVER_TABLE}");
            let diags = resolve_as(&text, model).unwrap_err();
            assert!(
                diags
                    .iter()
                    .any(|d| d.path == format!("{table}.approximation")
                        && d.message.contains("expected one of")),
                "{table}: {diags:?}"
            );
        }
    }

    /// W6: a Peierls pulse of the cluster without any key vector is
    /// reported on `cluster.field`; a hopping with `r` takes it.
    #[test]
    fn field_without_a_key_vector_is_reported() {
        let text = "[cluster]\nsites = 2\nhopping = [{ i = 0, j = 1, t = 1.0 }]\n\
                    [cluster.field]\ne0 = 1.0\nomega = 8.0\nt0 = 1.0\nwidth = 0.5\n";
        let diags = resolve_as(&format!("{text}{SOLVER_TABLE}"), Model::Cluster).unwrap_err();
        assert!(
            diags
                .iter()
                .any(|d| d.path == "cluster.field" && d.message.contains("key vector r")),
            "{diags:?}"
        );
        let with_r = text.replace("t = 1.0 }", "t = 1.0, r = [1] }");
        assert!(resolve_as(&format!("{with_r}{SOLVER_TABLE}"), Model::Cluster).is_ok());
    }

    /// The approximation of the model table against the interaction it is
    /// defined for, on the merged configuration: an approximation that
    /// takes the on-site `U` alone (TOA and FLEX) with a non-local `V`
    /// bond is reported on the line of `v` (a bond of value zero counts,
    /// as in the constructors), also when the approximation comes from a
    /// preset; the approximations that take the bonds (HF, GW, the second
    /// Born, TPP and TPH) are accepted; TPP and TPH on the nearest-neighbour
    /// bond of a ring of two sites, which has no pair basis, are reported;
    /// The combinations of V25 of the v5 plan on `[hubbard-holstein]`
    /// (`docs/theory/migdal.md`, section 9): the six names are admitted
    /// with a bond of a site-orbital to itself; the ladders refuse the
    /// nearest-neighbour bond of a ring of two sites, for the approximation
    /// of the table and for the base point of the one-shot mode alike;
    /// every name with the cross diagram refuses a bond between two
    /// site-orbitals and, with a bond, the total double occupancy.
    #[test]
    fn hubbard_holstein_combinations_are_reported() {
        let bond = "v = [{ oi = 0, oj = 0, r = [1], v = 0.5 }]\n";
        let names = [
            "gw+migdal",
            "gw+migdal+cross",
            "tpp+migdal",
            "tpp+migdal+cross",
            "tph+migdal",
            "tph+migdal+cross",
        ];
        let text = |approx: &str, nk: &str, bonds: &str| {
            format!(
                "[hubbard-holstein]\napproximation = \"{approx}\"\nnk = {nk}\nu = [1.0]\n{bonds}g = 0.3\n{SOLVER_TABLE}"
            )
        };
        for approx in names {
            let config = resolve_as(&text(approx, "[4]", bond), Model::HubbardHolstein).unwrap();
            assert_eq!(config.approximation(), approx);
        }
        // the nearest-neighbour bond of a ring of two sites has no pair
        // basis: the ladders are reported on the line of the bond, GW and the
        // second Born take it
        for approx in [
            "tpp+migdal",
            "tph+migdal",
            "tpp+migdal+cross",
            "tph+migdal+cross",
        ] {
            let diags = resolve_as(&text(approx, "[2]", bond), Model::HubbardHolstein).unwrap_err();
            assert!(
                diags
                    .iter()
                    .any(|d| d.path == "hubbard-holstein.v"
                        && d.message.contains("has no pair basis")),
                "{approx}: {diags:?}"
            );
        }
        for approx in ["gw+migdal", "gw+migdal+cross", "2b+migdal"] {
            resolve_as(&text(approx, "[2]", bond), Model::HubbardHolstein).unwrap();
        }
        // a bond between two site-orbitals: every name with the cross
        // diagram is reported, the others take it
        let between = "v = [{ oi = 0, oj = 1, r = [0], v = 0.5 }]\n";
        let two_orbitals = |approx: &str| {
            format!(
                "[hubbard-holstein]\napproximation = \"{approx}\"\nnk = [2]\norbitals = 2\nu = [1.0, 1.0]\n{between}g = 0.3\n{SOLVER_TABLE}"
            )
        };
        for (approx, electronic) in [
            ("gw+migdal+cross", "gw"),
            ("tpp+migdal+cross", "tpp"),
            ("tph+migdal+cross", "tph"),
        ] {
            let diags = resolve_as(&two_orbitals(approx), Model::HubbardHolstein).unwrap_err();
            assert!(
                diags.iter().any(|d| d.path == "hubbard-holstein.v"
                    && d.message.contains(&format!(
                        "approximation \"{approx}\" takes a bond of a site-orbital to itself alone"
                    ))
                    && d.message
                        .contains(&format!("({electronic}+migdal takes it)"))),
                "{approx}: {diags:?}"
            );
        }
        for approx in ["gw+migdal", "tpp+migdal", "tph+migdal"] {
            resolve_as(&two_orbitals(approx), Model::HubbardHolstein).unwrap();
        }
        // with a bond the total double occupancy comes from the channel of
        // the interaction energy: admitted without the cross diagram and,
        // since V29 of the v5 plan, with it
        let observed = |approx: &str| {
            format!(
                "[hubbard-holstein]\napproximation = \"{approx}\"\nnk = [4]\nu = [1.0]\n{bond}g = 0.3\n[observables]\nlist = [\"double_occupancy_total\"]\n{SOLVER_TABLE}"
            )
        };
        for approx in [
            "gw+migdal",
            "tpp+migdal",
            "tph+migdal",
            "gw+migdal+cross",
            "tpp+migdal+cross",
            "tph+migdal+cross",
        ] {
            resolve_as(&observed(approx), Model::HubbardHolstein).unwrap();
        }
        // the base point of the one-shot mode: the ladders are reported on
        // `solver.base` for the ring of two sites, every name is admitted
        // on four sites
        let base_text = |base: &str, nk: &str| {
            format!(
                "[hubbard-holstein]\nnk = {nk}\nu = [1.0]\n{bond}g = 0.3\n[solver]\nmode = \"one-shot\"\nbase = \"{base}\"\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\norder = 5\n"
            )
        };
        for name in names {
            resolve_as(&base_text(name, "[4]"), Model::HubbardHolstein).unwrap();
        }
        for name in [
            "tpp+migdal",
            "tph+migdal",
            "tpp+migdal+cross",
            "tph+migdal+cross",
        ] {
            let diags = resolve_as(&base_text(name, "[2]"), Model::HubbardHolstein).unwrap_err();
            assert!(
                diags
                    .iter()
                    .any(|d| d.path == "solver.base" && d.message.contains("has no pair basis")),
                "{name}: {diags:?}"
            );
        }
    }

    /// The two-particle selection on the phonon tables (V25b of the v5
    /// plan): without a channel the phonon polarization under every name,
    /// on `[holstein]` and on `[hubbard-holstein]`; with a channel the
    /// blocks of the electronic part under the names of GW and the ladders
    /// of `[hubbard-holstein]`. The diagnostics otherwise: the polarization
    /// alone on `[holstein]` and under the second Born names, a channel the
    /// electronic part does not keep, `chi` with the `gw` channel alone
    /// under `gw+migdal`; the polarization keeps `chi` alone and takes no
    /// element.
    #[test]
    fn two_particle_selections_of_the_phonon_tables() {
        let text = |model: &str, approx: &str, u: &str, rest: &str| {
            format!(
                "[{model}]\napproximation = \"{approx}\"\nnk = [2]\n{u}g = 0.3\n{SOLVER_TABLE}\
                 [observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\n\
                 t = [100]\nwindow = 8\nnfft = 128\n{rest}"
            )
        };
        let hubbard = "u = [1.0]\n";
        // the phonon polarization: no channel under any name
        for (model, approx, u) in [
            (Model::Holstein, "migdal", ""),
            (Model::HubbardHolstein, "2b+migdal", hubbard),
            (Model::HubbardHolstein, "2b+migdal+cross", hubbard),
            (Model::HubbardHolstein, "gw+migdal+cross", hubbard),
        ] {
            let config = resolve_as(
                &text(model.name(), approx, u, "quantity = \"chi\"\n"),
                model,
            )
            .unwrap();
            let tp = config.observables.list[0].two_particle.as_ref().unwrap();
            assert!(tp.channels.is_empty(), "{approx}");
        }
        // the blocks of the electronic part, by the name
        for (approx, channels, expected) in [
            (
                "gw+migdal",
                "[\"charge\", \"spin\", \"gw\"]",
                vec![AuxChannel::Charge, AuxChannel::Spin, AuxChannel::Gw],
            ),
            ("tpp+migdal+cross", "\"pp\"", vec![AuxChannel::Pair]),
            ("tph+migdal", "\"ph\"", vec![AuxChannel::Hole]),
        ] {
            let rest = format!("quantity = [\"chi\", \"screened\"]\nchannel = {channels}\n");
            let config = resolve_as(
                &text("hubbard-holstein", approx, hubbard, &rest),
                Model::HubbardHolstein,
            )
            .unwrap();
            let tp = config.observables.list[0].two_particle.as_ref().unwrap();
            assert_eq!(tp.channels, expected, "{approx}");
        }
        // the diagnostics, each on the selection of `two_particle`
        for (model, approx, u, rest, expected) in [
            (
                Model::Holstein,
                "migdal",
                "",
                "channel = \"gw\"\n",
                "the phonon polarization has no channel",
            ),
            (
                Model::HubbardHolstein,
                "2b+migdal",
                hubbard,
                "channel = \"gw\"\n",
                "the `2b+migdal` approximation of the hubbard-holstein table keeps no `gw` channel",
            ),
            (
                Model::HubbardHolstein,
                "tpp+migdal",
                hubbard,
                "channel = \"ph\"\n",
                "the `tpp+migdal` approximation of the hubbard-holstein table keeps no `ph` channel",
            ),
            (
                Model::HubbardHolstein,
                "gw+migdal",
                hubbard,
                "channel = \"gw\"\n",
                "`chi` of a lattice has the channels `charge` and `spin` alone",
            ),
            (
                Model::Holstein,
                "migdal",
                "",
                "quantity = \"chi\"\nelements = [{ i = 0, j = 0 }]\n",
                "a phonon mode is a scalar, its element (0, 0) alone",
            ),
            (
                Model::HubbardHolstein,
                "2b+migdal",
                hubbard,
                "quantity = \"screened\"\n",
                "`screened` is not defined for the phonon polarization",
            ),
        ] {
            let diags = resolve_as(&text(model.name(), approx, u, rest), model).unwrap_err();
            assert!(
                diags
                    .iter()
                    .any(|d| d.path.starts_with("observables.two_particle")
                        && d.message.contains(expected)),
                "{approx}: {rest:?}: {diags:?}"
            );
        }
    }

    /// Migdal with a non-zero `u` or `v` is reported on the line of the
    /// key, and the cross diagram of the Hubbard-Holstein table likewise,
    /// on the line of `approximation`.
    #[test]
    fn unsupported_combinations_are_reported() {
        let bond = "v = [{ oi = 0, oj = 0, r = [1], v = 0.5 }]\n";
        let lattice_text = |approx: &str, bonds: &str| {
            format!(
                "[lattice]\napproximation = \"{approx}\"\nnk = [4]\nu = [1.0]\n{bonds}{SOLVER_TABLE}"
            )
        };
        for approx in ["toa", "flex"] {
            let diags = resolve_as(&lattice_text(approx, bond), Model::Lattice).unwrap_err();
            assert!(
                diags.iter().any(|d| d.path == "lattice.v"
                    && d.line == Some(5)
                    && d.message.contains(&format!(
                        "approximation \"{approx}\" takes the on-site U alone: the lattice has a non-local V term (hf, gw, 2b, tpp and tph take it)"
                    ))),
                "{approx}: {diags:?}"
            );
        }
        for approx in ["hf", "gw", "2b", "tpp", "tph"] {
            let config = resolve_as(&lattice_text(approx, bond), Model::Lattice).unwrap();
            assert_eq!(config.approximation(), approx);
        }
        // the nearest-neighbour bond of a ring of two sites has no pair
        // basis: TPP and TPH are reported, HF, GW and 2B take it
        let two_site = |approx: &str| {
            format!(
                "[lattice]\napproximation = \"{approx}\"\nnk = [2]\nu = [1.0]\n{bond}{SOLVER_TABLE}"
            )
        };
        for approx in ["tpp", "tph"] {
            let diags = resolve_as(&two_site(approx), Model::Lattice).unwrap_err();
            assert!(
                diags.iter().any(|d| d.path == "lattice.v"
                    && d.line == Some(5)
                    && d.message.contains("has no pair basis")),
                "{approx}: {diags:?}"
            );
        }
        for approx in ["hf", "gw", "2b"] {
            let config = resolve_as(&two_site(approx), Model::Lattice).unwrap();
            assert_eq!(config.approximation(), approx);
        }
        // a bond of value zero counts, as in the constructors
        let zero = "v = [{ oi = 0, oj = 0, r = [1], v = 0.0 }]\n";
        let diags = resolve_as(&lattice_text("toa", zero), Model::Lattice).unwrap_err();
        assert_eq!(diags.len(), 1, "{diags:?}");
        assert_eq!(diags[0].path, "lattice.v");
        // the approximation of a preset is checked after the merge
        let text = format!(
            "{}[profile.quick]\n[profile.quick.lattice]\napproximation = \"flex\"\n",
            lattice_text("2b", bond)
        );
        let diags = resolve_as(&text, Model::Lattice).unwrap_err();
        assert!(
            diags.iter().any(|d| d.path == "lattice.v"
                && d.line == Some(5)
                && d.message.contains("\"flex\" takes")),
            "{diags:?}"
        );
        let cluster_text = |approx: &str, bonds: &str| {
            format!(
                "[cluster]\napproximation = \"{approx}\"\nsites = 2\nu = [1.0, 1.0]\n{bonds}{SOLVER_TABLE}"
            )
        };
        let pair_bond = "v = [{ i = 0, j = 1, v = 0.5 }]\n";
        for approx in ["flex", "toa"] {
            let diags = resolve_as(&cluster_text(approx, pair_bond), Model::Cluster).unwrap_err();
            assert!(
                diags.iter().any(|d| d.path == "cluster.v"
                    && d.line == Some(5)
                    && d.message.contains(&format!(
                        "approximation \"{approx}\" takes the on-site U alone"
                    ))),
                "{approx}: {diags:?}"
            );
        }
        for approx in ["2b", "tpp", "tph"] {
            let config = resolve_as(&cluster_text(approx, pair_bond), Model::Cluster).unwrap();
            assert_eq!(config.approximation(), approx);
        }
        // `2b+migdal` and `2b+migdal+cross` take the bond of a site-orbital
        // to itself (V21 and V21b of the v5 plan); `2b+migdal+cross` alone
        // refuses a bond between two site-orbitals
        let text =
            format!("[hubbard-holstein]\nnk = [2]\nu = [1.0]\n{bond}g = 0.3\n{SOLVER_TABLE}");
        let config = resolve_as(&text, Model::HubbardHolstein).unwrap();
        assert_eq!(config.approximation(), "2b+migdal");
        let text = format!(
            "[hubbard-holstein]\napproximation = \"2b+migdal+cross\"\nnk = [2]\nu = [1.0]\n{bond}g = 0.3\n{SOLVER_TABLE}"
        );
        let config = resolve_as(&text, Model::HubbardHolstein).unwrap();
        assert_eq!(config.approximation(), "2b+migdal+cross");
        let between = "v = [{ oi = 0, oj = 1, r = [0], v = 0.5 }]\n";
        let text = format!(
            "[hubbard-holstein]\napproximation = \"2b+migdal+cross\"\nnk = [2]\norbitals = 2\nu = [1.0, 1.0]\n{between}g = 0.3\n{SOLVER_TABLE}"
        );
        let diags = resolve_as(&text, Model::HubbardHolstein).unwrap_err();
        assert_eq!(diags.len(), 1, "{diags:?}");
        assert!(
            diags[0].path == "hubbard-holstein.v"
                && diags[0].line == Some(6)
                && diags[0].message.contains("2b+migdal+cross")
                && diags[0].message.contains("joins two site-orbitals"),
            "{diags:?}"
        );
        let text = format!(
            "[hubbard-holstein]\nnk = [2]\norbitals = 2\nu = [1.0, 1.0]\n{between}g = 0.3\n{SOLVER_TABLE}"
        );
        assert_eq!(
            resolve_as(&text, Model::HubbardHolstein)
                .unwrap()
                .approximation(),
            "2b+migdal"
        );
        // with a bond the total double occupancy comes from the channel of
        // the interaction energy (V20b of the v5 plan): admitted for
        // `2b+migdal`, and since V29 for the four names with the cross
        // diagram, whose Hubbard channel joins the one of the electronic
        // part (`docs/theory/channels.md`, section 4)
        let text = format!(
            "[hubbard-holstein]\nnk = [2]\nu = [1.0]\n{bond}g = 0.3\n[observables]\nlist = [\"double_occupancy_total\"]\n{SOLVER_TABLE}"
        );
        resolve_as(&text, Model::HubbardHolstein).unwrap();
        // on the ring of two sites the ladders take no self-bond; the case
        // of the four k points in `hubbard_holstein_combinations_are_reported`
        // covers them
        for name in ["2b+migdal+cross", "gw+migdal+cross"] {
            let text = format!(
                "[hubbard-holstein]\nnk = [2]\nu = [1.0]\n{bond}g = 0.3\napproximation = \"{name}\"\n[observables]\nlist = [\"double_occupancy_total\"]\n{SOLVER_TABLE}"
            );
            let config = resolve_as(&text, Model::HubbardHolstein).unwrap();
            assert_eq!(config.approximation(), name);
        }
        let text = format!("[holstein]\nnk = [2]\nu = [1.0]\ng = 0.3\n{SOLVER_TABLE}");
        let diags = resolve_as(&text, Model::Holstein).unwrap_err();
        assert_eq!(diags.len(), 1, "{diags:?}");
        assert!(
            diags[0].path == "holstein.u"
                && diags[0].line == Some(3)
                && diags[0].message.contains("ignores the on-site U"),
            "{diags:?}"
        );
        let text = format!("[holstein]\nnk = [2]\ng = 0.3\n{bond}{SOLVER_TABLE}");
        let diags = resolve_as(&text, Model::Holstein).unwrap_err();
        assert_eq!(diags.len(), 1, "{diags:?}");
        assert!(
            diags[0].path == "holstein.v"
                && diags[0].line == Some(4)
                && diags[0].message.contains("ignores the non-local bonds"),
            "{diags:?}"
        );
        // a driven `u` counts; the zero base value without a drive is accepted
        let text = format!(
            "[holstein]\nnk = [2]\nu = [0.0]\ng = 0.3\n[[holstein.drive]]\ntarget = \"u.0\"\nv1 = 1.0\nt0 = 0.0\n{SOLVER_TABLE}"
        );
        let diags = resolve_as(&text, Model::Holstein).unwrap_err();
        assert!(diags.iter().any(|d| d.path == "holstein.u"), "{diags:?}");
        let text = format!("[holstein]\nnk = [2]\nu = [0.0]\ng = 0.3\n{SOLVER_TABLE}");
        assert_eq!(
            resolve_as(&text, Model::Holstein).unwrap().approximation(),
            "migdal"
        );
        // FLEX and TOA take several orbitals per site with the
        // intra-orbital `U` alone (V10b), on the cluster and on the lattice
        for name in ["flex", "toa"] {
            let text = format!(
                "[cluster]\napproximation = \"{name}\"\nsites = 2\norbitals = 2\nu = [1.0, 1.0, 1.0, 1.0]\n{SOLVER_TABLE}"
            );
            assert_eq!(
                resolve_as(&text, Model::Cluster).unwrap().approximation(),
                name
            );
            let text = format!(
                "[lattice]\napproximation = \"{name}\"\nnk = [2]\norbitals = 2\nu = [1.0, 1.0]\n{SOLVER_TABLE}"
            );
            assert_eq!(
                resolve_as(&text, Model::Lattice).unwrap().approximation(),
                name
            );
        }
        // a basis of several single-orbital sites is taken by the lattice TOA
        let text = format!(
            "[lattice]\napproximation = \"toa\"\nnk = [2]\nbasis = [[0.0], [0.5]]\nu = [1.0, 1.0]\n{SOLVER_TABLE}"
        );
        assert_eq!(
            resolve_as(&text, Model::Lattice).unwrap().approximation(),
            "toa"
        );
        // the Kanamori table takes flex and toa with several orbitals
        for name in ["flex", "toa"] {
            let text = format!(
                "[kanamori]\napproximation = \"{name}\"\nsites = 1\norbitals = 2\nu = [1.0, 1.0]\n{SOLVER_TABLE}"
            );
            assert_eq!(
                resolve_as(&text, Model::Kanamori).unwrap().approximation(),
                name
            );
        }
        // the cross diagram of the Hubbard-Holstein table takes several
        // orbitals per site, as `2b+migdal` does (the generalization of
        // 2026-12-05)
        for approx in ["2b+migdal", "2b+migdal+cross"] {
            let text = format!(
                "[hubbard-holstein]\napproximation = \"{approx}\"\nnk = [2]\norbitals = 2\nu = [1.0, 1.0]\ng = 0.3\n{SOLVER_TABLE}"
            );
            assert_eq!(
                resolve_as(&text, Model::HubbardHolstein)
                    .unwrap()
                    .approximation(),
                approx
            );
        }
    }

    /// The selected blocks and elements of `[output]` and the ones of
    /// the self-energy: read with their defaults, and checked against the
    /// k points and the block of the model.
    #[test]
    fn output_selection() {
        // a cluster: one k point, one dense block of the two spins
        let text = format!(
            "[cluster]\nsites = 2\n{SOLVER_TABLE}\n[output]\ndir = \"run\"\nblocks = [0]\nelements = [{{ k = 0, spin = 0, i = 0, j = 3 }}]\nsigma_blocks = [0]\nsigma_elements = [{{ k = 0, spin = 0, i = 3, j = 0 }}]\n"
        );
        let config = resolve_as(&text, Model::Cluster).unwrap();
        assert_eq!(config.output.dir, "run");
        assert_eq!(config.output.blocks, vec![0]);
        assert_eq!(
            config.output.elements,
            vec![ElementSpec {
                k: 0,
                spin: 0,
                i: 0,
                j: 3
            }]
        );
        assert_eq!(config.output.sigma_blocks, vec![0]);
        assert_eq!(
            config.output.sigma_elements,
            vec![ElementSpec {
                k: 0,
                spin: 0,
                i: 3,
                j: 0
            }]
        );
        for (selection, key, message) in [
            ("blocks = [1]", "output.blocks.0", "k point 1 out of range"),
            (
                "elements = [{ k = 0, spin = 1, i = 0, j = 0 }]",
                "output.elements.0.spin",
                "spin block 1 out of range",
            ),
            (
                "elements = [{ k = 0, spin = 0, i = 0, j = 4 }]",
                "output.elements.0.j",
                "index 4 out of range",
            ),
            (
                "elements = [{ k = 0, spin = 0, i = 0 }]",
                "output.elements.0.j",
                "missing required key",
            ),
            (
                "elements = [{ k = 0, spin = 0, i = 0, j = 0, x = 1 }]",
                "output.elements.0.x",
                "unknown key",
            ),
            (
                "sigma_blocks = [1]",
                "output.sigma_blocks.0",
                "k point 1 out of range",
            ),
            (
                "sigma_elements = [{ k = 0, spin = 0, i = 4, j = 0 }]",
                "output.sigma_elements.0.i",
                "index 4 out of range",
            ),
            (
                "sigma_elements = [{ k = 0, spin = 1, i = 0, j = 0 }]",
                "output.sigma_elements.0.spin",
                "spin block 1 out of range",
            ),
            (
                "blocks = [-1]",
                "output.blocks.0",
                "expected an integer >= 0",
            ),
        ] {
            let text = format!("[cluster]\nsites = 2\n{SOLVER_TABLE}\n[output]\n{selection}\n");
            let diags = resolve_as(&text, Model::Cluster).unwrap_err();
            assert!(
                diags
                    .iter()
                    .any(|d| d.path == key && d.message.contains(message)),
                "{selection}: {diags:?}"
            );
        }
        // a lattice: two k points, two spin blocks of the size of a site-orbital
        let text = format!(
            "[lattice]\nnk = [2]\n{SOLVER_TABLE}\n[output]\nblocks = [0, 1]\nelements = [{{ k = 1, spin = 1, i = 0, j = 0 }}]\n"
        );
        let config = resolve_as(&text, Model::Lattice).unwrap();
        assert_eq!(config.output.blocks, vec![0, 1]);
        let text = format!("[lattice]\nnk = [2]\n{SOLVER_TABLE}\n[output]\nblocks = [2]\n");
        let diags = resolve_as(&text, Model::Lattice).unwrap_err();
        assert!(diags.iter().any(|d| d.path == "output.blocks.0"));
        let text =
            format!("[lattice]\nnk = [2]\n{SOLVER_TABLE}\n[output]\nsigma_blocks = [0, 2]\n");
        let diags = resolve_as(&text, Model::Lattice).unwrap_err();
        assert!(diags.iter().any(|d| d.path == "output.sigma_blocks.1"));
    }

    #[test]
    fn integer_literal_fills_a_float_field() {
        assert_eq!(
            ok(&MINIMAL.replace("tmax = 5.0", "tmax = 5")).solver.tmax,
            5.0
        );
    }

    /// `anderson` is an optional integer of at least 0; `0` keeps the
    /// linear mixing of the Matsubara loop alone.
    #[test]
    fn anderson_key_is_read() {
        assert_eq!(ok(MINIMAL).solver.anderson, 5);
        for value in [0, 1, 12] {
            let text = format!("{MINIMAL}anderson = {value}\n");
            assert_eq!(ok(&text).solver.anderson, value);
        }
    }

    #[test]
    fn every_subcommand_accepts_its_own_table() {
        for model in Model::ALL {
            let text = format!(
                "[{}]\n\n[solver]\nnt = 1\nntau = 4\ntmax = 1.0\nbeta = 1.0\norder = 1\n",
                model.name()
            );
            let root = parse(&text).unwrap();
            let config = resolve(&root, model, Preset::Default, &Overrides::default()).unwrap();
            assert_eq!(config.model, model);
            assert_eq!(config.lattice.is_some(), model == Model::Lattice);
            assert_eq!(Model::from_name(model.name()), Some(model));
        }
        assert_eq!(Model::from_name("nope"), None);
    }

    /// The `[kanamori]` table is read for the `kanamori` subcommand, with
    /// the lists `up` and `j` and their drive targets; the `[cluster]`
    /// table does not know the two lists.
    #[test]
    fn kanamori_table_resolves() {
        let text = "[kanamori]\nsites = 1\norbitals = 2\nu = [2.0, 2.0]\nup = [1.2, 1.2]\n\
                    j = [0.3, 0.3]\nmu = 1.0\n[[kanamori.drive]]\ntarget = \"j.0\"\n\
                    v1 = 0.5\nt0 = 0.0\n\n[solver]\nnt = 200\nntau = 200\ntmax = 5.0\n\
                    beta = 10.0\norder = 5\n";
        let root = parse(text).unwrap();
        let config = resolve(
            &root,
            Model::Kanamori,
            Preset::Default,
            &Overrides::default(),
        )
        .unwrap();
        assert_eq!(config.model, Model::Kanamori);
        let spec = config.cluster.as_ref().unwrap();
        assert_eq!(spec.up, vec![1.2, 1.2]);
        assert_eq!(spec.j, vec![0.3, 0.3]);
        let cluster = spec.cluster().unwrap();
        assert!(cluster.has_kanamori());
        assert_eq!(cluster.j_initial(0), 0.3);
        assert_eq!(cluster.j_at(0, 0.5), 0.5);
        assert_eq!(
            config.to_string(),
            ok(MINIMAL).to_string().replace("cluster", "kanamori")
        );
        let diags = errs(
            "[cluster]\nsites = 1\norbitals = 2\nj = [0.3, 0.3]\n\n[solver]\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\norder = 5\n",
        );
        assert_eq!(diags, vec![Diag::at("cluster.j", 4, "unknown key")]);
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
        let text = "[cluster]\nbogus = 2\n\n[solver]\nnt = 1\nntau = 4\ntmax = 1.0\nbeta = 1.0\norder = 1\nextra = 1\n\n[output]\nfile = \"x\"\n";
        assert_eq!(
            errs(text),
            vec![
                Diag::at("cluster.bogus", 2, "unknown key"),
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

    /// The example configurations under `configs/`: one that defines the
    /// `release` preset defines the `quick` one too, with the four keys of
    /// its base `[solver]` table.
    #[test]
    fn examples_with_a_release_preset_define_the_quick_one() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("configs");
        let mut checked = 0;
        for entry in fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.extension().and_then(|ext| ext.to_str()) != Some("toml") {
                continue;
            }
            let root = parse(&fs::read_to_string(&path).unwrap()).unwrap();
            let Some(profiles) = root.get("profile").and_then(Value::as_table) else {
                continue;
            };
            if profiles.get("release").is_none() {
                continue;
            }
            let name = path.display();
            let quick = profiles
                .get("quick")
                .and_then(Value::as_table)
                .unwrap_or_else(|| panic!("{name}: no quick preset"))
                .get("solver")
                .and_then(Value::as_table)
                .unwrap_or_else(|| panic!("{name}: no solver table in the quick preset"));
            let base = root.get("solver").and_then(Value::as_table).unwrap();
            for key in ["nt", "ntau", "tmax", "order"] {
                assert_eq!(
                    quick.get(key),
                    base.get(key),
                    "{name}: profile.quick.solver.{key}"
                );
            }
            checked += 1;
        }
        assert!(
            checked > 0,
            "no example with a release preset under configs/"
        );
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

    #[test]
    fn solver_controls_default() {
        let s = ok(MINIMAL).solver;
        assert_eq!(s.method, MatsubaraSolver::Fixpoint);
        assert_eq!(s.base, "free");
        assert_eq!(s.mats_tol, 1e-10);
        assert_eq!(s.mats_max_iter, 200);
        assert_eq!(s.mix, 0.5);
        assert_eq!(s.start_tol, 1e-10);
        assert_eq!(s.start_max_iter, 100);
        assert_eq!(s.step_tol, 1e-10);
        assert_eq!(s.step_max_iter, 100);
        assert_eq!(s.step_mix, 1.0);
        assert_eq!(s.residual_tol, 1e-8);
        assert_eq!(s.residual_stride, 1);
        assert_eq!(s.step_anderson, 0);
        assert_eq!(s.min_ntau(), 6);
    }

    /// Every control key is read, an integer literal fills a float field,
    /// and the summary echoes the thirteen settings (V3a of the v4 plan):
    /// the lines apart from them are those of `MINIMAL`.
    #[test]
    fn solver_controls_are_read() {
        let text = format!(
            "{MINIMAL}method = \"cg\"\nmats_tol = 1e-6\nmats_max_iter = 7\nmix = 1\n\
             start_tol = 2e-8\nstart_max_iter = 8\nstep_tol = 3e-9\nstep_max_iter = 9\n\
             step_mix = 0.25\nresidual_tol = 1e-5\nresidual_stride = 3\nstep_anderson = 2\n"
        );
        let config = ok(&text);
        let s = &config.solver;
        assert_eq!(s.method, MatsubaraSolver::Cg);
        assert_eq!(s.mats_tol, 1e-6);
        assert_eq!(s.mats_max_iter, 7);
        assert_eq!(s.mix, 1.0);
        assert_eq!(s.start_tol, 2e-8);
        assert_eq!(s.start_max_iter, 8);
        assert_eq!(s.step_tol, 3e-9);
        assert_eq!(s.step_max_iter, 9);
        assert_eq!(s.step_mix, 0.25);
        assert_eq!(s.residual_tol, 1e-5);
        assert_eq!(s.residual_stride, 3);
        assert_eq!(s.step_anderson, 2);
        let summary = config.to_string();
        for line in [
            format!("solver.method = {}", s.method.name()),
            format!("solver.mats_tol = {}", fmt_g17(s.mats_tol)),
            format!("solver.mats_max_iter = {}", s.mats_max_iter),
            format!("solver.mix = {}", fmt_g17(s.mix)),
            format!("solver.anderson = {}", s.anderson),
            format!("solver.start_tol = {}", fmt_g17(s.start_tol)),
            format!("solver.start_max_iter = {}", s.start_max_iter),
            format!("solver.step_tol = {}", fmt_g17(s.step_tol)),
            format!("solver.step_max_iter = {}", s.step_max_iter),
            format!("solver.step_mix = {}", fmt_g17(s.step_mix)),
            format!("solver.residual_tol = {}", fmt_g17(s.residual_tol)),
            "solver.residual_stride = 3".to_string(),
            "solver.step_anderson = 2".to_string(),
        ] {
            assert!(
                summary.lines().any(|l| l == line),
                "{line} missing from {summary}"
            );
        }
        let echoed = [
            "solver.method = ",
            "solver.mats_tol = ",
            "solver.mats_max_iter = ",
            "solver.mix = ",
            "solver.anderson = ",
            "solver.start_tol = ",
            "solver.start_max_iter = ",
            "solver.step_tol = ",
            "solver.step_max_iter = ",
            "solver.step_mix = ",
            "solver.residual_tol = ",
            "solver.residual_stride = ",
            "solver.step_anderson = ",
        ];
        let rest = |config: &Config| -> Vec<String> {
            config
                .to_string()
                .lines()
                .filter(|line| !echoed.iter().any(|key| line.starts_with(key)))
                .map(String::from)
                .collect()
        };
        assert_eq!(rest(&config), rest(&ok(MINIMAL)));
    }

    /// `solver.method` accepts the three names and reports other values.
    #[test]
    fn method_names() {
        for method in MatsubaraSolver::ALL {
            let text = format!("{MINIMAL}method = \"{}\"\n", method.name());
            assert_eq!(ok(&text).solver.method, method);
        }
        let cases = [
            (
                "method = \"direct\"",
                "expected one of fixpoint, cg, fourier, found \"direct\"",
            ),
            ("method = 1", "expected string, found integer"),
        ];
        for (line, message) in cases {
            let diags = errs(&format!("{MINIMAL}{line}\n"));
            assert_eq!(diags, vec![Diag::at("solver.method", 9, message)], "{line}");
        }
    }

    /// `solver.mode` accepts the two names, defaults to the self-consistent
    /// loops and reports other values.
    #[test]
    fn mode_names() {
        assert_eq!(ok(MINIMAL).solver.mode, Mode::SelfConsistent);
        for mode in Mode::ALL {
            let text = format!("{MINIMAL}mode = \"{}\"\n", mode.name());
            assert_eq!(ok(&text).solver.mode, mode);
        }
        let cases = [
            (
                "mode = \"linear\"",
                "expected one of self-consistent, one-shot, found \"linear\"",
            ),
            ("mode = 1", "expected string, found integer"),
        ];
        for (line, message) in cases {
            let diags = errs(&format!("{MINIMAL}{line}\n"));
            assert_eq!(diags, vec![Diag::at("solver.mode", 9, message)], "{line}");
        }
    }

    /// The iteration controls reject zero, negative and out-of-range values.
    #[test]
    fn control_range_errors() {
        // (line appended after MINIMAL, path, message)
        let cases = [
            (
                "mats_tol = 0.0",
                "solver.mats_tol",
                "expected a float > 0, found 0",
            ),
            (
                "start_tol = -1",
                "solver.start_tol",
                "expected a float > 0, found -1",
            ),
            (
                "step_tol = 0",
                "solver.step_tol",
                "expected a float > 0, found 0",
            ),
            (
                "residual_tol = 0.0",
                "solver.residual_tol",
                "expected a float > 0, found 0",
            ),
            (
                "mats_max_iter = 0",
                "solver.mats_max_iter",
                "expected an integer >= 1, found 0",
            ),
            (
                "start_max_iter = 0",
                "solver.start_max_iter",
                "expected an integer >= 1, found 0",
            ),
            (
                "step_max_iter = 0",
                "solver.step_max_iter",
                "expected an integer >= 1, found 0",
            ),
            (
                "mix = 0.0",
                "solver.mix",
                "expected a float in (0, 1], found 0",
            ),
            (
                "mix = 1.5",
                "solver.mix",
                "expected a float in (0, 1], found 1.5",
            ),
            (
                "step_mix = 0",
                "solver.step_mix",
                "expected a float in (0, 1], found 0",
            ),
            ("mix = \"x\"", "solver.mix", "expected float, found string"),
            (
                "anderson = -1",
                "solver.anderson",
                "expected an integer >= 0, found -1",
            ),
            (
                "anderson = 2.5",
                "solver.anderson",
                "expected integer, found float",
            ),
            (
                "anderson = \"5\"",
                "solver.anderson",
                "expected integer, found string",
            ),
            (
                "residual_stride = -1",
                "solver.residual_stride",
                "expected an integer >= 0, found -1",
            ),
            (
                "step_anderson = -1",
                "solver.step_anderson",
                "expected an integer >= 0, found -1",
            ),
        ];
        for (line, path, message) in cases {
            let diags = errs(&format!("{MINIMAL}{line}\n"));
            assert_eq!(diags, vec![Diag::at(path, 9, message)], "{line}");
        }
    }

    /// The grid must fit the solver order: `nt >= order` and `ntau` even
    /// and at least `min_ntau()`; the diagnostics point at the keys.
    #[test]
    fn grid_must_fit_the_solver_order() {
        // MINIMAL has order = 5, so nt >= 5 and ntau >= 6.
        let cases = [
            (
                "nt = 200",
                "nt = 4",
                "solver.nt",
                4,
                "expected an integer >= order (5), found 4",
            ),
            (
                "ntau = 200",
                "ntau = 201",
                "solver.ntau",
                5,
                "expected an even integer >= 6, found 201",
            ),
            (
                "ntau = 200",
                "ntau = 4",
                "solver.ntau",
                5,
                "expected an even integer >= 6, found 4",
            ),
        ];
        for (from, to, path, line, message) in cases {
            let diags = errs(&MINIMAL.replace(from, to));
            assert_eq!(diags, vec![Diag::at(path, line, message)], "{to}");
        }
        // both violations are reported together
        let diags = errs(
            &MINIMAL
                .replace("nt = 200", "nt = 1")
                .replace("ntau = 200", "ntau = 5"),
        );
        assert_eq!(
            diags,
            vec![
                Diag::at("solver.nt", 4, "expected an integer >= order (5), found 1"),
                Diag::at("solver.ntau", 5, "expected an even integer >= 6, found 5"),
            ]
        );
        // the smallest grids: ntau = 4 serves the orders 1 to 4, order 5 needs 6
        for (order, ntau) in [(1, 4), (4, 4), (5, 6)] {
            let text = format!(
                "[cluster]\n\n[solver]\nnt = {order}\nntau = {ntau}\ntmax = 1.0\nbeta = 1.0\norder = {order}\n"
            );
            assert_eq!(ok(&text).solver.min_ntau(), ntau);
        }
    }

    /// The grid check sees the merged values: a preset may invalidate the
    /// grid of a valid base file, and its line is reported; a preset that
    /// is not selected does not.
    #[test]
    fn grid_check_sees_the_merged_values() {
        let text = format!("{MINIMAL}[profile.quick.solver]\nntau = 203\n");
        assert_eq!(
            errs(&text),
            vec![Diag::at(
                "solver.ntau",
                10,
                "expected an even integer >= 6, found 203"
            )]
        );
        let text = format!("{MINIMAL}[profile.release.solver]\nntau = 203\n");
        assert_eq!(resolve_text(&text).unwrap().solver.ntau, 200);
        assert_eq!(
            with_named(&text, "release", &Overrides::default()).unwrap_err()[0].path,
            "solver.ntau"
        ); // a preset may also repair the grid: order 5 needs ntau >= 6
        let text = "[cluster]\n\n[solver]\nnt = 200\nntau = 201\ntmax = 5.0\nbeta = 10.0\norder = 5\n[profile.quick.solver]\nntau = 6\n";
        assert_eq!(resolve_text(text).unwrap().solver.ntau, 6);
    }

    /// V8 (c): the direction of the field has the dimension of the model
    /// (the lattice vectors, the key vectors of a cluster) and is not
    /// zero; under a table of samples the width of the pulse is neither
    /// required nor checked.
    #[test]
    fn field_axis_is_checked() {
        let lattice = "[lattice]\nnk = [2]\nu = [1.0]\n";
        let solver = "\n[solver]\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\norder = 5\n";
        let field = |keys: &str| format!("{lattice}[lattice.field]\n{keys}\n{solver}");
        let pulse = "e0 = 1.0\nomega = 8.0\nt0 = 1.0\nwidth = 0.5\n";
        let diags =
            resolve_as(&field(&format!("{pulse}axis = [1.0, 0.0]")), Model::Lattice).unwrap_err();
        assert_eq!(
            (diags.len(), diags[0].path.as_str(), diags[0].line),
            (1, "lattice.field.axis", Some(9)),
            "{diags:?}"
        );
        assert!(
            diags[0]
                .message
                .contains("expected 1 component(s), the dimension of the model, found 2"),
            "{diags:?}"
        );
        let diags =
            resolve_as(&field(&format!("{pulse}axis = [0.0]")), Model::Lattice).unwrap_err();
        assert!(
            diags.len() == 1
                && diags[0]
                    .message
                    .contains("expected a direction that is not zero"),
            "{diags:?}"
        );
        // a table: no width, no check of it
        resolve_as(
            &field("table = [{ t = 0.0, e = 0.0 }, { t = 1.0, e = 1.0 }]\naxis = [1.0]\n"),
            Model::Lattice,
        )
        .unwrap();
        // the dimension of a cluster is the length of its key vectors
        let text = format!(
            "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, t = -1.0, r = [1, 0] }}]\nu = [0.0, 0.0]\n\
             [cluster.field]\n{pulse}axis = [1.0]\n{SOLVER_TABLE}"
        );
        let diags = resolve_as(&text, Model::Cluster).unwrap_err();
        assert_eq!(
            (diags.len(), diags[0].path.as_str(), diags[0].line),
            (1, "cluster.field.axis", Some(10)),
            "{diags:?}"
        );
        assert!(
            diags[0]
                .message
                .contains("expected 2 component(s), the dimension of the model, found 1"),
            "{diags:?}"
        );
    }

    /// The drives and the field of the merged instance are checked against
    /// the grid: a ramp that ends after `tmax`, a step after `tmax`, a
    /// negative `t0` and a field without a positive width are reported at
    /// the lines of the merged values; a preset that shortens `tmax`
    /// under a ramp of the base file makes the drive leave the grid.
    #[test]
    fn drives_and_field_are_checked_against_the_grid() {
        let errors = |text: &str| resolve_as(text, Model::Lattice).unwrap_err();
        let lattice = "[lattice]\nnk = [2]\nu = [1.0]\n";
        let solver = "\n[solver]\nnt = 200\nntau = 200\ntmax = 5.0\nbeta = 10.0\norder = 5\n";
        let ramp = |t0: &str, t1: &str| {
            format!(
                "[[lattice.drive]]\ntarget = \"u.0\"\nv1 = 2.0\nt0 = {t0}\nt1 = {t1}\nshape = \"linear\"\n"
            )
        };
        let diags = errors(&format!("{lattice}{}{solver}", ramp("1.0", "6.0")));
        assert_eq!(diags.len(), 1, "{diags:?}");
        assert_eq!(
            (diags[0].path.as_str(), diags[0].line),
            ("lattice.drive.0.t1", Some(8))
        );
        assert!(
            diags[0].message.contains("expected t1 <= tmax"),
            "{diags:?}"
        );
        let diags = errors(&format!(
            "{lattice}[[lattice.drive]]\ntarget = \"u.0\"\nv1 = 2.0\nt0 = 6.0\n{solver}"
        ));
        assert_eq!(
            (diags.len(), diags[0].path.as_str(), diags[0].line),
            (1, "lattice.drive.0.t0", Some(7))
        );
        let diags = errors(&format!("{lattice}{}{solver}", ramp("-0.5", "1.0")));
        assert_eq!(
            (diags.len(), diags[0].path.as_str(), diags[0].line),
            (1, "lattice.drive.0.t0", Some(7))
        );
        let diags = errors(&format!(
            "{lattice}[lattice.field]\ne0 = 1.0\nomega = 8.0\nt0 = 1.0\nwidth = 0.0\n{solver}"
        ));
        assert_eq!(
            (diags.len(), diags[0].path.as_str(), diags[0].line),
            (1, "lattice.field.width", Some(8))
        );
        // inside the grid: a ramp up to `tmax` and a step at `tmax`
        resolve_as(
            &format!(
                "{lattice}{}[[lattice.drive]]\ntarget = \"mu\"\nv1 = 1.0\nt0 = 5.0\n{solver}",
                ramp("0.0", "5.0")
            ),
            Model::Lattice,
        )
        .unwrap();
        // the quick preset is selected by default and shortens `tmax`
        let diags = errors(&format!(
            "{lattice}{}{solver}\n[profile.quick.solver]\ntmax = 1.0\n",
            ramp("1.0", "4.0")
        ));
        assert_eq!(
            (diags.len(), diags[0].path.as_str(), diags[0].line),
            (1, "lattice.drive.0.t1", Some(8))
        );
    }

    /// The `[observables]` table resolves with its parameters and the
    /// summary lists it; nothing is enabled by default and the empty
    /// list is allowed.
    #[test]
    fn observables_resolve_and_summarize() {
        let config = ok(MINIMAL);
        assert!(config.observables.list.is_empty());
        assert!(!config.to_string().contains("observables"));
        let text = format!(
            "{MINIMAL}[observables]\nlist = [\"spin_density\", \"ldos\"]\n\
             [observables.ldos]\nt = [100, 120]\nwindow = 40\nnfft = 512\nomega_max = 8\n\
             window_shape = \"rect\"\n"
        );
        let config = ok(&text);
        let names: Vec<&str> = config
            .observables
            .list
            .iter()
            .map(|spec| spec.kind.name())
            .collect();
        assert_eq!(names, ["spin_density", "ldos"]);
        assert!(config.to_string().ends_with(
            "output.dir = out\nobservables = spin_density ldos\nobservables.ldos.t = 100 120\n\
             observables.ldos.window = 40\nobservables.ldos.nfft = 512\n\
             observables.ldos.window_shape = rect\nobservables.ldos.omega_max = 8\n"
        ));
        let text = format!("{MINIMAL}[observables]\nlist = []\n");
        assert!(ok(&text).observables.list.is_empty());
    }

    /// The checks against the grid and the model: the probe step outside
    /// the window, an observable of another model, a k point and a
    /// site-orbital out of range, at the lines of the values (the
    /// momentum-resolved spectra take several orbitals since V6b).
    #[test]
    fn observables_range_and_model_errors() {
        let text = format!(
            "{MINIMAL}[observables]\nlist = [\"ldos\", \"momentum_density\"]\n\
             [observables.ldos]\nt = [5]\nwindow = 40\nnfft = 128\n"
        );
        let texts: Vec<String> = errs(&text).iter().map(|d| d.to_string()).collect();
        assert_eq!(
            texts,
            [
                "observables.ldos.t.0 (line 12): expected an integer in 40..=160, found 5",
                "observables.list.1 (line 10): not defined for the cluster table",
            ]
        );
        let two_orbitals = "[lattice]\nnk = [2]\nbasis = [[0.0], [0.5]]\n\
                           [solver]\nnt = 20\nntau = 8\ntmax = 1.0\nbeta = 5.0\norder = 2\n\
                           [observables]\nlist = [\"tr_arpes\"]\n[observables.tr_arpes]\n\
                           t = [10]\nwindow = 4\nnfft = 16\nk = [0, 2]\norbs = [0, 2]\n";
        let texts: Vec<String> = resolve_as(two_orbitals, Model::Lattice)
            .unwrap_err()
            .iter()
            .map(|d| d.to_string())
            .collect();
        assert_eq!(
            texts,
            [
                "observables.tr_arpes.k.1 (line 16): k point 2 out of range: the model has 2 k point(s)",
                "observables.tr_arpes.orbs.1 (line 17): site-orbital 2 out of range: the model has 2 site-orbital(s)"
            ]
        );
        let one_orbital = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                          [solver]\nnt = 20\nntau = 8\ntmax = 1.0\nbeta = 5.0\norder = 2\n\
                          [observables]\nlist = [\"tr_arpes\"]\n[observables.tr_arpes]\n\
                          t = [10]\nwindow = 4\nnfft = 16\nk = [0, 2]\n";
        let texts: Vec<String> = resolve_as(one_orbital, Model::Lattice)
            .unwrap_err()
            .iter()
            .map(|d| d.to_string())
            .collect();
        assert_eq!(
            texts,
            [
                "observables.tr_arpes.k.1 (line 16): k point 2 out of range: the model has 2 k point(s)"
            ]
        );
        // the optical response: a probe step that holds the window but
        // lies below the solver order is rejected
        let optical = "[lattice]\nnk = [2]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\n\
                       [solver]\nnt = 20\nntau = 8\ntmax = 1.0\nbeta = 5.0\norder = 4\n\
                       [observables]\nlist = [\"optical_conductivity\"]\n\
                       [observables.optical_conductivity]\nt = [2, 10]\nwindow = 2\nnfft = 16\n";
        let texts: Vec<String> = resolve_as(optical, Model::Lattice)
            .unwrap_err()
            .iter()
            .map(|d| d.to_string())
            .collect();
        assert_eq!(
            texts,
            [
                "observables.optical_conductivity.t.0 (line 13): expected an integer in 4..=18, found 2"
            ]
        );
    }

    /// The keys of `optical_conductivity` against the model (V11 of the
    /// v4 plan): the axes below the dimension of a lattice; on a cluster
    /// or a Kanamori table the key `axis` is required, every hopping
    /// carries its key vector `r`, and the axes stay below the number of
    /// components of the key vectors; a cluster without hoppings has no
    /// current and takes any axis.
    #[test]
    fn optical_axes_against_the_model() {
        const OPTICS: &str = "[observables]\nlist = [\"optical_conductivity\"]\n\
                             [observables.optical_conductivity]\nt = [10]\nwindow = 4\nnfft = 64\n";
        let texts = |text: &str, model: Model| -> Vec<String> {
            resolve_as(text, model)
                .err()
                .unwrap_or_default()
                .iter()
                .map(|d| d.to_string())
                .collect()
        };
        // a lattice of one dimension
        let chain = format!(
            "[lattice]\nnk = [2]\nhopping = [{{ oi = 0, oj = 0, r = [1], t = -1.0 }}]\n\
             {SOLVER_TABLE}{OPTICS}"
        );
        assert!(texts(&chain, Model::Lattice).is_empty());
        assert_eq!(
            texts(&format!("{chain}axis = 1\n"), Model::Lattice),
            [
                "observables.optical_conductivity.axis (line 16): expected an integer in 0..=0, found 1: the lattice has 1 dimension(s)"
            ]
        );
        // a cluster of two sites: the hopping with or without its key
        // vector, the key `axis` present or absent
        let dimer = |r: &str, axis: &str| {
            format!(
                "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, {r}t = -0.6 }}]\n\
                 {SOLVER_TABLE}{OPTICS}{axis}"
            )
        };
        assert_eq!(
            texts(&dimer("r = [1], ", ""), Model::Cluster),
            ["observables.optical_conductivity.axis: missing required key"]
        );
        assert_eq!(
            texts(&dimer("", "axis = [0]\n"), Model::Cluster),
            [
                "cluster.hopping.0: the observable `optical_conductivity` needs the key vector `r` of the hopping"
            ]
        );
        assert_eq!(
            texts(&dimer("r = [1], ", "axis = [1]\n"), Model::Cluster),
            [
                "observables.optical_conductivity.axis (line 16): expected an integer in 0..=0, found 1: the key vectors of the hoppings have 1 Cartesian component(s)"
            ]
        );
        assert_eq!(
            texts(&dimer("r = [1, 0], ", "axis = [0, 2]\n"), Model::Cluster),
            [
                "observables.optical_conductivity.axis.1 (line 16): expected an integer in 0..=1, found 2: the key vectors of the hoppings have 2 Cartesian component(s)"
            ]
        );
        let ok = dimer("r = [1, 0], ", "axis = [0, 1]\n");
        assert!(texts(&ok, Model::Cluster).is_empty());
        let config = resolve_as(&ok, Model::Cluster).unwrap();
        assert_eq!(
            config.observables.list[0].optical.as_ref().unwrap().axes,
            [0, 1]
        );
        // the Kanamori table follows the rule of the cluster
        let kanamori = format!(
            "[kanamori]\nsites = 2\norbitals = 1\nu = [1.0, 1.0]\n\
             hopping = [{{ i = 0, j = 1, r = [1], t = -0.6 }}]\n{SOLVER_TABLE}{OPTICS}"
        );
        assert_eq!(
            texts(&kanamori, Model::Kanamori),
            ["observables.optical_conductivity.axis: missing required key"]
        );
        assert!(texts(&format!("{kanamori}axis = [0]\n"), Model::Kanamori).is_empty());
        // a cluster without hoppings has no current: any axis
        let atom = format!("[cluster]\nsites = 2\n{SOLVER_TABLE}{OPTICS}axis = [3]\n");
        assert!(texts(&atom, Model::Cluster).is_empty());
    }

    /// The level of the optical response against the solver (V14 of the
    /// v4 plan): the conserving response is refused in the one-shot mode
    /// and together with `drude = true`, the amplitude `eps` belongs to the
    /// conserving level alone, and a probe step of the conserving response
    /// keeps its sources out of the start-up block
    /// (`t >= window + order + 1`); the diagnostics point at the lines of
    /// the merged values.
    #[test]
    fn optical_response_against_the_solver() {
        const OPTICS: &str = "[observables]\nlist = [\"optical_conductivity\"]\n\
                             [observables.optical_conductivity]\nt = [10]\nwindow = 4\nnfft = 64\n";
        let texts = |text: &str| -> Vec<String> {
            resolve_as(text, Model::Cluster)
                .err()
                .unwrap_or_default()
                .iter()
                .map(|d| d.to_string())
                .collect()
        };
        let dimer = |solver: &str, tail: &str| {
            format!(
                "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, r = [1], t = -0.6 }}]\n{solver}{OPTICS}{tail}"
            )
        };
        // the one-shot mode
        assert_eq!(
            texts(&dimer(
                &format!("{SOLVER_TABLE}mode = \"one-shot\"\n"),
                "axis = [0]\nresponse = \"conserving\"\n"
            )),
            [
                "observables.optical_conductivity.response (line 18): the conserving response is defined in the self-consistent mode alone (solver.mode = \"self-consistent\")"
            ]
        );
        // the Drude estimate
        assert_eq!(
            texts(&dimer(
                SOLVER_TABLE,
                "axis = [0]\nresponse = \"conserving\"\ndrude = true\n"
            )),
            [
                "observables.optical_conductivity.drude (line 18): the Drude estimate needs the response over the whole history and is not defined at the conserving level"
            ]
        );
        // the amplitude at the bubble level
        assert_eq!(
            texts(&dimer(SOLVER_TABLE, "axis = [0]\neps = 0.5\n")),
            [
                "observables.optical_conductivity.eps (line 17): the key is defined for `response = \"conserving\"` alone"
            ]
        );
        // a probe step whose sources would enter the start-up block: the
        // step 9 is below `window + order + 1 = 10` at the conserving
        // level and accepted at the bubble level
        let step = |tail: &str| {
            format!(
                "[cluster]\nsites = 2\nhopping = [{{ i = 0, j = 1, r = [1], t = -0.6 }}]\n{SOLVER_TABLE}{}{tail}",
                OPTICS.replace("t = [10]", "t = [9]")
            )
        };
        assert_eq!(
            texts(&step("axis = [0]\nresponse = \"conserving\"\n")),
            [
                "observables.optical_conductivity.t.0 (line 13): expected an integer in 10..=196, found 9"
            ]
        );
        assert!(texts(&step("axis = [0]\n")).is_empty());
        // accepted: the level and its amplitude reach the configuration
        let ok = dimer(
            SOLVER_TABLE,
            "axis = [0]\nresponse = \"conserving\"\neps = 0.5\n",
        );
        assert!(texts(&ok).is_empty());
        let config = resolve_as(&ok, Model::Cluster).unwrap();
        let optical = config.observables.list[0].optical.as_ref().unwrap();
        assert_eq!(optical.response, Response::Conserving);
        assert_eq!(optical.eps, 0.5);
    }

    /// The 1-based line of the first row of `text` that starts with
    /// `prefix`.
    fn line_of(text: &str, prefix: &str) -> usize {
        text.lines()
            .position(|row| row.starts_with(prefix))
            .unwrap()
            + 1
    }

    /// The diagnostics of `text` resolved as `model`, as strings.
    fn diag_texts(text: &str, model: Model) -> Vec<String> {
        resolve_as(text, model)
            .err()
            .unwrap_or_default()
            .iter()
            .map(|d| d.to_string())
            .collect()
    }

    /// V15 of the v5 plan: a numeric array may mix integer and float
    /// literals; an integer literal reads as a float in a float array and
    /// a float literal in an integer array is reported at its element.
    #[test]
    fn numeric_arrays_mix_integer_and_float_literals() {
        let text = format!("[cluster]\nsites = 2\nu = [0.0, 1]\nonsite = [0, 0.5]\n{SOLVER_TABLE}");
        let cluster = resolve_as(&text, Model::Cluster).unwrap().cluster.unwrap();
        assert_eq!(cluster.u, vec![0.0, 1.0]);
        assert_eq!(cluster.onsite, vec![0.0, 0.5]);
        let text = format!("[lattice]\nnk = [8.0, 8]\nu = [1.0]\n{SOLVER_TABLE}");
        assert_eq!(
            diag_texts(&text, Model::Lattice),
            ["lattice.nk.0: expected integer, found float"]
        );
    }

    /// V15 of the v5 plan refused the conserving response on a phonon
    /// table, whose run wrote no optical file; V19 defines it there:
    /// both phonon tables take the level, with the rules of the
    /// electronic tables.
    #[test]
    fn conserving_response_takes_the_phonon_tables() {
        let optics = "[observables]\nlist = [\"optical_conductivity\"]\n\
                      [observables.optical_conductivity]\nt = [10]\nwindow = 4\nnfft = 64\n";
        for (model, table) in [
            (Model::Holstein, "[holstein]\nnk = [4]\ng = 0.2\n"),
            (
                Model::HubbardHolstein,
                "[hubbard-holstein]\nnk = [4]\ng = 0.2\nu = [1.0]\n",
            ),
        ] {
            let text = format!("{table}{SOLVER_TABLE}{optics}response = \"conserving\"\n");
            assert!(diag_texts(&text, model).is_empty());
            let config = resolve_as(&text, model).unwrap();
            let optical = config.observables.list[0].optical.as_ref().unwrap();
            assert_eq!(optical.response, Response::Conserving);
            // the one-shot mode is refused, as on the electronic tables
            let one_shot = format!(
                "{table}{SOLVER_TABLE}mode = \"one-shot\"\n{optics}response = \"conserving\"\n"
            );
            assert_eq!(
                diag_texts(&one_shot, model),
                [format!(
                    "observables.optical_conductivity.response (line {}): the conserving response is defined in the self-consistent mode alone (solver.mode = \"self-consistent\")",
                    line_of(&one_shot, "response")
                )]
            );
            assert!(diag_texts(&format!("{table}{SOLVER_TABLE}{optics}"), model).is_empty());
        }
    }

    /// V15 of the v5 plan: a cluster or a Kanamori table with more than
    /// `MAX_SPIN_ORBITALS` spin-orbitals is reported on the merged
    /// instance at the line of `sites` (of `orbitals` for one site), also
    /// when a preset raises the size; the maximum itself is accepted.
    #[test]
    fn cluster_size_is_checked_on_the_merged_instance() {
        for (model, table, key, n) in [
            (Model::Cluster, "[cluster]\nsites = 13\n", "sites", 26),
            (
                Model::Kanamori,
                "[kanamori]\nsites = 7\norbitals = 2\n",
                "sites",
                28,
            ),
            (
                Model::Cluster,
                "[cluster]\nsites = 1\norbitals = 13\n",
                "orbitals",
                26,
            ),
        ] {
            let name = model.name();
            let text = format!("{table}{SOLVER_TABLE}");
            assert_eq!(
                diag_texts(&text, model),
                [format!(
                    "{name}.{key} (line {}): expected at most {MAX_SPIN_ORBITALS} spin-orbitals (2 x sites x orbitals), found {n}",
                    line_of(&text, key)
                )],
                "{name}"
            );
        }
        // a preset raises the size of the base file: the line is the one
        // of the preset
        let text = format!("{MINIMAL}[profile.quick.cluster]\nsites = 13\n");
        let diags = with_named(&text, "quick", &Overrides::default()).unwrap_err();
        assert_eq!(
            diags.iter().map(|d| d.to_string()).collect::<Vec<_>>(),
            [format!(
                "cluster.sites (line {}): expected at most {MAX_SPIN_ORBITALS} spin-orbitals (2 x sites x orbitals), found 26",
                line_of(&text, "sites")
            )]
        );
        resolve_as(
            &format!("[cluster]\nsites = 12\n{SOLVER_TABLE}"),
            Model::Cluster,
        )
        .unwrap();
    }

    /// V34 of the v5 plan: a profile may override the lists of a table of
    /// several site-orbitals and add a hopping between its orbitals. The
    /// checks that need the sizes or the other keys are those of the
    /// merged instance: an override of the wrong length is reported when
    /// its profile is selected, at the line of the profile, and not when
    /// it is not.
    #[test]
    fn a_profile_may_override_the_lists_of_several_site_orbitals() {
        let named = |text: &str, model: Model| {
            resolve(
                &parse(text).unwrap(),
                model,
                Preset::Named("release".to_string()),
                &Overrides::default(),
            )
        };
        // the lattice of two orbitals: the list of `u` and a hopping
        // between the orbitals of a cell
        let text = format!(
            "[lattice]\nnk = [2]\norbitals = 2\nu = [1.0, 1.0]\n{SOLVER_TABLE}\
             [profile.release.lattice]\nu = [2.0, 2.0]\n\
             hopping = [{{ oi = 0, oj = 1, r = [0], t = -0.5 }}]\n"
        );
        let config = named(&text, Model::Lattice).unwrap();
        let lattice = config.lattice.as_ref().unwrap();
        assert_eq!(lattice.u, [2.0, 2.0]);
        assert_eq!(lattice.hopping.len(), 1);
        // the cluster of two orbitals: the list of `u` and a bond between
        // the orbitals
        let text = format!(
            "[cluster]\nsites = 1\norbitals = 2\nu = [1.0, 1.0]\n{SOLVER_TABLE}\
             [profile.release.cluster]\nu = [2.0, 2.0]\n\
             v = [{{ i = 0, j = 1, v = 0.5 }}]\n"
        );
        let config = named(&text, Model::Cluster).unwrap();
        assert_eq!(config.cluster.as_ref().unwrap().u, [2.0, 2.0]);
        // the override of the wrong length: reported on the merged
        // instance when the profile is selected, at the line of the
        // profile, and not when it is not
        let text = format!(
            "[lattice]\nnk = [2]\norbitals = 2\nu = [1.0, 1.0]\n{SOLVER_TABLE}\
             [profile.release.lattice]\nu = [2.0, 2.0, 2.0]\n"
        );
        let diags = named(&text, Model::Lattice).unwrap_err();
        assert_eq!(
            diags.iter().map(|d| d.to_string()).collect::<Vec<_>>(),
            [format!(
                "lattice.u (line {}): expected 2 entries, found 3",
                line_of(&text, "u = [2.0, 2.0, 2.0]")
            )]
        );
        resolve_as(&text, Model::Lattice).unwrap();
    }
    /// V15 of the v5 plan: a coupling takes one drive; a drive whose
    /// target repeats that of an earlier drive is reported at the line of
    /// its `target`, and distinct targets are not.
    #[test]
    fn a_repeated_drive_target_is_reported() {
        let drive = |target: &str, v1: f64| {
            format!("[[cluster.drive]]\ntarget = \"{target}\"\nv1 = {v1}\nt0 = 0.0\n")
        };
        let text = format!(
            "[cluster]\nsites = 2\nu = [0.0, 0.0]\n{}{}{}{SOLVER_TABLE}",
            drive("u.0", 2.0),
            drive("u.1", 2.0),
            drive("u.0", 1.0)
        );
        // the third drive: two blocks of four rows below the first header
        assert_eq!(
            diag_texts(&text, Model::Cluster),
            [format!(
                "cluster.drive.2.target (line {}): drive 2 repeats the target of drive 0: a coupling takes one drive",
                line_of(&text, "[[cluster.drive]]") + 9
            )]
        );
        let ok = format!(
            "[cluster]\nsites = 2\nu = [0.0, 0.0]\n{}{}{SOLVER_TABLE}",
            drive("u.0", 2.0),
            drive("u.1", 2.0)
        );
        assert!(diag_texts(&ok, Model::Cluster).is_empty());
    }

    /// V24: the Kanamori lists of a lattice table: the approximations that
    /// take the on-site `U` alone, a bond `v`, the phonon tables and the
    /// total double occupancy are refused under them, and the cell must
    /// fit a cluster; lists at zero are inert, as in the model.
    #[test]
    fn lattice_kanamori_combinations_are_reported() {
        let lists =
            "[lattice]\nnk = [2]\norbitals = 2\nu = [2.0, 2.0]\nup = [1.2, 1.2]\nj = [0.3, 0.3]\n";
        // the approximations that take the on-site `U` alone
        for name in ["toa", "flex"] {
            let diags = resolve_as(
                &format!("{lists}approximation = \"{name}\"\n{SOLVER_TABLE}"),
                Model::Lattice,
            )
            .unwrap_err();
            assert_eq!(
                (diags.len(), diags[0].path.as_str(), diags[0].line),
                (1, "lattice.up", Some(line_of(lists, "up = "))),
                "{diags:?}"
            );
            assert!(
                diags[0].message.contains(&format!(
                    "approximation \"{name}\" takes the on-site U alone: the lattice has Kanamori lists"
                )),
                "{diags:?}"
            );
        }
        // the five approximations of the lists resolve
        for name in ["hf", "2b", "gw", "tpp", "tph"] {
            let config = resolve_as(
                &format!("{lists}approximation = \"{name}\"\n{SOLVER_TABLE}"),
                Model::Lattice,
            )
            .unwrap();
            assert_eq!(config.approximation(), name);
            assert!(
                config
                    .lattice
                    .as_ref()
                    .unwrap()
                    .lattice()
                    .unwrap()
                    .has_kanamori()
            );
        }
        // lists at zero are inert: `toa` takes the lattice
        let zeros = "[lattice]\nnk = [2]\norbitals = 2\nu = [2.0, 2.0]\nup = [0.0, 0.0]\nj = [0.0, 0.0]\napproximation = \"toa\"\n";
        resolve_as(&format!("{zeros}{SOLVER_TABLE}"), Model::Lattice).unwrap();
        // a non-local bond
        let text = format!("{lists}v = [{{ oi = 0, oj = 0, r = [1], v = 0.5 }}]\n{SOLVER_TABLE}");
        let diags = resolve_as(&text, Model::Lattice).unwrap_err();
        assert!(
            diags.len() == 1
                && diags[0].path == "lattice.v"
                && diags[0]
                    .message
                    .contains("the Kanamori lists of the lattice take no non-local V bond"),
            "{diags:?}"
        );
        // the total double occupancy
        let text =
            format!("{lists}[observables]\nlist = [\"double_occupancy_total\"]\n{SOLVER_TABLE}");
        let diags = resolve_as(&text, Model::Lattice).unwrap_err();
        assert!(
            diags.len() == 1
                && diags[0].path == "observables.list.0"
                && diags[0]
                    .message
                    .contains("not available with the Kanamori lists of the lattice"),
            "{diags:?}"
        );
        // a phonon table
        let text = "[hubbard-holstein]\nnk = [2]\norbitals = 2\nu = [2.0, 2.0]\nup = [1.2, 1.2]\nj = [0.3, 0.3]\ng = 0.3\n";
        let diags =
            resolve_as(&format!("{text}{SOLVER_TABLE}"), Model::HubbardHolstein).unwrap_err();
        assert!(
            diags.len() == 1
                && diags[0].path == "hubbard-holstein.up"
                && diags[0]
                    .message
                    .contains("the phonon tables take no Kanamori lists"),
            "{diags:?}"
        );
        // the cell must fit a cluster: 13 orbitals under the lists
        let thirteen = |value: &str| [value; 13].join(", ");
        let big = format!(
            "[lattice]\nnk = [2]\norbitals = 13\nu = [{}]\nup = [{}]\nj = [{}]\n",
            thirteen("2.0"),
            thirteen("1.2"),
            thirteen("0.3")
        );
        let diags = resolve_as(&format!("{big}{SOLVER_TABLE}"), Model::Lattice).unwrap_err();
        assert!(
            diags.len() == 1
                && diags[0].path == "lattice.orbitals"
                && diags[0].message.contains(
                    "expected at most 24 spin-orbitals in a cell under the Kanamori lists (2 x sites x orbitals), found 26"
                ),
            "{diags:?}"
        );
        // the same cell without the lists needs no cluster
        let plain = format!(
            "[lattice]\nnk = [2]\norbitals = 13\nu = [{}]\n",
            thirteen("2.0")
        );
        resolve_as(&format!("{plain}{SOLVER_TABLE}"), Model::Lattice).unwrap();
    }
}
