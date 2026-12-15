//
// Project : QuYuan (曲院)
// File    : src/run/memory.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the peak memory of a run, estimated from its configuration
//

//! The peak memory a run keeps, from the configuration alone: the binary
//! prints it in its summary (`memory.*`, in gigabytes) and warns when it
//! exceeds the budget (`--memory-budget`, else the memory available on
//! the machine); the warning never stops a run.
//!
//! *Remarks* : *What is counted*
//!
//! One contour of a block `s x s` (the four stored components of a
//! `ContourGreen`) takes `16 s^2 B` bytes, a `Complex` being `16` bytes,
//! with `B = (nt + 1) (nt + 2) + (ntau + 1) (nt + 2)` blocks. The peak is
//! the largest of the stages of a run, a stage being the sum of what is
//! alive there: the two-time objects of the approximation and of the
//! driver, and the workspaces of the solvers, one `DysonWorkspace` per
//! chunk of the blocks of a solve (V23b of the v5 plan) and the
//! `Vie2Workspace`s of the ladders, by the fields of the library; the
//! process itself comes as the constant
//! `PROCESS`. Not counted: the one-time records (`Sigma^HF` and the
//! vertices, a `(nt + 2)`th of a contour), the two contours of a
//! residual under `--diagnostics`, and the frequency-domain seed of the
//! Matsubara stage of the ladders, about `38 (ntau + 1) s^2` complex at
//! the fixed-point method (the allocation fills every contour, so the
//! seed comes on top of all of them): `1` to `40` MB on the cases of the
//! calibration, `docs/acceptance/v5-index.md`, section 4, which holds
//! the measured peaks against the estimates.
//!
//! *Remarks* : *The stages*
//!
//! A *set* is a copy of the layout of `G`: the one block `d x d`,
//! `d = 2 x sites x orbitals`, of a cluster; per k point the two spin
//! blocks `n x n` of a lattice.
//!
//! 1. The main solve keeps `G`, `Sigma` and the buffer of the previous
//!    iterate (three sets), the objects of the approximation and the Dyson
//!    workspaces; the evaluation of the one-shot mode keeps `G0` in place
//!    of the buffer.
//! 2. The one-shot mode solves its base point first. The free propagator:
//!    `G0` and its zero self-energy, a fourth set beside the two of the
//!    run. A base point named by `solver.base`: the three sets of the
//!    solve of that approximation, `G0`, `Sigma` of the run and the
//!    objects of the base approximation (the ones of the main
//!    approximation come at its first evaluation, after).
//! 3. The probe solves of the conserving optical response (every table)
//!    keep `G` of the run and, on the grid of the probe (`nt` the last
//!    probe step with its window, a few steps more when the step of the
//!    run is not exact on it, the same `ntau`), the approximation built
//!    anew, its three sets and the Dyson workspaces; a lattice that takes
//!    the analytic kernel solves nothing, and no phonon table takes it.
//!
//! *Remarks* : *The objects of an approximation*
//!
//! Read from the constructors of `sigma`: allocated at the first
//! evaluation, kept until the approximation is dropped. A *boson* of size
//! `s` is one contour of a block `s x s` (per q point on a lattice); a
//! ladder is five bosons and one `Vie2Workspace`; the counts of the pair
//! bases come from the constructors of the bases. Per q point on a
//! lattice, per run on a cluster.
//!
//! | Table | Approximation | Objects |
//! |---|---|---|
//! | `cluster` | `hf` | none |
//! | | `2b` | 2 bosons `d` |
//! | | `gw` | one ladder `d` |
//! | | `tpp`, `tph` | one ladder `d`, of the pair basis of the `V` bonds with bonds |
//! | | `flex` | 2 bosons `d`, three ladders `d`, 2 sets |
//! | | `toa` | 10 bosons `d`, 2 sets |
//! | `kanamori` | `hf`, `2b` | none |
//! | | `gw` | one ladder `d` |
//! | | `tpp` | one ladder of the pairs a tuple creates |
//! | | `tph` | one ladder of the density pairs |
//! | | `tph-full` | one ladder of the full antisymmetrized kernel |
//! | | `toa` | 4 bosons of the basis of `tpp` and 4 of that of `tph-full`, 1 set |
//! | | `flex` | one ladder of each of those two bases, 1 set |
//! | `lattice` | `hf` | none |
//! | `lattice` | `2b` | 2 bosons `n` per chunk of k points (the polarization, V23b) and the lines of its step per k point and spin; 2 bosons and their lines more with `V` bonds (the screened interaction); 1 set for a basis of several positions; under the Kanamori lists (V24) that set alone, the second Born keeping no bosonic set (its closed objects a scratch of a chunk since V31, not counted) |
//! | | `gw` | 3 bosons `2n` per k point; 3 bosons `n` per chunk of k points (the polarization and the screened interaction, V23b) and the lines of the step records of the latter per `(q, spin)`; 1 set for a basis of several positions |
//! | | `tpp`, `tph` | 6 bosons `n`, one ladder per spin; 2 bosons `n` per chunk of `(q, spin)` blocks (the bubble and the screened ladder, V23b) and the lines of the step records of the latter per `(q, spin)`; with `V` bonds or the Kanamori lists (V24) 3 bosons of the pair basis, 2 per chunk of k points and the lines of its step records per k point; 1 set for a basis of several positions |
//! | | `flex` | the objects of `2b`, `gw`, `tpp` and `tph`, 2 more sets |
//! | | `toa` | the objects of `2b` and 2 bosons `n` per truncated ladder; 3 bosons `n` per chunk of each (the rung, the truncated ladder and the screened ladder, V23b) and the lines of the step records of the latter; 2 sets, and one per object for a basis of several positions |
//! | `holstein` | `migdal` | 5 bosons `1` per q point; the screened propagator and the scratch of the correlation terms as 2 bosons `1` per chunk of q points and the lines of the step records of the former per q point (V23b); one `Vie2Workspace` `1` per chunk of q points; 1 set, and one more for a basis of several positions |
//! | `hubbard-holstein` | `2b+migdal` | the objects of `migdal` and of `2b`; 1 more set |
//! | | `2b+migdal+cross` | 6 bosons `1` and 11 bosons `n`, the buffers and the lines of the second Born and the two buffers and the step records of the screened propagator of `migdal` (V23b; the second buffer since V25), the `Vie2Workspace` of `migdal`; 3 sets, and two more for a basis of several positions; with `V` bonds the step records of the exchange term and of the ring, 2 bosons `1` per bond term and spin, the scratch of their chunks and 2 bosons `n` (V21b) |
//! | | `gw+migdal`, `tpp+migdal`, `tph+migdal` | the objects of `migdal` and of the electronic approximation on the `lattice` table; 1 more set (V25) |
//! | | the same with `+cross` | the objects of `migdal`, 1 boson `1` and 11 bosons `n` of the cross diagram, the objects of the electronic approximation; 2 more sets; with `V` bonds the objects of the exchange term and of the ring (V21b, V25) |
//!
//! Since V23 of the v5 plan the cell-periodic copy of the step of `G` (one
//! set) is allocated for a basis of several positions alone: with
//! coincident positions every approximation reads `G` itself. The
//! correlation terms of the interaction energy of `migdal` are a diagonal
//! per step record (not sets), the screened blocks of unequal spins of
//! the bonded `2b` are not built, and the scaled Matsubara operand of the
//! cross diagram holds its Matsubara component alone (not counted).
//!
//! Since V20b of the v5 plan a run that resolves the channel of the
//! interaction energy (`docs/theory/channels.md`: a bond, the total
//! double occupancy in the list, the main approximation alone) keeps
//! nothing under `hf`, whose channel is its Hartree-Fock part; on a
//! cluster table the pair of tagged self-energies and the pair of tagged
//! screened interactions; on a lattice two sets with the layout of `G`,
//! the buffers of the chunks and the lines of the tagged screened
//! interactions (`channel_objects`). Since V29 of the v5 plan the four
//! names with the cross diagram of the `hubbard-holstein` table resolve
//! the channel with a bond as well: the objects of their electronic part
//! and, for the Hubbard channel of the cross diagram, one more set with
//! the layout of `G` (its tagged cross self-energy) and one scalar boson
//! per q point (its tagged cross polarization).
//!
//! Since V23b of the v5 plan a bosonic set written and read within one
//! step alone is a buffer of the chunks of the k points, and a set that
//! the self-energy of every k point reads in the same step (its
//! contraction sums over `q`) is kept as the lines of its step records
//! (`kernels::StepRecords`): `k + 3` records, one for `MATSUBARA`, one
//! per step of the start-up block and one for the propagation steps,
//! each with the lines of its step: `ntau + 1` blocks for `MATSUBARA`,
//! `2 (tstp + 1) + (ntau + 1)` for a step `tstp`. The lines of the
//! second Born are those of one step alone: every evaluation handles one
//! step.
//! step.
//!
//! Since V31 of the v5 plan the second Born under the Kanamori lists
//! takes its momentum sum in two stages through closed objects
//! (`kernels::SunsetClosed`, `docs/theory/kpoint-kanamori.md`, section
//! 14): the objects of one time element live in a scratch of
//! `4 nk sum n^labels` complex numbers per chunk of blocks, rebuilt for
//! every time element and not counted (`34` kinds of two labels with two
//! orbitals, `60` kinds with three or more: `0.14 MB` on `4 x 4` k
//! points with two orbitals and `28 MB` on `16 x 16` with four, per
//! chunk).
//!
//! Since V27 of the v5 plan a run whose list of observables asks for a
//! two-particle table (`two_particle` or `equal_time`) keeps what
//! `auxiliaries` builds at its first call beside the objects of the main
//! approximation (`auxiliary_objects`): on a lattice under `gw` the two
//! susceptibilities and the screened interaction, three sets of `SPIN nk`
//! bosons `n` (V23b); under the ladders one set of their screened blocks,
//! of the pair basis with `V` bonds or the Kanamori lists, two for a
//! folded particle-hole ladder (V30 of the v5 plan); under `toa` two
//! sets; under `flex` the five sets of its channels; a name of a phonon
//! table keeps those of its electronic part alone, for a selection that
//! names a channel. A cluster hands out its solution and its screened
//! blocks as stored, and the phonon polarization is kept by the solve:
//! nothing more on either.
//!
//! A `DysonWorkspace` of the solver order `k` for blocks `s x s` is
//! `(3 k^2 + 5 k + 19) s^2` blocks of the start-up systems and the
//! temporaries, `8 (ntau + 1) s^2` of the left-mixing system and the
//! cache of the convolution, and `3 (nt + 1) s^2` of the buffers the
//! propagation fills; a `Vie2Workspace` is `(3 k^2 + 5 k + 15) s^2`,
//! `6 (ntau + 1) s^2` and `2 (nt + 1) s^2`: about a twentieth of a
//! contour at `nt = 100`, less beyond.
//!

use std::fs;

use kadanoffbaym::io::fmt_g17;

use crate::config::{Config, Model, Solver};
use crate::driver::n_chunks;
use crate::greens::SPIN;
use crate::model::{BareVertex, Cluster, Lattice};
use crate::run::execute::{base, one_shot};
use crate::run::observables::asks_total_double_occupancy;
use crate::run::probe::{conserving, probe_steps};
use crate::sigma::{KPointChannel, PairBasis, PairChannel, n_types, n_types_of_run};

/// The bytes of one block of a contour: one `Complex`.
const COMPLEX: f64 = 16.0;

/// The bytes of the gigabyte of the summary.
const GB: f64 = 1e9;

/// The bytes of the process itself, the binary, its runtime and the
/// configuration: the measured peak of the release binary exceeds the
/// counted objects by `4.6` to `6.1 MB` on the cases of the calibration
/// where nothing else is uncounted.
const PROCESS: f64 = 4.5e6;

/// The peak memory of a run, in bytes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MemoryEstimate {
    /// The two-time objects alive at the stage of the peak.
    pub payload: f64,

    /// The workspaces of the solvers alive at that stage.
    pub workspaces: f64,

    /// The sum of the two and the process itself (`PROCESS`).
    pub peak: f64,
}

impl MemoryEstimate {
    /// The lines of the summary: `memory.payload`, `memory.workspaces`
    /// and `memory.estimated_peak` in gigabytes, and `memory.budget` when
    /// a budget is given (in bytes).
    pub fn summary(&self, budget: Option<f64>) -> String {
        let mut text = format!(
            "memory.payload = {}\nmemory.workspaces = {}\nmemory.estimated_peak = {}\n",
            fmt_g17(self.payload / GB),
            fmt_g17(self.workspaces / GB),
            fmt_g17(self.peak / GB)
        );
        if let Some(budget) = budget {
            text.push_str(&format!("memory.budget = {}\n", fmt_g17(budget / GB)));
        }
        text
    }

    /// The warning of the precheck when the estimate exceeds the budget
    /// (in bytes): the line for stderr; `None` within the budget, and
    /// without one.
    pub fn warning(&self, budget: Option<f64>) -> Option<String> {
        let budget = budget.filter(|budget| self.peak > *budget)?;
        Some(format!(
            "warning: the run is estimated to keep {} GB at its peak, above the memory budget of {} GB",
            fmt_g17(self.peak / GB),
            fmt_g17(budget / GB)
        ))
    }
}

/// The memory budget of the precheck, in bytes: `gib` in GiB when the
/// command line gives one, else `MemAvailable` of `/proc/meminfo` (in
/// kB); `None` without either: no `memory.budget` line and no warning.
pub fn budget(gib: Option<f64>) -> Option<f64> {
    if let Some(gib) = gib {
        return Some(gib * 1024.0 * 1024.0 * 1024.0);
    }
    let text = fs::read_to_string("/proc/meminfo").ok()?;
    let line = text
        .lines()
        .find(|line| line.starts_with("MemAvailable:"))?;
    let kb: f64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb * 1024.0)
}

/// The grid of the contours of a stage.
#[derive(Clone, Copy)]
struct Grid {
    /// The real-time steps.
    nt: i64,

    /// The imaginary-time intervals.
    ntau: i64,
}

impl Grid {
    /// The bytes of `n` contours of blocks `s x s`.
    fn contours(self, n: usize, s: usize) -> f64 {
        let (nt, ntau) = (self.nt as f64, self.ntau as f64);
        let blocks = (nt + 1.0) * (nt + 2.0) + (ntau + 1.0) * (nt + 2.0);
        n as f64 * (s * s) as f64 * blocks * COMPLEX
    }

    /// The bytes of `n` sets of the lines of the largest step of blocks
    /// `s x s`: the row of the retarded and of the left-mixing components
    /// and the column of the lesser one (`kernels::StepLines`).
    fn lines(self, n: usize, s: usize) -> f64 {
        let (nt, ntau) = (self.nt as f64, self.ntau as f64);
        n as f64 * (s * s) as f64 * (2.0 * (nt + 1.0) + (ntau + 1.0)) * COMPLEX
    }

    /// The bytes of `n` sets of the step records of blocks `s x s` for
    /// the solver order `k` (`kernels::StepRecords`): the record of
    /// `MATSUBARA`, those of the steps `0..=k` and the record of the
    /// propagation steps, each with the lines of its step.
    fn records(self, n: usize, s: usize, k: i64) -> f64 {
        let (nt, ntau, k) = (self.nt as f64, self.ntau as f64, k as f64);
        let blocks = (k + 3.0) * (ntau + 1.0) + (k + 1.0) * (k + 2.0) + 2.0 * (nt + 1.0);
        n as f64 * (s * s) as f64 * blocks * COMPLEX
    }

    /// The bytes of one `DysonWorkspace` of the solver order `k` for
    /// blocks `s x s`.
    fn dyson(self, k: i64, s: usize) -> f64 {
        let (nt, ntau, k) = (self.nt as f64, self.ntau as f64, k as f64);
        (3.0 * k * k + 5.0 * k + 19.0 + 8.0 * (ntau + 1.0) + 3.0 * (nt + 1.0))
            * (s * s) as f64
            * COMPLEX
    }

    /// The bytes of one `Vie2Workspace` of the solver order `k` for
    /// blocks `s x s`.
    fn vie2(self, k: i64, s: usize) -> f64 {
        let (nt, ntau, k) = (self.nt as f64, self.ntau as f64, k as f64);
        (3.0 * k * k + 5.0 * k + 15.0 + 6.0 * (ntau + 1.0) + 2.0 * (nt + 1.0))
            * (s * s) as f64
            * COMPLEX
    }
}

/// What is alive at one stage of a run.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
struct Stage {
    /// The two-time objects.
    payload: f64,

    /// The workspaces of the solvers.
    workspaces: f64,
}

impl Stage {
    /// The bytes of the stage.
    fn total(self) -> f64 {
        self.payload + self.workspaces
    }

    /// The larger of two stages.
    fn max(self, other: Stage) -> Stage {
        if other.total() > self.total() {
            other
        } else {
            self
        }
    }
}

/// The model table of a run.
enum Table {
    /// A cluster and whether the names are those of the `[kanamori]`
    /// table.
    Cluster(Cluster, bool),

    /// A lattice, the one of a phonon table included.
    Lattice(Lattice),
}

impl Table {
    /// The model table of the configuration; `None` when it is missing
    /// or its model cannot be built.
    fn of(config: &Config) -> Option<Table> {
        match config.model {
            Model::Cluster | Model::Kanamori => Some(Table::Cluster(
                config.cluster.as_ref()?.cluster().ok()?,
                config.model == Model::Kanamori,
            )),
            Model::Lattice => Some(Table::Lattice(config.lattice.as_ref()?.lattice().ok()?)),
            Model::Holstein | Model::HubbardHolstein => Some(Table::Lattice(
                config.holstein.as_ref()?.model().ok()?.lattice().clone(),
            )),
        }
    }

    /// The two-time objects of the approximation `name` on `grid`, with
    /// the `Vie2Workspace`s of its ladders; `None` for a name the table
    /// does not admit.
    fn objects(&self, name: &str, grid: Grid, solver: &Solver) -> Option<Stage> {
        match self {
            Table::Cluster(cluster, kanamori) => {
                cluster_objects(*kanamori, name, cluster, grid, solver)
            }
            Table::Lattice(lattice) => lattice_objects(name, lattice, grid, solver),
        }
    }

    /// The bytes of one set with the layout of `G`, and of the
    /// `DysonWorkspace`s of one solve (one per chunk of the blocks for
    /// `threads`), on `grid`.
    fn sets(&self, grid: Grid, k: i64, threads: usize) -> (f64, f64) {
        match self {
            Table::Cluster(cluster, _) => {
                let d = cluster.n_spin_orbitals();
                (grid.contours(1, d), grid.dyson(k, d))
            }
            Table::Lattice(lattice) => {
                let (n, nk) = (lattice.n_site_orbitals(), lattice.nk());
                // one workspace per chunk of the `2 nk` blocks (V23b of the
                // v5 plan)
                (
                    grid.contours(2 * nk, n),
                    n_chunks(threads, 2 * nk) as f64 * grid.dyson(k, n),
                )
            }
        }
    }
}

/// The two-time objects of the approximation `name` of a cluster, with
/// the `Vie2Workspace` of every ladder; `kanamori` selects the names of
/// the `[kanamori]` table. `None` for a name the table does not admit.
fn cluster_objects(
    kanamori: bool,
    name: &str,
    cluster: &Cluster,
    grid: Grid,
    solver: &Solver,
) -> Option<Stage> {
    let d = cluster.n_spin_orbitals();
    let k = solver.order;
    let mut stage = Stage::default();
    let boson = |stage: &mut Stage, n: usize, size: usize| stage.payload += grid.contours(n, size);
    let copy = |stage: &mut Stage, n: usize| boson(stage, n, d);
    let ladder = |stage: &mut Stage, size: usize| {
        boson(stage, 5, size);
        stage.workspaces += grid.vie2(k, size);
    };
    // the bases of the table: the pairs that carry a bond, or the pairs
    // the tuples of the bare vertex connect; `full` is the basis of the
    // full antisymmetrized kernel (the Kanamori table alone)
    let bare = kanamori.then(|| BareVertex::new(cluster, grid.nt, solver.tmax / grid.nt as f64));
    let pairs = |channel: PairChannel| {
        bare.as_ref().map_or_else(
            || PairBasis::bonded(cluster, channel).pairs().len(),
            |bare| PairBasis::connected(bare, channel).pairs().len(),
        )
    };
    let full = || {
        bare.as_ref()
            .map_or(0, |bare| PairBasis::scattered(bare).pairs().len())
    };
    match (kanamori, name) {
        (false, "hf") | (true, "hf") | (true, "2b") => {}
        (false, "2b") => boson(&mut stage, 2, d),
        (_, "gw") => ladder(&mut stage, d),
        (false, "tpp") => ladder(
            &mut stage,
            if cluster.has_v() {
                pairs(PairChannel::ParticleParticle)
            } else {
                d
            },
        ),
        (false, "tph") => ladder(
            &mut stage,
            if cluster.has_v() {
                pairs(PairChannel::ParticleHole)
            } else {
                d
            },
        ),
        (false, "flex") => {
            boson(&mut stage, 2, d);
            for _ in 0..3 {
                ladder(&mut stage, d);
            }
            copy(&mut stage, 2);
        }
        (false, "toa") => {
            boson(&mut stage, 10, d);
            copy(&mut stage, 2);
        }
        (true, "tpp") => ladder(&mut stage, pairs(PairChannel::ParticleParticle)),
        (true, "tph") => ladder(&mut stage, pairs(PairChannel::ParticleHole)),
        (true, "tph-full") => ladder(&mut stage, full()),
        (true, "toa") => {
            boson(&mut stage, 4, pairs(PairChannel::ParticleParticle));
            boson(&mut stage, 4, full());
            copy(&mut stage, 1);
        }
        (true, "flex") => {
            ladder(&mut stage, pairs(PairChannel::ParticleParticle));
            ladder(&mut stage, full());
            copy(&mut stage, 1);
        }
        _ => return None,
    }
    Some(stage)
}

/// The two-time objects of the approximation `name` of a lattice, with
/// the `Vie2Workspace`s of its ladders, one per chunk of the threads.
/// `None` for a name no lattice table admits.
fn lattice_objects(name: &str, lattice: &Lattice, grid: Grid, solver: &Solver) -> Option<Stage> {
    let (n, nk, k) = (lattice.n_site_orbitals(), lattice.nk(), solver.order);
    let mut stage = Stage::default();
    let boson = |stage: &mut Stage, count: usize, size: usize| {
        stage.payload += grid.contours(count * nk, size);
    };
    let copy = |stage: &mut Stage, count: usize| boson(stage, 2 * count, n);
    let vie2 = |stage: &mut Stage, points: usize, size: usize| {
        stage.workspaces += n_chunks(solver.threads, points) as f64 * grid.vie2(k, size);
    };
    // a bosonic set written and read within one step alone is a buffer of
    // the chunks of its k points (V23b of the v5 plan)
    let buffers = |stage: &mut Stage, points: usize, count: usize, size: usize| {
        stage.payload += grid.contours(count * n_chunks(solver.threads, points), size);
    };
    // a bosonic set that the self-energy of every k point reads in the
    // same step is kept as the lines of its step records (V23b of the v5
    // plan): the record of `MATSUBARA`, those of the start-up block and
    // that of the propagation steps, with the lines of their steps
    let records = |stage: &mut Stage, count: usize, size: usize| {
        stage.payload += grid.records(count, size, k);
    };
    // the cell-periodic copy of the step of `g`: one set for a basis of
    // several positions alone (with coincident positions the
    // approximations read `g` itself, V23 of the v5 plan)
    let split = usize::from(lattice.basis().iter().any(|t| t != &lattice.basis()[0]));
    let cell = |stage: &mut Stage| copy(stage, split);
    // the second Born: the polarization of the step in two buffers per
    // chunk of k points, its lines per k point and spin (V23b of the v5
    // plan)
    let born = |stage: &mut Stage| {
        buffers(stage, nk, 2, n);
        stage.payload += grid.lines(2 * nk, n);
        cell(stage);
    };
    // with bonds the screened interaction of the step takes two buffers
    // more per chunk, and its lines per k point and spin
    let screened = |stage: &mut Stage| {
        buffers(stage, nk, 2, n);
        stage.payload += grid.lines(2 * nk, n);
    };
    // with bonds the cross diagram takes its exchange term and its ring
    // (V21b of the v5 plan): the step records of the forward and the
    // backward composite bubble of every pair `(k1, k3)` of every spin
    // and the three scratch contours of their chunks; the two half
    // rings of every item `(q, spin, bond)`, their step records and the
    // two convolutions of their chunks; the bonded set of every spin
    let exchange = |stage: &mut Stage| {
        let pairs = SPIN * nk * nk;
        records(stage, 2 * pairs, 1);
        buffers(stage, pairs, 3, n);
        let per_q = SPIN * lattice.bonds().len();
        boson(stage, 2 * per_q, 1);
        records(stage, nk * per_q, 1);
        // the vectors of these records: `k + 3` records of four lines
        // each, their headers and the rounding of the allocator
        stage.payload += (2 * pairs + nk * per_q) as f64 * (k + 3) as f64 * 4.0 * 48.0;
        buffers(stage, nk * per_q, 2, 1);
        boson(stage, 2, n);
    };
    let gw = |stage: &mut Stage| {
        boson(stage, 3, 2 * n);
        // the polarization and the screened interaction (V23b of the v5
        // plan)
        buffers(stage, nk, 3, n);
        records(stage, 2 * nk, n);
        cell(stage);
        vie2(stage, nk, 2 * n);
    };
    // one ladder per spin on the on-site interaction, one in the pair
    // basis of the bonds with bonds or of the Kanamori lists (V24 of the
    // v5 plan); the bubble and the screened ladder
    // are buffers per chunk, the screened ladder as lines (V23b of the v5
    // plan)
    let ladder = |stage: &mut Stage, channel: KPointChannel| {
        cell(stage);
        if lattice.has_v() || lattice.has_kanamori() {
            let m = n_types_of_run(lattice, channel);
            boson(stage, 3, m);
            buffers(stage, nk, 2, m);
            records(stage, nk, m);
            vie2(stage, nk, m);
        } else {
            boson(stage, 6, n);
            buffers(stage, 2 * nk, 2, n);
            records(stage, 2 * nk, n);
            vie2(stage, 2 * nk, n);
        }
    };
    // the channel of the ladders behind a name of the combination of the
    // phonon table (V25 of the v5 plan)
    let channel = |name: &str| {
        if name.starts_with("tpp") {
            KPointChannel::Pair
        } else {
            KPointChannel::Hole
        }
    };
    let migdal = |stage: &mut Stage| {
        boson(stage, 5, 1);
        // the screened propagator and the scratch of the correlation terms,
        // two buffers per chunk and the lines of the step records of the
        // former (V23b of the v5 plan; the second buffer since V25)
        buffers(stage, nk, 2, 1);
        records(stage, nk, 1);
        // the scratch of the self-energy
        copy(stage, 1);
        cell(stage);
        vie2(stage, nk, 1);
    };
    match name {
        "hf" => {}
        "2b" => {
            if lattice.has_kanamori() {
                // the second Born under the lists keeps no bosonic set
                // (V24 of the v5 plan); its closed objects are a scratch
                // per chunk of blocks (V31), not counted
                cell(&mut stage);
            } else {
                born(&mut stage);
                if lattice.has_v() {
                    screened(&mut stage);
                }
            }
        }
        "gw" => gw(&mut stage),
        "tpp" => ladder(&mut stage, KPointChannel::Pair),
        "tph" => ladder(&mut stage, KPointChannel::Hole),
        "flex" => {
            born(&mut stage);
            gw(&mut stage);
            ladder(&mut stage, KPointChannel::Pair);
            ladder(&mut stage, KPointChannel::Hole);
            copy(&mut stage, 2);
        }
        "toa" => {
            born(&mut stage);
            // a truncated ladder keeps its bubble; the rung, the truncated
            // ladder and the screened ladder are buffers per chunk (V23b of
            // the v5 plan), the screened ladder as lines
            for _ in 0..2 {
                boson(&mut stage, 2, n);
                buffers(&mut stage, 2 * nk, 3, n);
                records(&mut stage, 2 * nk, n);
                cell(&mut stage);
            }
            copy(&mut stage, 2);
        }
        "migdal" => migdal(&mut stage),
        "2b+migdal" => {
            migdal(&mut stage);
            born(&mut stage);
            if lattice.has_v() {
                screened(&mut stage);
            }
            copy(&mut stage, 1);
        }
        "2b+migdal+cross" => {
            boson(&mut stage, 6, 1);
            // the screened propagator and the scratch of the correlation
            // terms of `migdal` (V23b of the v5 plan; the second buffer
            // since V25)
            buffers(&mut stage, nk, 2, 1);
            records(&mut stage, nk, 1);
            // the cross diagram beside the second Born, whose polarization
            // is counted as for `2b`
            boson(&mut stage, 11, n);
            buffers(&mut stage, nk, 2, n);
            stage.payload += grid.lines(2 * nk, n);
            // the phonon equation of the Migdal part
            vie2(&mut stage, nk, 1);
            // the scratch of the Migdal self-energy, the second Born part
            // and the cross self-energy; the copies of a split basis
            copy(&mut stage, 3 + 2 * split);
            if lattice.has_v() {
                exchange(&mut stage);
            }
        }
        "gw+migdal" => {
            migdal(&mut stage);
            gw(&mut stage);
            copy(&mut stage, 1);
        }
        "tpp+migdal" | "tph+migdal" => {
            migdal(&mut stage);
            ladder(&mut stage, channel(name));
            copy(&mut stage, 1);
        }
        // the combination with the cross diagram (V25 of the v5 plan): the
        // objects of `migdal`, the polarization of the cross diagram and its
        // blocks, the objects of the electronic approximation, the
        // self-energy of the electronic part and that of the cross diagram
        "gw+migdal+cross" | "tpp+migdal+cross" | "tph+migdal+cross" => {
            migdal(&mut stage);
            boson(&mut stage, 1, 1);
            boson(&mut stage, 11, n);
            if name.starts_with("gw") {
                gw(&mut stage);
            } else {
                ladder(&mut stage, channel(name));
            }
            copy(&mut stage, 2);
            if lattice.has_v() {
                exchange(&mut stage);
            }
        }
        _ => return None,
    }
    Some(stage)
}

/// The two-time objects of the channel of the interaction energy
/// (`docs/theory/channels.md`, section 5) of the approximation `name` for
/// a run that resolves it: `hf` keeps its Hartree-Fock part alone. On a
/// cluster table the approximation keeps the pair of tagged self-energies
/// and the pair of tagged screened interactions, `m x m` with `m` the
/// size of its channel vertex: the spin-orbitals under `2b` and `gw`, the
/// pairs of the basis under the ladders. On a lattice the tagged
/// self-energies are two sets with the layout of `G` (`copy`), the tagged
/// screened interactions are buffers of the chunks of the k points, and
/// their lines are kept per k point and spin: the lines of one step under
/// `2b`, the step records under `gw`; under the ladders of the pair basis
/// two step records per k point. A name with the cross diagram of the
/// `hubbard-holstein` table adds the objects of the cross diagram for its
/// Hubbard channel beside those of its electronic part: one set with the
/// layout of `G` (the tagged cross self-energy) and one scalar bosonic
/// contour per q point (the tagged cross polarization;
/// `docs/theory/channels.md`, section 4).
fn channel_objects(table: &Table, name: &str, grid: Grid, solver: &Solver, copy: f64) -> f64 {
    let (threads, k) = (solver.threads, solver.order);
    // a bosonic set written and read within one step alone: a buffer per
    // chunk of the k points (V23b of the v5 plan)
    let buffers =
        |nk: usize, count: usize, size: usize| grid.contours(count * n_chunks(threads, nk), size);
    match table {
        Table::Cluster(cluster, _) if name != "hf" => {
            let m = match name {
                "tpp" => PairBasis::bonded(cluster, PairChannel::ParticleParticle)
                    .pairs()
                    .len(),
                "tph" => PairBasis::bonded(cluster, PairChannel::ParticleHole)
                    .pairs()
                    .len(),
                _ => cluster.n_spin_orbitals(),
            };
            2.0 * copy + 2.0 * grid.contours(1, m)
        }
        Table::Lattice(lattice) if name != "hf" => {
            let (n, nk) = (lattice.n_site_orbitals(), lattice.nk());
            // the objects of the cross diagram for its Hubbard channel:
            // the tagged cross self-energy, a set with the layout of `G`,
            // and the tagged cross polarization, one scalar boson per q
            // point (`docs/theory/channels.md`, section 4); the name of
            // the electronic part alone resolves the rest
            let cross = if name.ends_with("+cross") {
                copy + grid.contours(nk, 1)
            } else {
                0.0
            };
            let name = name.strip_suffix("+cross").unwrap_or(name);
            // the lines of the tagged screened interactions, the size of
            // their blocks, and their number per chunk of k points
            let (lines, size, per_chunk) = match name {
                "2b" | "2b+migdal" => (grid.lines(2 * SPIN * nk, n), n, 2 * SPIN),
                "gw" | "gw+migdal" => (grid.records(2 * SPIN * nk, n, k), n, 2 * SPIN),
                "tpp" | "tph" | "tpp+migdal" | "tph+migdal" => {
                    let channel = if name.starts_with("tpp") {
                        KPointChannel::Pair
                    } else {
                        KPointChannel::Hole
                    };
                    let m = n_types_of_run(lattice, channel);
                    (grid.records(2 * nk, m, k), m, 2)
                }
                // no other name of a lattice table resolves the channel
                _ => return 0.0,
            };
            2.0 * copy + lines + buffers(nk, per_chunk, size) + cross
        }
        _ => 0.0,
    }
}

/// The sets `auxiliaries` builds at its first call for the approximation
/// `name` of a lattice table (V27 of the v5 plan): what the writers of the
/// two-particle tables keep beside the objects of the solve. The
/// susceptibilities and the screened interaction of `gw` are three sets of
/// `SPIN nk` bosons `n` (V23b); a ladder keeps one set of its screened
/// blocks, of the pair basis with `V` bonds or the Kanamori lists, and a
/// folded particle-hole ladder two, its solution and its screened ladder
/// rebuilt on the unfolded types (V30 of the v5 plan); `toa`
/// its truncated ladder and its screened ladder, two sets; `flex` the five
/// sets of its channels. A name of a phonon table exposes the blocks of
/// its electronic part alone, and only for a selection that names a
/// channel (`channeled`). A cluster hands out its solution and its
/// screened blocks as stored, and the phonon polarization is kept by the
/// solve: nothing more on either.
fn auxiliary_objects(table: &Table, name: &str, grid: Grid, channeled: bool) -> f64 {
    let Table::Lattice(lattice) = table else {
        return 0.0;
    };
    // the electronic part of a name of a phonon table
    let (part, phonons) = match name.split_once("+migdal") {
        Some((part, _)) => (part, true),
        None => (name, false),
    };
    if phonons && !channeled {
        return 0.0;
    }
    let (n, nk) = (lattice.n_site_orbitals(), lattice.nk());
    match part {
        "gw" => grid.contours(3 * SPIN * nk, n),
        "tpp" | "tph" => {
            if lattice.has_v() || lattice.has_kanamori() {
                let channel = if part == "tpp" {
                    KPointChannel::Pair
                } else {
                    KPointChannel::Hole
                };
                // a folded ladder rebuilds its two sets on the unfolded
                // types (V30 of the v5 plan)
                let full = n_types(lattice, channel);
                let sets = if n_types_of_run(lattice, channel) < full {
                    2
                } else {
                    1
                };
                grid.contours(sets * nk, full)
            } else {
                grid.contours(SPIN * nk, n)
            }
        }
        "toa" => grid.contours(2 * SPIN * nk, n),
        "flex" => grid.contours(5 * SPIN * nk, n),
        // `hf` and `2b` hand out no block, `migdal` its polarization as stored
        _ => 0.0,
    }
}

/// Whether the run resolves the interaction energy by channel
/// (`docs/theory/channels.md`, section 5): the model has a bond and the
/// list of observables asks for the total double occupancy. On the
/// Hubbard-Holstein table the four names with the cross diagram carry the
/// channel since V29 of the v5 plan; `hf` keeps its Hartree-Fock part
/// alone (`channel_objects`).
fn channel(config: &Config, table: &Table) -> bool {
    let bonded = match table {
        Table::Cluster(cluster, kanamori) => !*kanamori && cluster.has_v(),
        Table::Lattice(lattice) => lattice.has_v(),
    };
    bonded && asks_total_double_occupancy(&config.observables.list)
}

/// Whether the list of observables asks for a two-particle table, whose
/// rows the approximation hands out through `auxiliaries`, and whether a
/// selection names a channel: the electronic blocks of `[hubbard-holstein]`
/// are exposed for it alone (`run::holstein`).
fn asks_two_particle(config: &Config) -> (bool, bool) {
    let (mut asked, mut channeled) = (false, false);
    for spec in &config.observables.list {
        for selection in [&spec.two_particle, &spec.equal_time].into_iter().flatten() {
            asked = true;
            channeled |= !selection.channels.is_empty();
        }
    }
    (asked, channeled)
}

/// The peak memory of the run of `config`: `None` for a configuration
/// whose model table or approximation no run admits (the run reports
/// it).
pub fn estimate(config: &Config) -> Option<MemoryEstimate> {
    let solver = &config.solver;
    let table = Table::of(config)?;
    let full = Grid {
        nt: solver.nt,
        ntau: solver.ntau,
    };
    let (copy, dyson) = table.sets(full, solver.order, solver.threads);
    let name = config.approximation();
    let main = table.objects(name, full, solver)?;
    // the main solve, or the evaluation of the one-shot mode
    // the channel of the interaction energy of the main approximation
    // alone (`docs/theory/channels.md`, section 5): the base point of the
    // one-shot mode does not resolve it
    let tagged = if channel(config, &table) {
        channel_objects(&table, name, full, solver, copy)
    } else {
        0.0
    };
    // the sets `auxiliaries` builds at the first call of the writers of the
    // two-particle tables, beside the objects of the main approximation
    // (V27 of the v5 plan); the base point of the one-shot mode and the
    // probe solves keep none
    let (asked, channeled) = asks_two_particle(config);
    let auxiliary = if asked {
        auxiliary_objects(&table, name, full, channeled)
    } else {
        0.0
    };
    let mut peak = Stage {
        payload: 3.0 * copy + main.payload + tagged + auxiliary,
        workspaces: main.workspaces + dyson,
    };
    if one_shot(config) {
        peak = peak.max(match base(config) {
            // the free base point: `G0` and its zero self-energy, a fourth
            // set
            None => Stage {
                payload: 4.0 * copy,
                workspaces: dyson,
            },
            // a base point named by `solver.base`: the objects of that
            // approximation beside the five sets
            Some(base) => {
                let objects = table.objects(base, full, solver)?;
                Stage {
                    payload: 5.0 * copy + objects.payload,
                    workspaces: objects.workspaces + dyson,
                }
            }
        });
    }
    // the probe solves of the conserving optical response: `G` of the run,
    // and on the grid of the probe the three sets of a solve and the
    // objects of the approximation built anew. The stationary free
    // reference with decoupled bands solves nothing, and no phonon table
    // takes the analytic kernel (`run::probe`)
    let phonons = matches!(config.model, Model::Holstein | Model::HubbardHolstein);
    let analytic = !phonons
        && matches!(
            &table,
            Table::Lattice(lattice)
                if lattice.is_stationary_free() && lattice.has_decoupled_bands()
        );
    let wigner = conserving(&config.observables)
        .filter(|_| !analytic)
        .map(|(wigner, _)| wigner);
    if let Some((wigner, last)) = wigner.zip(wigner.and_then(|wigner| wigner.t.iter().max())) {
        // the steps the probe contours allocate: the step of the run is
        // kept exact, on a few steps more when the grid of the last
        // observation cannot carry it
        let probe = Grid {
            nt: probe_steps(solver.tmax / solver.nt as f64, last + wigner.window as i64),
            ntau: solver.ntau,
        };
        let (copy_p, dyson_p) = table.sets(probe, solver.order, solver.threads);
        let objects = table.objects(name, probe, solver)?;
        peak = peak.max(Stage {
            payload: copy + 3.0 * copy_p + objects.payload,
            workspaces: objects.workspaces + dyson_p,
        });
    }
    Some(MemoryEstimate {
        payload: peak.payload,
        workspaces: peak.workspaces,
        peak: peak.total() + PROCESS,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::config::parse;
    use crate::config::{
        ObservableKind, ObservableSpec, Observables, OpticalSpec, Response, WignerSpec,
    };
    use crate::config::{Overrides, Preset, resolve};
    use crate::model::{Coupling, Term};
    use crate::observables::WindowShape;

    /// The solver settings of the tests: `nt = 20`, `ntau = 24`, the
    /// order 4, one thread.
    fn solver() -> Solver {
        Solver {
            nt: 20,
            ntau: 24,
            tmax: 1.0,
            beta: 5.0,
            order: 4,
            threads: 1,
            method: crate::config::MatsubaraSolver::Fixpoint,
            mats_tol: 1e-12,
            mats_max_iter: 200,
            mix: 1.0,
            anderson: 5,
            mode: crate::config::Mode::SelfConsistent,
            base: Solver::DEFAULT_BASE.to_string(),
            start_tol: 1e-12,
            start_max_iter: 200,
            step_tol: 1e-12,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
            residual_stride: 1,
            step_anderson: 0,
        }
    }

    /// The grid of the tests: `B = 21 x 22 + 25 x 22 = 1012` blocks.
    const GRID: Grid = Grid { nt: 20, ntau: 24 };

    /// The bytes of one scalar contour on `GRID`.
    const SCALAR: f64 = 1012.0 * 16.0;

    /// The blocks of one `Vie2Workspace` of the order 4 on `GRID`, per
    /// `s^2`.
    const VIE2: f64 = 275.0;

    /// The blocks of one `DysonWorkspace` of the order 4 on `GRID`, per
    /// `s^2`.
    const DYSON: f64 = 350.0;

    /// The Hubbard ring of `n` cells with the nearest-neighbour hopping
    /// `- 1`, with a `V` bond of the same range when `bonded`.
    fn ring(n: usize, bonded: bool) -> Lattice {
        Lattice::new(
            vec![n],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(-1.0),
            }],
            vec![Coupling::constant(1.0)],
            bonded
                .then(|| Term {
                    a: 0,
                    b: 0,
                    r: vec![1],
                    c: Coupling::constant(0.5),
                })
                .into_iter()
                .collect(),
            Coupling::constant(0.5),
        )
        .unwrap()
    }

    /// The Hubbard dimer with the hopping `1`, with the bond `V = 1/2`
    /// when `bonded`.
    fn dimer(bonded: bool) -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(0.5); 2],
            bonded
                .then(|| (0, 1, Coupling::constant(0.5)))
                .into_iter()
                .collect(),
            Coupling::constant(1.0),
        )
        .unwrap()
    }

    /// The configuration of the model table `text` with the solver
    /// settings of the tests and the keys `solver_keys` of `[solver]`.
    fn config(model: Model, text: &str, solver_keys: &str) -> Config {
        let tail = format!(
            "\n[solver]\n{solver_keys}nt = 20\nntau = 24\ntmax = 1.0\nbeta = 5.0\norder = 4\n[output]\ndir = \"out/memory\"\n"
        );
        resolve(
            &parse(&format!("{text}{tail}")).unwrap(),
            model,
            Preset::Default,
            &Overrides::default(),
        )
        .unwrap()
    }

    /// The `[cluster]` table of the dimer with the approximation `name`.
    fn dimer_table(name: &str) -> String {
        format!(
            "[cluster]\napproximation = \"{name}\"\nsites = 2\nhopping = [{{ i = 0, j = 1, t = 1.0 }}]\nu = [0.5, 0.5]\nmu = 1.0\n"
        )
    }

    #[test]
    fn l1_lattice_objects_match_the_constructors() {
        let solver = solver();
        // the ring of four cells, one orbital: a boson `n` is one scalar
        // contour per q point, a boson `2 n` four, a set two; no
        // cell-periodic copy (one site per cell, V23 of the v5 plan)
        let lattice = ring(4, false);
        let stage = |bosons: f64, sets: usize, vie2: f64| Stage {
            payload: (bosons + 2.0 * sets as f64) * 4.0 * SCALAR,
            workspaces: vie2 * 16.0,
        };
        // the lines of one step of the eight sets of the k points and
        // spins, and those of the `k + 3` step records (V23b of the v5
        // plan)
        let with = |base: Stage, lines: f64| Stage {
            payload: base.payload + lines,
            workspaces: base.workspaces,
        };
        let lines8 = GRID.lines(8, 1);
        let records8 = GRID.records(8, 1, solver.order);
        let records4 = GRID.records(4, 1, solver.order);
        for (name, expected) in [
            ("hf", stage(0.0, 0, 0.0)),
            ("2b", with(stage(0.5, 0, 0.0), lines8)),
            ("gw", with(stage(12.75, 0, VIE2 * 4.0), records8)),
            ("tpp", with(stage(6.5, 0, VIE2), records8)),
            ("tph", with(stage(6.5, 0, VIE2), records8)),
            (
                "flex",
                with(stage(26.25, 2, VIE2 * 6.0), lines8 + 3.0 * records8),
            ),
            ("toa", with(stage(6.0, 2, 0.0), lines8 + 2.0 * records8)),
            // since V25 of the v5 plan the chunk of `migdal` holds two
            // buffers, the screened propagator and the scratch of the
            // correlation terms
            ("migdal", with(stage(5.5, 1, VIE2), records4)),
            ("2b+migdal", with(stage(6.0, 2, VIE2), lines8 + records4)),
            (
                "2b+migdal+cross",
                with(stage(18.0, 3, VIE2), lines8 + records4),
            ),
            // the combinations of V25 of the v5 plan: `migdal` and the
            // electronic approximation, one set more; with the cross diagram
            // its polarization (1 boson `1`) and its 11 bosons `n`, one set
            // more
            (
                "gw+migdal",
                with(stage(18.25, 2, VIE2 * 5.0), records8 + records4),
            ),
            (
                "tpp+migdal",
                with(stage(12.0, 2, VIE2 * 2.0), records8 + records4),
            ),
            (
                "tph+migdal",
                with(stage(12.0, 2, VIE2 * 2.0), records8 + records4),
            ),
            (
                "gw+migdal+cross",
                with(stage(30.25, 3, VIE2 * 5.0), records8 + records4),
            ),
            (
                "tpp+migdal+cross",
                with(stage(24.0, 3, VIE2 * 2.0), records8 + records4),
            ),
            (
                "tph+migdal+cross",
                with(stage(24.0, 3, VIE2 * 2.0), records8 + records4),
            ),
        ] {
            assert_eq!(
                lattice_objects(name, &lattice, GRID, &solver),
                Some(expected),
                "{name}"
            );
        }
        // a name no lattice table admits
        assert_eq!(lattice_objects("tph-full", &lattice, GRID, &solver), None);
        // with bonds: the second Born screens in two buffers more, with
        // their lines (V23b of the v5 plan), the ladders run in the pair
        // basis, `5` pairs for one nearest-neighbour bond in a run: the
        // particle-hole ladder is folded, `10` types unfolded (V30 of the
        // v5 plan)
        let bonded = ring(4, true);
        let objects = |name: &str| lattice_objects(name, &bonded, GRID, &solver).unwrap();
        assert_eq!(objects("2b"), with(stage(1.0, 0, 0.0), 2.0 * lines8));
        assert_eq!(
            objects("tpp"),
            with(
                stage(87.5, 0, VIE2 * 25.0),
                GRID.records(4, 5, solver.order)
            )
        );
        assert_eq!(
            objects("tph"),
            with(
                stage(87.5, 0, VIE2 * 25.0),
                GRID.records(4, 5, solver.order)
            )
        );
        // `2b+migdal` of the phonon tables takes the bonds through its
        // second Born part alone (V21 of the v5 plan)
        assert_eq!(
            objects("2b+migdal"),
            with(stage(6.5, 2, VIE2), 2.0 * lines8 + records4)
        );
        // `2b+migdal+cross` adds the exchange term and the ring of the
        // cross diagram (V21b of the v5 plan): the step records of the
        // forward and the backward composite bubble of the `32` pairs
        // (`64`) and of the `8` items of the ring, the two half rings of
        // the items, the vectors of the records, the scratch of their
        // chunks (one each) and the bonded set of every spin
        assert_eq!(
            objects("2b+migdal+cross"),
            with(
                with(
                    stage(18.0, 3, VIE2),
                    GRID.records(72, 1, solver.order) + 29.0 * SCALAR + 96_768.0,
                ),
                lines8 + records4,
            )
        );
        // a basis of two positions keeps the cell-periodic copy: one set
        // per approximation that reads it (V23 of the v5 plan); a set is
        // eight scalar contours per k point there (two spin blocks of
        // `2 x 2`)
        let split = Lattice::new(
            vec![4],
            vec![vec![1.0]],
            vec![vec![0.0], vec![0.5]],
            1,
            vec![Coupling::constant(0.0); 2],
            vec![Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: Coupling::constant(-1.0),
            }],
            vec![Coupling::constant(1.0); 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap();
        let split_stage = |bosons: f64, sets: usize, vie2: f64| Stage {
            payload: (bosons + 8.0 * sets as f64) * 4.0 * SCALAR,
            workspaces: vie2 * 16.0,
        };
        let objects = |name: &str| lattice_objects(name, &split, GRID, &solver).unwrap();
        let lines16 = GRID.lines(8, 2);
        let records16 = GRID.records(8, 2, solver.order);
        assert_eq!(objects("hf"), split_stage(0.0, 0, 0.0));
        assert_eq!(objects("2b"), with(split_stage(2.0, 1, 0.0), lines16));
        assert_eq!(
            objects("gw"),
            with(split_stage(51.0, 1, VIE2 * 16.0), records16)
        );
        assert_eq!(
            objects("tpp"),
            with(split_stage(26.0, 1, VIE2 * 4.0), records16)
        );
        assert_eq!(
            objects("toa"),
            with(split_stage(24.0, 5, 0.0), lines16 + 2.0 * records16)
        );
        assert_eq!(objects("migdal"), with(split_stage(5.5, 2, VIE2), records4));
        assert_eq!(
            objects("2b+migdal"),
            with(split_stage(7.5, 4, VIE2), lines16 + records4)
        );
        assert_eq!(
            objects("2b+migdal+cross"),
            with(split_stage(52.5, 5, VIE2), lines16 + records4)
        );
    }

    /// V22 of the v5 plan: the memory of the momentum-space
    /// approximations on a cell of `n` orbitals whose density interaction
    /// is the on-site Kanamori one, represented by a `v` bond between
    /// every two orbitals of the cell (the route of `J = 0`): the number
    /// of pair types by the constructor of the pair basis and the peak of
    /// the self-consistent run by the estimator, per k point count. The
    /// table is printed; the closed formulas `n (2n - 1)` and
    /// `2n (2n - 1)` and the payload of the ladders and of GW are
    /// asserted.
    #[test]
    fn l3_on_site_inter_orbital_bonds_table() {
        let solver = solver();
        let cell = |nk: usize, n: usize| {
            let bonds: Vec<Term> = (0..n)
                .flat_map(|a| (a + 1..n).map(move |b| (a, b)))
                .map(|(a, b)| Term {
                    a,
                    b,
                    r: vec![0],
                    c: Coupling::constant(0.5),
                })
                .collect();
            Lattice::new(
                vec![nk],
                vec![vec![1.0]],
                vec![vec![0.0]],
                n,
                vec![Coupling::constant(0.0); n],
                vec![],
                vec![Coupling::constant(1.0); n],
                bonds,
                Coupling::constant(0.5),
            )
            .unwrap()
        };
        for n in 1..=4 {
            let types = cell(1, n);
            let (m_pair, m_hole) = (
                n_types(&types, KPointChannel::Pair),
                n_types(&types, KPointChannel::Hole),
            );
            // the run folds the particle-hole ladder (V30 of the v5 plan)
            let m_run = n_types_of_run(&types, KPointChannel::Hole);
            assert_eq!(m_run, m_pair, "n = {n}");
            assert_eq!(
                (m_pair, m_hole),
                (n * (2 * n - 1), 2 * n * (2 * n - 1)),
                "n = {n}"
            );
            for (nt, ntau) in [(400, 400), (100, 100)] {
                let grid = Grid { nt, ntau };
                for nk in [1, 4, 16, 64] {
                    let lattice = cell(nk, n);
                    let peak = |name: &str| {
                        let stage = lattice_objects(name, &lattice, grid, &solver).unwrap();
                        let peak = 3.0 * grid.contours(2 * nk, n)
                            + stage.payload
                            + stage.workspaces
                            + n_chunks(solver.threads, 2 * nk) as f64 * grid.dyson(solver.order, n)
                            + PROCESS;
                        (stage.payload, peak / GB)
                    };
                    let (p2b, g2b) = peak("2b");
                    let (pgw, ggw) = peak("gw");
                    let (ptpp, gtpp) = peak("tpp");
                    let (ptph, gtph) = peak("tph");
                    eprintln!(
                        "V22: n = {n}, nk = {nk}, {nt}/{ntau}: m = {m_pair}/{m_hole}, peak GB: 2b {g2b:.3}, gw {ggw:.3}, tpp {gtpp:.3}, tph {gtph:.3}"
                    );
                    let one = |count: usize, size: usize| grid.contours(count * nk, size);
                    let chunks = n_chunks(solver.threads, nk);
                    let records =
                        |count: usize, size: usize| grid.records(count, size, solver.order);
                    if n == 1 {
                        continue;
                    }
                    assert_eq!(
                        ptph,
                        one(3, m_run) + grid.contours(2 * chunks, m_run) + records(nk, m_run),
                        "tph, n = {n}, nk = {nk}"
                    );
                    assert_eq!(
                        ptpp,
                        one(3, m_pair) + grid.contours(2 * chunks, m_pair) + records(nk, m_pair),
                        "tpp, n = {n}, nk = {nk}"
                    );
                    assert_eq!(
                        pgw,
                        one(3, 2 * n) + grid.contours(3 * chunks, n) + records(2 * nk, n),
                        "gw, n = {n}, nk = {nk}"
                    );
                    assert_eq!(
                        p2b,
                        grid.contours(4 * chunks, n) + grid.lines(4 * nk, n),
                        "2b, n = {n}, nk = {nk}"
                    );
                }
            }
        }
    }

    #[test]
    fn l2_cluster_objects_match_the_constructors() {
        let solver = solver();
        // the dimer: `d = 4`, a boson `d` sixteen scalar contours and a set
        // as many
        let d = 16.0 * SCALAR;
        let cluster = dimer(false);
        let objects = |kanamori: bool, name: &str, cluster: &Cluster| {
            cluster_objects(kanamori, name, cluster, GRID, &solver).unwrap()
        };
        for (name, bosons, sets, ladders) in [
            ("hf", 0.0, 0.0, 0.0),
            ("2b", 2.0, 0.0, 0.0),
            ("gw", 5.0, 0.0, 1.0),
            ("tpp", 5.0, 0.0, 1.0),
            ("tph", 5.0, 0.0, 1.0),
            ("flex", 17.0, 2.0, 3.0),
            ("toa", 10.0, 2.0, 0.0),
        ] {
            assert_eq!(
                objects(false, name, &cluster),
                Stage {
                    payload: (bosons + sets) * d,
                    workspaces: ladders * VIE2 * 16.0 * 16.0,
                },
                "{name}"
            );
        }
        // with a bond the ladders run in the pair basis: `2 + 4` pairs in
        // the particle-particle channel, `4 + 8` in the particle-hole one
        let bonded = dimer(true);
        assert_eq!(
            objects(false, "tpp", &bonded),
            Stage {
                payload: 5.0 * 36.0 * SCALAR,
                workspaces: VIE2 * 36.0 * 16.0
            }
        );
        assert_eq!(
            objects(false, "tph", &bonded),
            Stage {
                payload: 5.0 * 144.0 * SCALAR,
                workspaces: VIE2 * 144.0 * 16.0
            }
        );
        // the Kanamori atom: `6`, `12` and `16` pairs
        let atom = Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(2.0); 2],
            vec![],
            Coupling::constant(1.5),
        )
        .unwrap()
        .with_kanamori(
            vec![Coupling::constant(0.3); 2],
            vec![Coupling::constant(1.2); 2],
        )
        .unwrap();
        for (name, bosons, sets, ladders) in [
            ("hf", 0.0, 0.0, 0.0),
            ("2b", 0.0, 0.0, 0.0),
            ("gw", 5.0 * 16.0, 0.0, 16.0),
            ("tpp", 5.0 * 36.0, 0.0, 36.0),
            ("tph", 5.0 * 144.0, 0.0, 144.0),
            ("tph-full", 5.0 * 256.0, 0.0, 256.0),
            ("toa", 4.0 * 36.0 + 4.0 * 256.0, 16.0, 0.0),
            ("flex", 5.0 * 36.0 + 5.0 * 256.0, 16.0, 36.0 + 256.0),
        ] {
            assert_eq!(
                objects(true, name, &atom),
                Stage {
                    payload: (bosons + sets) * SCALAR,
                    workspaces: ladders * VIE2 * 16.0
                },
                "{name}"
            );
        }
        // names of the other table
        assert_eq!(
            cluster_objects(false, "tph-full", &cluster, GRID, &solver),
            None
        );
        assert_eq!(
            cluster_objects(false, "migdal", &cluster, GRID, &solver),
            None
        );
    }

    /// The channel of the interaction energy (`docs/theory/channels.md`):
    /// a run with a bond that asks for the total double occupancy keeps
    /// the tagged self-energies and the tagged screened interactions, four
    /// contours of the dimer under `2b` on a cluster table, and nothing
    /// under `hf`, whose channel is its Hartree-Fock part alone; the same
    /// table without the observable, and the table without the bond, keep
    /// none.
    #[test]
    fn l7_channel_adds_the_tagged_sets() {
        let bonded = |name: &str| {
            dimer_table(name).replacen(
                "mu = 1.0\n",
                "v = [{ i = 0, j = 1, v = 0.5 }]\nmu = 1.0\n",
                1,
            )
        };
        let observable = "[observables]\nlist = [\"double_occupancy_total\"]\n";
        let with = |table: &str| {
            estimate(&config(Model::Cluster, table, ""))
                .unwrap()
                .payload
        };
        // one contour of the dimer: a block `4 x 4`
        let set = GRID.contours(1, 4);
        let extra = with(&format!("{}{observable}", bonded("2b"))) - with(&bonded("2b"));
        assert!(
            (extra - 4.0 * set).abs() <= 1e-6 * set,
            "the tagged self-energies and the tagged screened interactions: {extra} against {}",
            4.0 * set
        );
        assert_eq!(
            with(&format!("{}{observable}", bonded("hf"))),
            with(&bonded("hf"))
        );
        assert_eq!(
            with(&format!("{}{observable}", dimer_table("2b"))),
            with(&dimer_table("2b"))
        );
    }

    /// The channel of the interaction energy on a lattice
    /// (`channel_objects`): the ring of four cells with a bond keeps
    /// nothing under `hf`; two sets, the lines of two steps per k point
    /// and spin and two buffers per spin under `2b`; the step records in
    /// place of the lines under `gw`; the step records of two per k point
    /// and two buffers of the pair types under the ladders.
    #[test]
    fn l8_channel_objects_on_a_lattice() {
        let (solver, lattice) = (solver(), ring(4, true));
        let table = Table::Lattice(lattice.clone());
        let (nk, order) = (lattice.nk(), solver.order);
        let copy = GRID.contours(2 * nk, 1);
        let pairs = n_types(&lattice, KPointChannel::Pair);
        // the run folds the particle-hole ladder (V30 of the v5 plan)
        let holes = n_types_of_run(&lattice, KPointChannel::Hole);
        let buffers = |count: usize| count as f64 * SCALAR;
        let sets = 2.0 * copy;
        for (name, expected) in [
            ("hf", 0.0),
            (
                "2b",
                sets + GRID.lines(2 * SPIN * nk, 1) + buffers(2 * SPIN),
            ),
            (
                "2b+migdal",
                sets + GRID.lines(2 * SPIN * nk, 1) + buffers(2 * SPIN),
            ),
            (
                "gw",
                sets + GRID.records(2 * SPIN * nk, 1, order) + buffers(2 * SPIN),
            ),
            (
                "tpp",
                sets + GRID.records(2 * nk, pairs, order) + buffers(2 * pairs * pairs),
            ),
            (
                "tph",
                sets + GRID.records(2 * nk, holes, order) + buffers(2 * holes * holes),
            ),
        ] {
            assert_eq!(
                channel_objects(&table, name, GRID, &solver, copy),
                expected,
                "{name}"
            );
        }
    }

    /// The sets `auxiliaries` builds at its first call on a lattice
    /// (`auxiliary_objects`): the ring of four cells keeps three sets of
    /// `SPIN nk` bosons `n` under `gw`, one under `tpp` and `tph` without
    /// bonds, two under `toa`, five under `flex`, nothing under `hf` and
    /// `2b`; with the bond the ladders keep one set of their pair basis; a
    /// name of a phonon table keeps the sets of its electronic part for a
    /// selection that names a channel alone; a cluster keeps nothing.
    #[test]
    fn l9_auxiliary_objects_on_a_lattice() {
        let plain = ring(4, false);
        let bonded = ring(4, true);
        let nk = plain.nk();
        let sets = |count: usize| count as f64 * SCALAR;
        let table = Table::Lattice(plain.clone());
        for (name, expected) in [
            ("hf", 0.0),
            ("2b", 0.0),
            ("gw", sets(3 * SPIN * nk)),
            ("tpp", sets(SPIN * nk)),
            ("tph", sets(SPIN * nk)),
            ("toa", sets(2 * SPIN * nk)),
            ("flex", sets(5 * SPIN * nk)),
        ] {
            assert_eq!(
                auxiliary_objects(&table, name, GRID, true),
                expected,
                "{name}"
            );
        }
        let table = Table::Lattice(bonded.clone());
        for (channel, name) in [(KPointChannel::Pair, "tpp"), (KPointChannel::Hole, "tph")] {
            let m = n_types(&bonded, channel);
            // a folded ladder rebuilds two sets on the unfolded types (V30
            // of the v5 plan)
            let sets = if n_types_of_run(&bonded, channel) < m {
                2
            } else {
                1
            };
            assert_eq!(
                auxiliary_objects(&table, name, GRID, true),
                GRID.contours(sets * nk, m),
                "{name}"
            );
        }
        // the phonon tables: the electronic part for a selection that names
        // a channel alone
        let table = Table::Lattice(plain);
        for name in ["gw+migdal", "gw+migdal+cross"] {
            let expected = sets(3 * SPIN * nk);
            assert_eq!(
                auxiliary_objects(&table, name, GRID, true),
                expected,
                "{name}"
            );
            assert_eq!(auxiliary_objects(&table, name, GRID, false), 0.0, "{name}");
        }
        for name in ["migdal", "2b+migdal", "2b+migdal+cross"] {
            assert_eq!(auxiliary_objects(&table, name, GRID, true), 0.0, "{name}");
        }
        // a cluster hands out its blocks as stored
        let table = Table::Cluster(dimer(true), false);
        assert_eq!(auxiliary_objects(&table, "gw", GRID, true), 0.0);
    }

    /// The estimate counts those sets when the list of observables asks for
    /// a two-particle table: the ring of four cells under `gw` keeps three
    /// sets of `SPIN nk` bosons more with `two_particle` in the list and
    /// the same workspaces; a cluster keeps nothing more.
    #[test]
    fn l10_estimate_counts_the_auxiliaries() {
        let table = "[lattice]\napproximation = \"gw\"\nnk = [4]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [1.0]\nmu = 0.5\n";
        let observable = "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\nt = [5]\nwindow = 2\nnfft = 64\nquantity = \"chi\"\nchannel = \"charge\"\n";
        let plain = estimate(&config(Model::Lattice, table, "")).unwrap();
        let asked = estimate(&config(Model::Lattice, &format!("{table}{observable}"), "")).unwrap();
        let extra = (3 * SPIN * 4) as f64 * SCALAR;
        assert_eq!(asked.payload - plain.payload, extra);
        assert_eq!(asked.workspaces, plain.workspaces);
        assert_eq!(asked.peak - plain.peak, extra);
        // a cluster: the blocks are handed out as stored
        let observable = "[observables]\nlist = [\"two_particle\"]\n[observables.two_particle]\nt = [5]\nwindow = 2\nnfft = 64\nquantity = \"chi\"\nchannel = \"pp\"\n";
        let plain = estimate(&config(Model::Cluster, &dimer_table("tpp"), "")).unwrap();
        let asked = estimate(&config(
            Model::Cluster,
            &format!("{}{observable}", dimer_table("tpp")),
            "",
        ))
        .unwrap();
        assert_eq!(asked, plain);
    }

    #[test]
    fn l3_estimate_takes_the_largest_stage() {
        // the dimer: a set is `16` scalar contours, a boson `d` as many,
        // the workspaces of `16 x 16` blocks
        let (set, block) = (16.0 * SCALAR, 16.0 * 16.0);
        let stage = |sets: f64, bosons: f64, ladders: f64| {
            let workspaces = (ladders * VIE2 + DYSON) * block;
            MemoryEstimate {
                payload: (sets + bosons) * set,
                workspaces,
                peak: (sets + bosons) * set + workspaces + PROCESS,
            }
        };
        // the self-consistent solve: the three sets of the driver, the
        // ladder and the Dyson workspace
        let solve = estimate(&config(Model::Cluster, &dimer_table("tpp"), "")).unwrap();
        assert_eq!(solve, stage(3.0, 5.0, 1.0));
        // the one-shot mode solves the free base point with a fourth set,
        // a base point named by `solver.base` with five sets and the
        // objects of that approximation
        let free = estimate(&config(
            Model::Cluster,
            &dimer_table("hf"),
            "mode = \"one-shot\"\n",
        ))
        .unwrap();
        assert_eq!(free, stage(4.0, 0.0, 0.0));
        let named = estimate(&config(
            Model::Cluster,
            &dimer_table("hf"),
            "mode = \"one-shot\"\nbase = \"gw\"\n",
        ))
        .unwrap();
        assert_eq!(named, stage(5.0, 5.0, 1.0));
        // the ring of four cells under GW: a set is two scalar contours
        // per k point, a boson `2 n` four bosons `n`; three bosons
        // `2 n` per k point, the polarization and the screened interaction
        // as three bosons `n` per chunk (V23b) and the lines of the step
        // records of the latter, one `Vie2Workspace` of the `2 n` blocks
        // and the Dyson workspace of the two blocks of every k point
        let table = "[lattice]\napproximation = \"gw\"\nnk = [4]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [1.0]\nmu = 0.5\n";
        let resolved = config(Model::Lattice, table, "");
        // the polarization and the screened interaction, per chunk of the
        // k points of the threads
        let buffers = n_chunks(resolved.solver.threads, 4) as f64;
        let gw = estimate(&resolved).unwrap();
        // one Dyson workspace per chunk of the eight blocks
        let chunks = n_chunks(resolved.solver.threads, 8) as f64;
        let workspaces = 16.0 * (4.0 * VIE2 * buffers + chunks * DYSON);
        let payload =
            (4.0 * 18.0 + 3.0 * buffers) * SCALAR + GRID.records(8, 1, resolved.solver.order);
        assert_eq!(
            gw,
            MemoryEstimate {
                payload,
                workspaces,
                peak: payload + workspaces + PROCESS,
            }
        );
    }

    #[test]
    fn l4_estimate_counts_the_probe_solves() {
        // the dimer under the particle-particle ladder
        let (set, block) = (16.0 * SCALAR, 16.0 * 16.0);
        let workspaces = (VIE2 + DYSON) * block;
        let wigner = |t: i64| WignerSpec {
            t: vec![t],
            window: 2,
            nfft: 64,
            window_shape: WindowShape::Hann,
            omega_max: None,
        };
        let mut config = config(Model::Cluster, &dimer_table("tpp"), "");
        config.observables = Observables {
            list: vec![ObservableSpec {
                kind: ObservableKind::OpticalConductivity,
                wigner: Some(wigner(18)),
                pade: None,
                two_particle: None,
                equal_time: None,
                optical: Some(OpticalSpec {
                    axes: vec![0],
                    response: Response::Conserving,
                    ..OpticalSpec::default()
                }),
                ks: Vec::new(),
                orbs: Vec::new(),
            }],
        };
        // the last probe step with its window is the last step of the
        // run: the probe grid is the grid of the run, and the probe stage
        // keeps one set more than the solve
        assert_eq!(
            estimate(&config),
            Some(MemoryEstimate {
                payload: 9.0 * set,
                workspaces,
                peak: 9.0 * set + workspaces + PROCESS,
            })
        );
        // a probe step well inside the run: the probe grid is the smaller
        // one, the solve of the run stays the peak
        config.observables.list[0].wigner = Some(wigner(5));
        assert_eq!(
            estimate(&config),
            Some(MemoryEstimate {
                payload: 8.0 * set,
                workspaces,
                peak: 8.0 * set + workspaces + PROCESS,
            })
        );
    }

    #[test]
    fn l5_summary_and_warning() {
        let estimate = MemoryEstimate {
            payload: 1.5e9,
            workspaces: 0.25e9,
            peak: 1.75e9,
        };
        assert_eq!(
            estimate.summary(None),
            "memory.payload = 1.5\nmemory.workspaces = 0.25\nmemory.estimated_peak = 1.75\n"
        );
        assert_eq!(
            estimate.summary(Some(1e9)),
            "memory.payload = 1.5\nmemory.workspaces = 0.25\nmemory.estimated_peak = 1.75\nmemory.budget = 1\n"
        );
        // the warning above the budget alone
        assert_eq!(estimate.warning(None), None);
        assert_eq!(estimate.warning(Some(2e9)), None);
        assert_eq!(
            estimate.warning(Some(1e9)),
            Some(
                "warning: the run is estimated to keep 1.75 GB at its peak, above the memory budget of 1 GB"
                    .to_string(),
            )
        );
        // the budget of the command line is in GiB; the one of the
        // machine is read from `/proc/meminfo` where the file exists
        assert_eq!(budget(Some(0.5)), Some(0.5 * 1024.0 * 1024.0 * 1024.0));
        assert!(budget(None).is_none_or(|bytes| bytes > 0.0));
    }

    /// The phonon tables count their probe stage (V19): `[holstein]`
    /// takes no analytic kernel, also at `g = 0` on a free lattice, and
    /// the probe contours allocate the steps that carry the step of the
    /// run exactly (`run::probe::probe_steps`).
    #[test]
    fn l6_phonon_tables_count_the_probe_stage() {
        let observables = |t: i64| Observables {
            list: vec![ObservableSpec {
                kind: ObservableKind::OpticalConductivity,
                wigner: Some(WignerSpec {
                    t: vec![t],
                    window: 2,
                    nfft: 64,
                    window_shape: WindowShape::Hann,
                    omega_max: None,
                }),
                pade: None,
                two_particle: None,
                equal_time: None,
                optical: Some(OpticalSpec {
                    axes: vec![0],
                    response: Response::Conserving,
                    ..OpticalSpec::default()
                }),
                ks: Vec::new(),
                orbs: Vec::new(),
            }],
        };
        // the free ring of four cells as a phonon table at `g = 0`
        let table = "[holstein]\napproximation = \"migdal\"\nnk = [4]\nhopping = [{ oi = 0, oj = 0, r = [1], t = -1.0 }]\nu = [0.0]\nmu = 0.5\ng = 0.0\nomega = 1.0\n";
        // the last probe step with its window is the last step of the
        // run: the probe stage keeps one set more than the solve, the five
        // bosons of Migdal, its two buffers (the screened propagator and
        // the scratch of the correlation terms, the second since V25 of the
        // v5 plan), the lines of its step records (V23b), its scratch and
        // its phonon solver included
        let mut config = config(Model::Holstein, table, "");
        config.solver = solver();
        config.observables = observables(18);
        let (copy, workspaces) = (8.0 * SCALAR, DYSON * 16.0 + VIE2 * 16.0);
        let payload = 4.0 * copy + 30.0 * SCALAR + GRID.records(4, 1, solver().order);
        assert_eq!(
            estimate(&config),
            Some(MemoryEstimate {
                payload,
                workspaces,
                peak: payload + workspaces + PROCESS,
            })
        );
        // `12` steps of `0.05` cannot carry the step: the probe contours
        // of a probe grid of `12` steps take `13`, the grid of the run,
        // and the probe stage is the peak on that grid
        config.solver = Solver {
            nt: 13,
            tmax: 0.65,
            ..solver()
        };
        config.observables = observables(10);
        let grid = Grid { nt: 13, ntau: 24 };
        let (copy, scalar) = (grid.contours(8, 1), grid.contours(1, 1));
        let workspaces = grid.vie2(4, 1) + grid.dyson(4, 1);
        assert_eq!(probe_steps(0.65 / 13.0, 12), 13);
        let payload = 4.0 * copy + 30.0 * scalar + grid.records(4, 1, 4);
        assert_eq!(
            estimate(&config),
            Some(MemoryEstimate {
                payload,
                workspaces,
                peak: payload + workspaces + PROCESS,
            })
        );
    }
}
