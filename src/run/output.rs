//
// Project : QuYuan (曲院)
// File    : src/run/output.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the output files of a run
//

//! The output files of a run: the directory, the summary `summary.txt`
//! written before the solve, the tables of the observables, the selected
//! components of the Green's function and of the self-energy of
//! `[output]` (`blocks`, `elements`, `sigma_blocks`, `sigma_elements`),
//! and the files of a failed solve (`failure.txt`); everything is
//! written atomically by the `output` module.

use std::fs;
use std::path::{Path, PathBuf};

use kadanoffbaym::io::fmt_g17;

use crate::config::{Config, ElementSpec, Output};
use crate::driver::DriverError;
use crate::greens::GreenSet;

use crate::output::{Element, write_block, write_table, write_text};

use crate::run::RunError;
use crate::run::memory::estimate;

/// Creates the output directory; the names of the files are relative
/// to it.
pub(super) fn prepare_dir(dir: &str) -> Result<PathBuf, RunError> {
    fs::create_dir_all(dir).map_err(|e| RunError::Io(format!("cannot create `{dir}`: {e}")))?;
    Ok(PathBuf::from(dir))
}

/// The first file of the output directory, written before the solve:
/// `summary.txt`, the summary of the dry run, the memory lines of the
/// estimate of `run::memory` (the line `memory.budget` at the budget
/// `budget` of the precheck, in bytes) and the version of the crate.
/// Returns the name of the file.
pub(super) fn summary(
    dir: &Path,
    config: &Config,
    budget: Option<f64>,
) -> Result<String, RunError> {
    let memory = estimate(config).map_or_else(String::new, |e| e.summary(budget));
    let text = format!(
        "{config}{memory}feynman.version = {}\n",
        env!("CARGO_PKG_VERSION")
    );
    write_text(&dir.join("summary.txt"), &text)?;
    Ok("summary.txt".to_string())
}

/// Writes a table and returns the name of its file.
pub(super) fn table(
    dir: &Path,
    name: &str,
    header: &[&str],
    rows: Vec<Vec<f64>>,
) -> Result<String, RunError> {
    write_table(&dir.join(name), header, &rows)?;
    Ok(name.to_string())
}

/// Writes the selected components of the two-time function `g`, named
/// `name` in the files (`g` or `sigma`), and returns the names of the
/// files: the block of every spin block of the selected k points in the
/// text format of the library (`{name}_k{k}_s{spin}.txt`), and the four
/// components of every selected element
/// (`{name}_k{k}_s{spin}_{i}{j}_{component}.dat`).
#[allow(clippy::too_many_arguments)]
pub(super) fn components(
    dir: &Path,
    name: &str,
    blocks: &[usize],
    elements: &[ElementSpec],
    g: &GreenSet,
    hstep: f64,
    dtau: f64,
) -> Result<Vec<String>, RunError> {
    let mut files = Vec::new();
    for &k in blocks {
        for spin in 0..g.blocks_per_point() {
            let file = format!("{name}_k{k}_s{spin}.txt");
            write_block(g, k, spin, &dir.join(&file))?;
            files.push(file);
        }
    }
    for element in elements {
        let prefix = format!(
            "{name}_k{}_s{}_{}{}",
            element.k, element.spin, element.i, element.j
        );
        let e = Element::new(
            g,
            element.k,
            element.spin,
            element.i,
            element.j,
            hstep,
            dtau,
        );
        e.write(&dir.join(&prefix))?;
        for component in ["mat", "ret", "less", "lmix"] {
            files.push(format!("{prefix}_{component}.dat"));
        }
    }
    Ok(files)
}

/// What a failed solve leaves in the output directory: `failure.txt`
/// with the error of the driver, its stage, its KB step and the real
/// time of the step, and the Green's blocks of `blocks` of `[output]`
/// in the format of a completed run (`g_k{k}_s{spin}.txt`), the iterate
/// of the last completed iteration of the step. The files of a completed
/// run are not written. An error of the dump itself is not reported: the
/// failure of the solve is.
pub(super) fn failure(dir: &Path, output: &Output, g: &GreenSet, error: &DriverError, dt: f64) {
    let (stage, kb_step) = match error {
        DriverError::Inner(stage, kb_step, _) => (stage, kb_step),
        DriverError::NotConverged { stage, kb_step, .. }
        | DriverError::Residual { stage, kb_step, .. } => (stage, kb_step),
    };
    // the real time of the KB step; the Matsubara axis has none
    let t = if *kb_step >= 1 {
        (*kb_step - 1) as f64 * dt
    } else {
        0.0
    };
    let text = format!(
        "# the run stopped at the step below: no solution was produced\n\
         # the Green's blocks written with this file hold the iterate of the\n\
         # last completed iteration of that step\n\
         error = {error}\n\
         stage = {stage}\n\
         kb_step = {kb_step}\n\
         t = {}\n",
        fmt_g17(t)
    );
    if write_text(&dir.join("failure.txt"), &text).is_err() {
        return;
    }
    for &k in &output.blocks {
        for spin in 0..g.blocks_per_point() {
            let _ = write_block(g, k, spin, &dir.join(format!("g_k{k}_s{spin}.txt")));
        }
    }
}
