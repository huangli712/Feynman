//
// Project : QuYuan (曲院)
// File    : src/run/output.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the output files of a run
//

//! The output files of a run: the directory, the tables of the
//! observables and the selected components of the Green's function of
//! `[output]` (`blocks` and `elements`), written atomically by the
//! `output` module.

use std::fs;
use std::path::{Path, PathBuf};

use crate::config::Output;
use crate::greens::GreenSet;
use crate::output::{Element, write_block, write_table};

use crate::run::RunError;

/// Creates the output directory; the names of the files are relative
/// to it.
pub(super) fn prepare_dir(dir: &str) -> Result<PathBuf, RunError> {
    fs::create_dir_all(dir).map_err(|e| RunError::Io(format!("cannot create `{dir}`: {e}")))?;
    Ok(PathBuf::from(dir))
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

/// Writes the selected components of the Green's function `g` of
/// `[output]` and returns the names of the files: the block of every
/// spin block of the selected k points in the text format of the library
/// (`g_k{k}_s{spin}.txt`), and the four components of every selected
/// element (`g_k{k}_s{spin}_{i}{j}_{component}.dat`).
pub(super) fn components(
    dir: &Path,
    output: &Output,
    g: &GreenSet,
    hstep: f64,
    dtau: f64,
) -> Result<Vec<String>, RunError> {
    let mut files = Vec::new();
    for &k in &output.blocks {
        for spin in 0..g.blocks_per_point() {
            let name = format!("g_k{k}_s{spin}.txt");
            write_block(g, k, spin, &dir.join(&name))?;
            files.push(name);
        }
    }
    for element in &output.elements {
        let prefix = format!(
            "g_k{}_s{}_{}{}",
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
