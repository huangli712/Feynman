//
// Project : QuYuan (曲院)
// File    : src/output/table.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the atomic writer of plain-text tables
//

//! The atomic writer of plain-text tables: `#` header line, one line per
//! row, `fmt_g17` cells, a temporary file renamed over the target.

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use kadanoffbaym::io::fmt_g17;

/// Failure of [`write_table`].
#[derive(Debug)]
pub enum WriteError {
    /// A value in the table is not finite.
    NonFinite {
        /// 0-based row of the value.
        row: usize,
        /// 0-based column of the value.
        column: usize,
        /// The offending value.
        value: f64,
    },

    /// I/O failure on `path`.
    Io {
        /// File the failure happened on.
        path: PathBuf,
        /// Underlying error.
        source: io::Error,
    },
}

impl Display for WriteError {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            WriteError::NonFinite { row, column, value } => {
                write!(f, "non-finite value {value} at row {row}, column {column}")
            }
            WriteError::Io { path, source } => write!(f, "{}: {source}", path.display()),
        }
    }
}

impl Error for WriteError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            WriteError::Io { source, .. } => Some(source),
            WriteError::NonFinite { .. } => None,
        }
    }
}

/// Renders the table text; every value must be finite.
fn render(columns: &[&str], rows: &[impl AsRef<[f64]>]) -> Result<String, WriteError> {
    let mut text = String::from("# ");
    for column in columns {
        text.push_str(column);
        text.push(' ');
    }
    text.pop();
    text.push('\n');
    for (row, cells) in rows.iter().enumerate() {
        let cells = cells.as_ref();
        assert_eq!(
            cells.len(),
            columns.len(),
            "row {row} has {} cells, expected {}",
            cells.len(),
            columns.len()
        );
        for (column, value) in cells.iter().enumerate() {
            if !value.is_finite() {
                return Err(WriteError::NonFinite {
                    row,
                    column,
                    value: *value,
                });
            }
            text.push_str(&fmt_g17(*value));
            text.push(' ');
        }
        text.pop();
        text.push('\n');
    }
    Ok(text)
}

/// Writes `text` atomically: the text goes to `<path>.tmp` first and
/// is renamed over `path` once complete, so the target keeps its
/// previous content on any failure.
pub fn write_text(path: &Path, text: &str) -> Result<(), WriteError> {
    let mut tmp_name = path.file_name().unwrap_or_default().to_os_string();
    tmp_name.push(".tmp");
    let tmp = path.with_file_name(tmp_name);
    if let Err(source) = fs::write(&tmp, text).and_then(|()| fs::rename(&tmp, path)) {
        let _ = fs::remove_file(&tmp);
        return Err(WriteError::Io { path: tmp, source });
    }
    Ok(())
}

/// Writes a table atomically: the text goes to `<path>.tmp` first and is
/// renamed over `path` once complete, so the target keeps its previous
/// content on any failure. Every value must be finite.
pub fn write_table(
    path: &Path,
    columns: &[&str],
    rows: &[impl AsRef<[f64]>],
) -> Result<(), WriteError> {
    let text = render(columns, rows)?;
    write_text(path, &text)
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::env;
    use std::path::PathBuf;
    use std::process;
    use std::sync::atomic::{AtomicUsize, Ordering};

    static COUNTER: AtomicUsize = AtomicUsize::new(0);

    /// Fresh directory under the system temp dir, unique per call.
    fn scratch() -> PathBuf {
        let dir = env::temp_dir().join(format!(
            "feynman-output-{}-{}",
            process::id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    /// Finite values are written with `fmt_g17` and the temp file is gone.
    #[test]
    fn finite_values_use_fmt_g17() {
        let dir = scratch();
        let path = dir.join("table.dat");
        write_table(&path, &["t", "n"], &[[0.0, 1.0], [0.5, 1.0 / 3.0]]).unwrap();
        let text = fs::read_to_string(&path).unwrap();
        assert_eq!(text, "# t n\n0 1\n0.5 0.33333333333333331\n");
        assert!(!dir.join("table.dat.tmp").exists());
        fs::remove_dir_all(dir).unwrap();
    }

    /// A table without rows has only the header line.
    #[test]
    fn empty_table_has_only_the_header() {
        let dir = scratch();
        let path = dir.join("empty.dat");
        let rows: [[f64; 2]; 0] = [];
        write_table(&path, &["t", "n"], &rows).unwrap();
        assert_eq!(fs::read_to_string(&path).unwrap(), "# t n\n");
        fs::remove_dir_all(dir).unwrap();
    }

    /// NaN and infinities are rejected before any file is touched.
    #[test]
    fn non_finite_values_are_rejected_before_writing() {
        let dir = scratch();
        let path = dir.join("bad.dat");
        let error = write_table(&path, &["a", "b"], &[[1.0, 2.0], [3.0, f64::NAN]]).unwrap_err();
        assert!(
            matches!(error, WriteError::NonFinite { row: 1, column: 1, value } if value.is_nan())
        );
        let error = write_table(&path, &["a", "b"], &[[f64::INFINITY, 0.0]]).unwrap_err();
        assert!(
            matches!(error, WriteError::NonFinite { row: 0, column: 0, value } if value == f64::INFINITY)
        );
        let error = write_table(&path, &["a", "b"], &[[f64::NEG_INFINITY, 0.0]]).unwrap_err();
        assert!(
            matches!(error, WriteError::NonFinite { row: 0, column: 0, value } if value == f64::NEG_INFINITY)
        );
        assert!(!path.exists());
        assert!(!dir.join("bad.dat.tmp").exists());
        fs::remove_dir_all(dir).unwrap();
    }

    /// A rejected table leaves the previous content of the target.
    #[test]
    fn target_is_left_untouched_on_failure() {
        let dir = scratch();
        let path = dir.join("keep.dat");
        fs::write(&path, "OLD").unwrap();
        let error = write_table(&path, &["a", "b"], &[[1.0, 2.0], [f64::NAN, 0.0]]).unwrap_err();
        assert!(matches!(error, WriteError::NonFinite { .. }));
        assert_eq!(fs::read_to_string(&path).unwrap(), "OLD");
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 1);
        fs::remove_dir_all(dir).unwrap();
    }

    /// An existing target is replaced in one rename.
    #[test]
    fn existing_target_is_replaced_atomically() {
        let dir = scratch();
        let path = dir.join("replace.dat");
        fs::write(&path, "OLD").unwrap();
        write_table(&path, &["x"], &[[7.5]]).unwrap();
        assert_eq!(fs::read_to_string(&path).unwrap(), "# x\n7.5\n");
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 1);
        fs::remove_dir_all(dir).unwrap();
    }

    /// A missing directory is an I/O error and leaves no temp file.
    #[test]
    fn missing_directory_is_an_io_error_without_temp_file() {
        let dir = scratch();
        let path = dir.join("no_such_dir").join("table.dat");
        let error = write_table(&path, &["x"], &[[1.0]]).unwrap_err();
        match error {
            WriteError::Io { source, .. } => assert_eq!(source.kind(), io::ErrorKind::NotFound),
            other => panic!("{other:?}"),
        }
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 0);
        fs::remove_dir_all(dir).unwrap();
    }

    /// An I/O failure names the temp file and keeps the target.
    #[test]
    fn io_error_reports_the_temp_path_and_keeps_the_target() {
        let dir = scratch();
        let path = dir.join("table.dat");
        fs::write(&path, "OLD").unwrap();
        // a directory in place of the temp file makes the write fail
        fs::create_dir(dir.join("table.dat.tmp")).unwrap();
        let error = write_table(&path, &["x"], &[[1.0]]).unwrap_err();
        match &error {
            WriteError::Io { path, source } => {
                assert_eq!(path, &dir.join("table.dat.tmp"));
                assert_eq!(source.kind(), io::ErrorKind::IsADirectory);
            }
            other => panic!("{other:?}"),
        }
        assert!(
            error
                .to_string()
                .starts_with(&dir.join("table.dat.tmp").display().to_string())
        );
        assert_eq!(fs::read_to_string(&path).unwrap(), "OLD");
        fs::remove_dir_all(dir).unwrap();
    }
}
