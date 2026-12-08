//
// Project : QuYuan (曲院)
// File    : tests/util/tables.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the file helpers of the integration tests
//

//! The file helpers of the integration tests: a scratch directory under
//! the system temp dir, the reader of the output tables of the binary (a
//! `# col1 col2` header, one row per line) and the path of the golden
//! standard of the active test profile.

use std::env;
use std::fs;
use std::path::Path;
use std::path::PathBuf;
use std::process;

use crate::util::is_release;

/// A fresh directory under the system temp dir for the case `tag`.
pub fn scratch(tag: &str) -> PathBuf {
    let dir = env::temp_dir().join(format!("feynman-tests-{}-{tag}", process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// The rows of a table file (the `#` header skipped).
pub fn read_table(path: &Path) -> Vec<Vec<f64>> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse::<f64>().unwrap())
                .collect()
        })
        .collect()
}

/// The golden standard `stem` of the active test profile:
/// `tests/golden/{stem}.txt` in the quick profile and
/// `tests/golden/{stem}-release.txt` in the release profile.
pub fn golden_path(stem: &str) -> PathBuf {
    let name = if is_release() {
        format!("{stem}-release.txt")
    } else {
        format!("{stem}.txt")
    };
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("golden")
        .join(name)
}
