//
// Project : QuYuan (曲院)
// File    : tests/scale.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : integration tests of the scale inputs
//

//! The twelve scale inputs of `configs/scale/` through the library
//! (`parse`, `resolve`, `execute`): every file is a valid configuration of
//! its model (`p7-` a cluster, `p8-` a Kanamori model) and its undriven
//! run conserves the particle number and the energy. The drifts `|dN|/N`
//! and `|dE|/N` of the report are frozen at three times the values
//! measured on 2026-12-07 (`docs/acceptance/v4-index.md`). The files carry
//! no presets, so the solver table is the one of the file (the grid of the
//! scale measurement) and the values are the same in both test profiles;
//! `threads` is overridden to 4 and the output goes to a scratch directory.
//! The three inputs whose run takes more than a minute (`p7-chain4-tph`,
//! `p8-chain4-tph`, `p8-dimer-tph`) are ignored: run them with
//! `cargo test --test scale -- --ignored`.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use std::fs;
use std::path::Path;
use std::time::Instant;

use feynman::config::{Model, Overrides, Preset};

use feynman::config::{parse, resolve};

use feynman::run::execute;

use util::scratch;

/// Runs the scale input `name` of `model`: the drifts `|dN|/N` and
/// `|dE|/N` of the report and the wall time in seconds.
fn scale_input(name: &str, model: Model) -> (f64, f64, f64) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("configs")
        .join("scale")
        .join(name);
    let root = parse(&fs::read_to_string(&path).unwrap()).unwrap();
    let dir = scratch(&format!("scale-{}", name.trim_end_matches(".toml")));
    let overrides = Overrides {
        threads: Some("4".to_string()),
        output_dir: Some(dir.display().to_string()),
    };
    let config = resolve(&root, model, Preset::Default, &overrides).unwrap();
    let start = Instant::now();
    let report = execute(&config, &mut |_| {}).unwrap();
    let _ = fs::remove_dir_all(&dir);
    (
        report.drift_n,
        report.drift_e,
        start.elapsed().as_secs_f64(),
    )
}

/// One scale input: the drifts stay within the frozen thresholds.
fn scale_check(name: &str, model: Model, tol_n: f64, tol_e: f64) {
    let (drift_n, drift_e, seconds) = scale_input(name, model);
    eprintln!("{name}: drift_n {drift_n:.3e}, drift_e {drift_e:.3e}, {seconds:.1} s");
    assert!(drift_n <= tol_n, "{name}: drift_n {drift_n:.3e}");
    assert!(drift_e <= tol_e, "{name}: drift_e {drift_e:.3e}");
}

/// A test of one scale input; the trailing `ignored` marks the slow ones.
macro_rules! scale_case {
    ($name:ident, $file:expr, $model:expr, $tol_n:expr, $tol_e:expr) => {
        #[test]
        fn $name() {
            scale_check($file, $model, $tol_n, $tol_e);
        }
    };
    ($name:ident, $file:expr, $model:expr, $tol_n:expr, $tol_e:expr, ignored) => {
        #[test]
        #[ignore]
        fn $name() {
            scale_check($file, $model, $tol_n, $tol_e);
        }
    };
}

scale_case!(
    p7_chain4_tph,
    "p7-chain4-tph.toml",
    Model::Cluster,
    4.11e-6,
    1.29e-5,
    ignored
);
scale_case!(
    p7_chain4_tpp,
    "p7-chain4-tpp.toml",
    Model::Cluster,
    3.81e-6,
    1.02e-5
);
scale_case!(
    p7_dimer_tph,
    "p7-dimer-tph.toml",
    Model::Cluster,
    5.39e-6,
    3.37e-6
);
scale_case!(
    p7_dimer_tpp,
    "p7-dimer-tpp.toml",
    Model::Cluster,
    5.04e-6,
    2.46e-6
);
scale_case!(
    p8_atom_gw,
    "p8-atom-gw.toml",
    Model::Kanamori,
    4.91e-5,
    4.86e-5
);
scale_case!(
    p8_atom_tph,
    "p8-atom-tph.toml",
    Model::Kanamori,
    3.21e-5,
    1.79e-4
);
scale_case!(
    p8_atom_tpp,
    "p8-atom-tpp.toml",
    Model::Kanamori,
    5.25e-6,
    3.05e-5
);
scale_case!(
    p8_chain4_tph,
    "p8-chain4-tph.toml",
    Model::Kanamori,
    1.05e-3,
    7.39e-3,
    ignored
);
scale_case!(
    p8_chain4_tpp,
    "p8-chain4-tpp.toml",
    Model::Kanamori,
    9.11e-4,
    2.88e-3
);
scale_case!(
    p8_dimer_gw,
    "p8-dimer-gw.toml",
    Model::Kanamori,
    3.03e-4,
    6.01e-4
);
scale_case!(
    p8_dimer_tph,
    "p8-dimer-tph.toml",
    Model::Kanamori,
    3.82e-5,
    2.99e-4,
    ignored
);
scale_case!(
    p8_dimer_tpp,
    "p8-dimer-tpp.toml",
    Model::Kanamori,
    1.71e-5,
    1.08e-4
);
