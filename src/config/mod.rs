//
// Project : QuYuan (曲院)
// File    : src/config/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : configuration: the module tree
//

//! Configuration: TOML subset parser, profile merging and typed config.
//! The modules are private; the public surface is re-exported here.

mod cluster;
mod holstein;
mod lattice;
mod merge;
mod observables;
mod toml;
mod typed;
mod value;

pub use cluster::{ClusterSpec, DriveSpec, Target};
pub use holstein::HolsteinSpec;
pub use lattice::{LatticeSpec, LatticeTerm, PulseSpec};
pub use observables::{
    ObservableKind, ObservableSpec, Observables, OpticalSpec, PadeSpec, Response, TwoParticleSpec,
    WignerSpec,
};
pub use typed::{Config, ElementSpec, MatsubaraSolver};
pub use typed::{Mode, Model, Output, Overrides, Preset, Solver};
pub use value::Diag;

pub use observables::DEFAULT_EPS;

pub use toml::parse;
pub use typed::{default_threads, resolve};
