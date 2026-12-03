//
// Project : QuYuan (曲院)
// File    : src/lib.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : crate root: the crate documentation and the module tree
//

//! Feynman: nonequilibrium many-body perturbation theory on the
//! Kadanoff-Baym contour, built on the `kadanoffbaym` numerical kernels.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod config;
pub mod driver;
pub mod ed;
pub mod greens;
pub mod kernels;
pub mod model;
pub mod observables;
pub mod output;
pub mod run;
pub mod sigma;
