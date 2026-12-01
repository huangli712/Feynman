//
// Project : QuYuan (曲院)
// File    : src/config/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : configuration: the module tree
//

//! Configuration: TOML subset parser, profile merging and typed config.

pub mod merge;
pub mod toml;
pub mod typed;
pub mod value;
