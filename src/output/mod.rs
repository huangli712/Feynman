//
// Project : QuYuan (曲院)
// File    : src/output/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : plain-text table output
//

//! Plain-text table output: a `#` header line with the column names, then
//! one line per row, values separated by single spaces.

mod table;

pub use table::{WriteError, write_table};
