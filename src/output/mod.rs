//
// Project : QuYuan (曲院)
// File    : src/output/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : plain-text output
//

//! Plain-text output: tables with a `#` header line of the column names
//! and one line per row (`table`), and the selected components of a
//! `GreenSet` (`components`). Every file is written atomically: a
//! temporary file renamed over the target once complete.

mod components;
mod table;

pub use components::{Element, ReadError};
pub use table::WriteError;

pub use components::{block, block_text, read_block, write_block};
pub use table::{write_table, write_text};
