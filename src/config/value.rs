//
// Project : QuYuan (曲院)
// File    : src/config/value.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the generic value tree and the diagnostic type shared by the
//           configuration layers
//

//! Generic value tree shared by the TOML parser, the profile merger and the
//! typed configuration layer, plus the diagnostic type used for every
//! configuration error.

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

/// One key of a table, with the 1-based source line of its definition
/// (0 for values that do not come from a file).
#[derive(Clone, Debug, PartialEq)]
pub struct Entry {
    /// Key.
    pub key: String,

    /// 1-based source line, 0 if synthetic.
    pub line: usize,

    /// Value.
    pub value: Value,
}

/// An insertion-ordered table with unique keys.
#[derive(Clone, Debug, PartialEq)]
pub struct Table {
    /// Entries in source order; keys are unique.
    pub entries: Vec<Entry>,

    /// How the table was created.
    pub origin: Origin,
}

impl Table {
    /// A new empty table with the given origin.
    pub fn new(origin: Origin) -> Self {
        Table {
            entries: Vec::new(),
            origin,
        }
    }

    /// Number of entries.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Whether the table has no entries.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Looks a key up.
    pub fn get(&self, key: &str) -> Option<&Value> {
        self.entry(key).map(|entry| &entry.value)
    }

    /// Looks a key up, returning the whole entry.
    pub fn entry(&self, key: &str) -> Option<&Entry> {
        self.entries.iter().find(|entry| entry.key == key)
    }

    /// Mutable access to the value of a key.
    pub fn get_mut(&mut self, key: &str) -> Option<&mut Value> {
        self.entries
            .iter_mut()
            .find(|entry| entry.key == key)
            .map(|entry| &mut entry.value)
    }

    /// Mutable access to the table held by a key.
    pub fn table_mut(&mut self, key: &str) -> Option<&mut Table> {
        self.get_mut(key)?.as_table_mut()
    }

    /// Source line of a key, or 0 when absent or synthetic.
    pub fn line_of(&self, key: &str) -> usize {
        self.entry(key).map_or(0, |entry| entry.line)
    }

    /// Pushes a key; the caller guarantees the key is absent.
    pub fn push(&mut self, key: String, line: usize, value: Value) {
        self.entries.push(Entry { key, line, value });
    }

    /// Resolves a non-empty dotted path (`["solver", "nt"]`) inside the
    /// tree; an empty path yields `None` (use the table itself instead).
    pub fn lookup(&self, path: &[&str]) -> Option<&Value> {
        let (first, rest) = path.split_first()?;
        let value = self.get(first)?;
        rest.iter()
            .try_fold(value, |current, key| current.as_table()?.get(key))
    }
}

/// A configuration error carrying the full dotted key path and, when the
/// error is tied to a source line, its 1-based line number.
///
/// Missing keys carry the path of the missing key and no line; command-line
/// errors carry the option name as the path.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Diag {
    /// Full dotted key path (`solver.nt`), a table path, or an option name.
    pub path: String,

    /// 1-based source line, when the error is tied to one.
    pub line: Option<usize>,

    /// Human-readable description.
    pub message: String,
}

impl Diag {
    /// Diagnostic at a known source line.
    pub fn at(path: &str, line: usize, message: impl Into<String>) -> Self {
        Diag {
            path: path.to_string(),
            line: Some(line),
            message: message.into(),
        }
    }

    /// Diagnostic without a source line (missing key, command line).
    pub fn nowhere(path: &str, message: impl Into<String>) -> Self {
        Diag {
            path: path.to_string(),
            line: None,
            message: message.into(),
        }
    }
}

impl Display for Diag {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match (self.line, self.path.is_empty()) {
            (Some(line), true) => write!(f, "line {line}: {}", self.message),
            (Some(line), false) => {
                write!(f, "{} (line {line}): {}", self.path, self.message)
            }
            (None, true) => write!(f, "{}", self.message),
            (None, false) => write!(f, "{}: {}", self.path, self.message),
        }
    }
}

impl Error for Diag {}

/// How a table came into existence; decides which later definitions clash.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Origin {
    /// Declared by a `[a]` or `[[a]]` header.
    Header,

    /// Created as an intermediate of a dotted key (`a.b = 1` makes `a`).
    DottedKey,

    /// Created implicitly as the parent of a header (`[a.b]` makes `a`).
    Implicit,

    /// An inline table `{ ... }`, closed to later extension.
    Inline,
}

/// A TOML subset value.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    /// Basic string.
    String(String),

    /// Decimal integer.
    Integer(i64),

    /// Finite float.
    Float(f64),

    /// `true` or `false`.
    Boolean(bool),

    /// Static array; wholesale replaced when merging.
    Array(Vec<Value>),

    /// Array of tables written with `[[a]]`.
    TableArray(Vec<Table>),

    /// Table.
    Table(Table),
}

impl Value {
    /// Name of the value type used in diagnostics.
    pub fn type_name(&self) -> &'static str {
        match self {
            Value::String(_) => "string",
            Value::Integer(_) => "integer",
            Value::Float(_) => "float",
            Value::Boolean(_) => "boolean",
            Value::Array(_) => "array",
            Value::TableArray(_) => "array of tables",
            Value::Table(_) => "table",
        }
    }

    /// Returns the table variant, if this value is a table.
    pub fn as_table(&self) -> Option<&Table> {
        match self {
            Value::Table(table) => Some(table),
            _ => None,
        }
    }

    /// Mutable counterpart of [`Value::as_table`].
    pub fn as_table_mut(&mut self) -> Option<&mut Table> {
        match self {
            Value::Table(table) => Some(table),
            _ => None,
        }
    }
}

/// Joins a parent path and a key into one dotted path.
pub fn join_path(parent: &str, key: &str) -> String {
    if parent.is_empty() {
        key.to_string()
    } else {
        format!("{parent}.{key}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Table {
        let mut solver = Table::new(Origin::Header);
        solver.push("nt".to_string(), 2, Value::Integer(400));
        let mut root = Table::new(Origin::Implicit);
        root.push("solver".to_string(), 1, Value::Table(solver));
        root
    }

    #[test]
    fn join_path_root_and_nested() {
        assert_eq!(join_path("", "nt"), "nt");
        assert_eq!(join_path("solver", "nt"), "solver.nt");
    }

    #[test]
    fn diag_display_with_and_without_line() {
        assert_eq!(
            Diag::at("solver.nt", 3, "boom").to_string(),
            "solver.nt (line 3): boom"
        );
        assert_eq!(
            Diag::nowhere("--threads", "bad").to_string(),
            "--threads: bad"
        );
    }

    #[test]
    fn lookup_walks_nested_tables() {
        let root = sample();
        assert_eq!(root.lookup(&["solver", "nt"]), Some(&Value::Integer(400)));
        assert_eq!(root.lookup(&["solver", "nt", "x"]), None);
        assert_eq!(root.lookup(&["solver"]), root.get("solver"));
    }

    #[test]
    fn line_of_reports_entry_line() {
        let root = sample();
        assert_eq!(root.line_of("solver"), 1);
        assert_eq!(root.line_of("missing"), 0);
    }

    #[test]
    fn type_name_covers_every_variant() {
        let table = Table::new(Origin::Inline);
        assert_eq!(Value::String(String::new()).type_name(), "string");
        assert_eq!(Value::Integer(0).type_name(), "integer");
        assert_eq!(Value::Float(0.0).type_name(), "float");
        assert_eq!(Value::Boolean(true).type_name(), "boolean");
        assert_eq!(Value::Array(Vec::new()).type_name(), "array");
        assert_eq!(Value::TableArray(Vec::new()).type_name(), "array of tables");
        assert_eq!(Value::Table(table).type_name(), "table");
    }
}
