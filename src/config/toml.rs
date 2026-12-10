//
// Project : QuYuan (曲院)
// File    : src/config/toml.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : parser for the TOML subset of PLAN.md appendix C.1
//

//! Parser for the TOML subset of PLAN.md appendix C.1.
//!
//! Supported: `[a]` and `[a.b]` headers, dotted keys, `#` comments, basic
//! strings, decimal integers and floats, booleans, single-line arrays,
//! inline tables and arrays of tables `[[a]]`. Every diagnostic carries the
//! 1-based source line; the path names the key being defined when known.

use std::mem::discriminant;

use crate::config::value::{Diag, Origin, Table, Value};

use crate::config::value::join_path;

/// Character-level parser; `line` is the 1-based line of `chars[pos]`.
struct Parser {
    chars: Vec<char>,

    pos: usize,

    line: usize,
}

impl Parser {
    fn new(text: &str) -> Self {
        Parser {
            chars: text.chars().collect(),
            pos: 0,
            line: 1,
        }
    }

    fn peek(&self) -> Option<char> {
        self.chars.get(self.pos).copied()
    }

    fn bump(&mut self) -> Option<char> {
        let c = self.peek()?;
        self.pos += 1;
        if c == '\n' {
            self.line += 1;
        }
        Some(c)
    }

    fn err(&self, path: &str, message: impl Into<String>) -> Diag {
        Diag::at(path, self.line, message)
    }

    fn skip_ws(&mut self) {
        while matches!(self.peek(), Some(' ' | '\t' | '\r')) {
            self.pos += 1;
        }
    }

    fn skip_comment(&mut self) {
        while !matches!(self.peek(), None | Some('\n')) {
            self.pos += 1;
        }
    }

    /// Whitespace, newlines and comments between statements.
    fn skip_blank(&mut self) {
        loop {
            self.skip_ws();
            match self.peek() {
                Some('#') => self.skip_comment(),
                Some('\n') => {
                    self.pos += 1;
                    self.line += 1;
                }
                _ => break,
            }
        }
    }

    fn expect(&mut self, wanted: char, path: &str) -> Result<(), Diag> {
        match self.peek() {
            Some(c) if c == wanted => {
                self.bump();
                Ok(())
            }
            Some(c) => Err(self.err(path, format!("expected `{wanted}`, found `{c}`"))),
            None => Err(self.err(path, format!("expected `{wanted}`, found end of file"))),
        }
    }

    /// End of a statement: whitespace, an optional comment, a newline or EOF.
    fn end_of_line(&mut self, path: &str) -> Result<(), Diag> {
        self.skip_ws();
        if self.peek() == Some('#') {
            self.skip_comment();
        }
        match self.peek() {
            None | Some('\n') => Ok(()),
            Some(c) => Err(self.err(path, format!("expected end of line, found `{c}`"))),
        }
    }

    fn document(&mut self) -> Result<Table, Diag> {
        let mut root = Table::new(Origin::Implicit);
        let mut current: Vec<String> = Vec::new();
        loop {
            self.skip_blank();
            if self.peek().is_none() {
                return Ok(root);
            }
            let line = self.line;
            if self.peek() == Some('[') {
                self.bump();
                let is_array = self.peek() == Some('[');
                if is_array {
                    self.bump();
                }
                self.skip_ws();
                let path = self.key_path()?;
                let name = path.join(".");
                self.skip_ws();
                self.expect(']', &name)?;
                if is_array {
                    self.expect(']', &name)?;
                }
                self.end_of_line(&name)?;
                if is_array {
                    open_array_table(&mut root, &path, line)?;
                } else {
                    open_table(&mut root, &path, line)?;
                }
                current = path;
            } else {
                let prefix = current.join(".");
                let (keys, value) = self.key_value(&prefix)?;
                self.end_of_line(&join_path(&prefix, &keys.join(".")))?;
                let table = table_at(&mut root, &current);
                insert_dotted(table, &keys, value, line, &prefix)?;
            }
        }
    }

    /// Dotted key path; every segment is a bare key.
    fn key_path(&mut self) -> Result<Vec<String>, Diag> {
        let mut keys = vec![self.bare_key()?];
        loop {
            self.skip_ws();
            if self.peek() != Some('.') {
                return Ok(keys);
            }
            self.bump();
            self.skip_ws();
            keys.push(self.bare_key()?);
        }
    }

    fn bare_key(&mut self) -> Result<String, Diag> {
        let is_key_char = |c: char| c.is_ascii_alphanumeric() || c == '-' || c == '_';
        match self.peek() {
            Some('"') | Some('\'') => Err(self.err("", "quoted keys are not supported")),
            Some(c) if is_key_char(c) => {
                let mut key = String::new();
                while let Some(c) = self.peek().filter(|c| is_key_char(*c)) {
                    key.push(c);
                    self.pos += 1;
                }
                Ok(key)
            }
            Some(c) => Err(self.err("", format!("expected a key, found `{c}`"))),
            None => Err(self.err("", "expected a key, found end of file")),
        }
    }

    /// `key = value` with a dotted key; `prefix` names the enclosing table.
    fn key_value(&mut self, prefix: &str) -> Result<(Vec<String>, Value), Diag> {
        let keys = self.key_path()?;
        let name = join_path(prefix, &keys.join("."));
        self.skip_ws();
        self.expect('=', &name)?;
        self.skip_ws();
        let value = self.value(&name)?;
        Ok((keys, value))
    }

    fn value(&mut self, path: &str) -> Result<Value, Diag> {
        match self.peek() {
            Some('"') => Ok(Value::String(self.string(path)?)),
            Some('{') => self.inline_table(path),
            Some('[') => self.array(path),
            Some('t' | 'f') => self.boolean(path),
            Some(c) if c.is_ascii_digit() || matches!(c, '-' | '+') => self.number(path),
            Some('\'') => Err(self.err(path, "literal strings are not supported")),
            Some(c) => Err(self.err(path, format!("expected a value, found `{c}`"))),
            None => Err(self.err(path, "expected a value, found end of file")),
        }
    }

    fn string(&mut self, path: &str) -> Result<String, Diag> {
        self.pos += 1;
        let mut out = String::new();
        loop {
            match self.bump() {
                None | Some('\n') => return Err(self.err(path, "unterminated string")),
                Some('"') => return Ok(out),
                Some('\\') => {
                    let decoded = match self.bump() {
                        Some('\\') => '\\',
                        Some('"') => '"',
                        Some('n') => '\n',
                        Some('t') => '\t',
                        Some('r') => '\r',
                        Some(c) => {
                            return Err(self.err(path, format!("unsupported escape `\\{c}`")));
                        }
                        None => return Err(self.err(path, "unterminated string")),
                    };
                    out.push(decoded);
                }
                Some(c) => out.push(c),
            }
        }
    }

    fn boolean(&mut self, path: &str) -> Result<Value, Diag> {
        let mut word = String::new();
        while let Some(c) = self
            .peek()
            .filter(|c| c.is_ascii_alphanumeric() || *c == '_')
        {
            word.push(c);
            self.pos += 1;
        }
        match word.as_str() {
            "true" => Ok(Value::Boolean(true)),
            "false" => Ok(Value::Boolean(false)),
            other => Err(self.err(path, format!("invalid value `{other}`"))),
        }
    }

    fn number(&mut self, path: &str) -> Result<Value, Diag> {
        let mut token = String::new();
        while let Some(c) = self
            .peek()
            .filter(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '+' | '-' | '_'))
        {
            token.push(c);
            self.pos += 1;
        }
        parse_number(&token).ok_or_else(|| self.err(path, format!("invalid number `{token}`")))
    }

    fn array(&mut self, path: &str) -> Result<Value, Diag> {
        self.pos += 1;
        let mut items: Vec<Value> = Vec::new();
        loop {
            self.skip_ws();
            match self.peek() {
                Some(']') => {
                    self.pos += 1;
                    return Ok(Value::Array(items));
                }
                Some('\n') => return Err(self.err(path, "multi-line arrays are not supported")),
                _ => {}
            }
            let item = self.value(path)?;
            // integers and floats form one numeric class: an element keeps
            // its type and the readers of the typed layer tell the two apart
            if let Some(first) = items.first()
                && discriminant(first) != discriminant(&item)
                && !matches!(
                    (first, &item),
                    (
                        Value::Integer(_) | Value::Float(_),
                        Value::Integer(_) | Value::Float(_)
                    )
                )
            {
                return Err(self.err(
                    path,
                    format!(
                        "array elements must have the same type, found {} and {}",
                        first.type_name(),
                        item.type_name()
                    ),
                ));
            }
            items.push(item);
            self.skip_ws();
            match self.peek() {
                Some(',') => self.pos += 1,
                Some(']') => {
                    self.pos += 1;
                    return Ok(Value::Array(items));
                }
                Some('\n') => return Err(self.err(path, "multi-line arrays are not supported")),
                Some(c) => {
                    return Err(self.err(path, format!("expected `,` or `]`, found `{c}`")));
                }
                None => return Err(self.err(path, "expected `,` or `]`, found end of file")),
            }
        }
    }

    fn inline_table(&mut self, path: &str) -> Result<Value, Diag> {
        self.pos += 1;
        let mut table = Table::new(Origin::Inline);
        loop {
            self.skip_ws();
            match self.peek() {
                Some('}') => {
                    self.pos += 1;
                    return Ok(Value::Table(table));
                }
                Some('\n') => {
                    return Err(self.err(path, "multi-line inline tables are not supported"));
                }
                _ => {}
            }
            let line = self.line;
            let (keys, value) = self.key_value(path)?;
            insert_dotted(&mut table, &keys, value, line, path)?;
            self.skip_ws();
            match self.peek() {
                Some(',') => self.pos += 1,
                Some('}') => {
                    self.pos += 1;
                    return Ok(Value::Table(table));
                }
                Some('\n') => {
                    return Err(self.err(path, "multi-line inline tables are not supported"));
                }
                Some(c) => {
                    return Err(self.err(path, format!("expected `,` or `}}`, found `{c}`")));
                }
                None => return Err(self.err(path, "expected `,` or `}`, found end of file")),
            }
        }
    }
}

/// Parses a configuration document into its root table.
pub fn parse(text: &str) -> Result<Table, Diag> {
    Parser::new(text).document()
}

/// Validates the C.1 number syntax and converts a token.
fn parse_number(token: &str) -> Option<Value> {
    let body = token.strip_prefix(['+', '-']).unwrap_or(token);
    let is_float = body.contains(['.', 'e', 'E']);
    let (mantissa, exponent) = match body.find(['e', 'E']) {
        Some(i) => (&body[..i], Some(&body[i + 1..])),
        None => (body, None),
    };
    let (int_part, frac_part) = match mantissa.split_once('.') {
        Some((a, b)) => (a, Some(b)),
        None => (mantissa, None),
    };
    let digits_ok = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let no_leading_zero = |s: &str| s == "0" || !s.starts_with('0');
    if !digits_ok(int_part) || !no_leading_zero(int_part) {
        return None;
    }
    if frac_part.is_some_and(|frac| !digits_ok(frac)) {
        return None;
    }
    if let Some(exp) = exponent {
        let exp_digits = exp.strip_prefix(['+', '-']).unwrap_or(exp);
        if !digits_ok(exp_digits) {
            return None;
        }
    }
    if is_float {
        let x: f64 = token.parse().ok()?;
        x.is_finite().then_some(Value::Float(x))
    } else {
        token.parse::<i64>().ok().map(Value::Integer)
    }
}

/// Table holding the current header; the path only names tables and arrays
/// of tables (their last element), as created by the header handlers.
fn table_at<'a>(root: &'a mut Table, path: &[String]) -> &'a mut Table {
    let mut current = root;
    for key in path {
        current = match current.get_mut(key) {
            Some(Value::Table(inner)) => inner,
            Some(Value::TableArray(items)) => items
                .last_mut()
                .expect("arrays of tables hold at least one table"),
            _ => panic!("current header path only names tables"),
        };
    }
    current
}

/// Walks to the table at `path`, creating implicit parents.
fn header_walk<'a>(
    root: &'a mut Table,
    path: &[String],
    line: usize,
) -> Result<&'a mut Table, Diag> {
    let mut current = root;
    for (depth, key) in path.iter().enumerate() {
        let name = path[..=depth].join(".");
        if current.get(key).is_none() {
            current.push(
                key.clone(),
                line,
                Value::Table(Table::new(Origin::Implicit)),
            );
        }
        current = match current.get_mut(key) {
            Some(Value::Table(inner)) if inner.origin == Origin::Inline => {
                return Err(Diag::at(
                    &name,
                    line,
                    "an inline table cannot be extended by a header",
                ));
            }
            Some(Value::Table(inner)) => inner,
            Some(Value::TableArray(items)) => items
                .last_mut()
                .expect("arrays of tables hold at least one table"),
            Some(other) => {
                return Err(Diag::at(
                    &name,
                    line,
                    format!("key is not a table: found {}", other.type_name()),
                ));
            }
            None => unreachable!("the entry pushed above exists"),
        };
    }
    Ok(current)
}

/// Defines `[a.b]`; conflicts are decided on the full resolved path.
fn open_table(root: &mut Table, path: &[String], line: usize) -> Result<(), Diag> {
    let name = path.join(".");
    let (last, parents) = path.split_last().expect("header paths are never empty");
    let parent = header_walk(root, parents, line)?;
    match parent.get_mut(last) {
        None => {
            parent.push(last.clone(), line, Value::Table(Table::new(Origin::Header)));
            Ok(())
        }
        Some(Value::Table(inner)) if inner.origin == Origin::Implicit => {
            inner.origin = Origin::Header;
            Ok(())
        }
        Some(Value::Table(inner)) if inner.origin == Origin::Header => {
            Err(Diag::at(&name, line, "table is declared twice"))
        }
        Some(Value::Table(inner)) if inner.origin == Origin::DottedKey => Err(Diag::at(
            &name,
            line,
            "table is already defined by a dotted key",
        )),
        Some(Value::Table(_)) => Err(Diag::at(
            &name,
            line,
            "an inline table cannot be extended by a header",
        )),
        Some(Value::TableArray(_)) => Err(Diag::at(
            &name,
            line,
            "table header cannot be mixed with an array of tables",
        )),
        Some(other) => Err(Diag::at(
            &name,
            line,
            format!("key already holds a value of type {}", other.type_name()),
        )),
    }
}

/// Appends an element to `[[a.b]]`.
fn open_array_table(root: &mut Table, path: &[String], line: usize) -> Result<(), Diag> {
    let name = path.join(".");
    let (last, parents) = path.split_last().expect("header paths are never empty");
    let parent = header_walk(root, parents, line)?;
    match parent.get_mut(last) {
        None => {
            parent.push(
                last.clone(),
                line,
                Value::TableArray(vec![Table::new(Origin::Header)]),
            );
            Ok(())
        }
        Some(Value::TableArray(items)) => {
            items.push(Table::new(Origin::Header));
            Ok(())
        }
        Some(Value::Table(_)) => Err(Diag::at(
            &name,
            line,
            "array of tables cannot be mixed with a table header",
        )),
        Some(Value::Array(_)) => Err(Diag::at(
            &name,
            line,
            "a static array cannot be extended by a header",
        )),
        Some(other) => Err(Diag::at(
            &name,
            line,
            format!("key already holds a value of type {}", other.type_name()),
        )),
    }
}

/// Descends into the sub-table `key` of `table`, creating it as a
/// dotted-key parent when absent.
fn child_table_mut<'a>(
    table: &'a mut Table,
    key: &str,
    line: usize,
    name: &str,
) -> Result<&'a mut Table, Diag> {
    if table.get(key).is_none() {
        table.push(
            key.to_string(),
            line,
            Value::Table(Table::new(Origin::DottedKey)),
        );
    }
    match table.get_mut(key) {
        Some(Value::Table(inner)) if inner.origin == Origin::Inline => {
            Err(Diag::at(name, line, "an inline table cannot be extended"))
        }
        Some(Value::Table(inner)) => Ok(inner),
        Some(other) => Err(Diag::at(
            name,
            line,
            format!("key already holds a value of type {}", other.type_name()),
        )),
        None => unreachable!("the entry pushed above exists"),
    }
}

/// Inserts a dotted key `keys = value` into `table`; `prefix` is the dotted
/// path of `table` for diagnostics.
fn insert_dotted(
    table: &mut Table,
    keys: &[String],
    value: Value,
    line: usize,
    prefix: &str,
) -> Result<(), Diag> {
    let (last, parents) = keys.split_last().expect("key paths are never empty");
    let mut current = table;
    for (depth, key) in parents.iter().enumerate() {
        let name = join_path(prefix, &keys[..=depth].join("."));
        current = child_table_mut(current, key, line, &name)?;
    }
    let name = join_path(prefix, &keys.join("."));
    match current.get(last) {
        Some(_) => Err(Diag::at(&name, line, "key is defined twice")),
        None => {
            current.push(last.clone(), line, value);
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Value at `path` of a document that must parse.
    fn value_of(text: &str, path: &[&str]) -> Value {
        parse(text).unwrap().lookup(path).cloned().unwrap()
    }

    /// Diagnostic of a document that must fail.
    fn error_of(text: &str) -> Diag {
        parse(text).unwrap_err()
    }

    fn table_of(text: &str, path: &[&str]) -> Table {
        value_of(text, path).as_table().cloned().unwrap()
    }

    // --- C.1 syntax ---

    #[test]
    fn headers_nested_headers_and_root_keys() {
        let text = "root = 1\n[a]\nx = 2\n[a.b]\ny = 3\n";
        assert_eq!(value_of(text, &["root"]), Value::Integer(1));
        assert_eq!(value_of(text, &["a", "x"]), Value::Integer(2));
        assert_eq!(value_of(text, &["a", "b", "y"]), Value::Integer(3));
    }

    #[test]
    fn sub_table_before_its_parent_is_allowed() {
        let text = "[a.b]\nx = 1\n[a]\ny = 2\n";
        assert_eq!(value_of(text, &["a", "b", "x"]), Value::Integer(1));
        assert_eq!(value_of(text, &["a", "y"]), Value::Integer(2));
        assert_eq!(table_of(text, &["a"]).origin, Origin::Header);
    }

    #[test]
    fn dotted_keys_build_nested_tables() {
        let text = "a.b.c = 1\na.b.d = 2\na.e = 3\n";
        assert_eq!(value_of(text, &["a", "b", "c"]), Value::Integer(1));
        assert_eq!(value_of(text, &["a", "b", "d"]), Value::Integer(2));
        assert_eq!(value_of(text, &["a", "e"]), Value::Integer(3));
        assert_eq!(table_of(text, &["a"]).origin, Origin::DottedKey);
    }

    #[test]
    fn dotted_key_inside_a_header() {
        let text = "[t]\na.b = 1\n";
        assert_eq!(value_of(text, &["t", "a", "b"]), Value::Integer(1));
        assert_eq!(table_of(text, &["t", "a"]).origin, Origin::DottedKey);
    }

    #[test]
    fn comments_everywhere() {
        let text = "# lead\na = 1 # trailing\n\t# indented\nb = \"x#y\"  # hash inside string\n";
        assert_eq!(value_of(text, &["a"]), Value::Integer(1));
        assert_eq!(value_of(text, &["b"]), Value::String("x#y".to_string()));
    }

    #[test]
    fn basic_string_escapes() {
        let text = r#"s = "a\\b\"c\nd\te\rf""#;
        assert_eq!(
            value_of(text, &["s"]),
            Value::String("a\\b\"c\nd\te\rf".to_string())
        );
    }

    #[test]
    fn integers() {
        let cases = [
            ("0", 0),
            ("-0", 0),
            ("+7", 7),
            ("12345", 12345),
            ("-9223372036854775808", i64::MIN),
        ];
        for (text, expected) in cases {
            assert_eq!(
                value_of(&format!("a = {text}\n"), &["a"]),
                Value::Integer(expected)
            );
        }
    }

    #[test]
    fn floats() {
        let cases = [
            ("1.0", 1.0),
            ("-2.5", -2.5),
            ("+0.5", 0.5),
            ("1e5", 1e5),
            ("1E5", 1e5),
            ("1.5E-3", 1.5e-3),
            ("1e+02", 100.0),
            ("0.0", 0.0),
            ("1e01", 10.0),
        ];
        for (text, expected) in cases {
            assert_eq!(
                value_of(&format!("a = {text}\n"), &["a"]),
                Value::Float(expected)
            );
        }
    }

    #[test]
    fn booleans() {
        assert_eq!(value_of("a = true\n", &["a"]), Value::Boolean(true));
        assert_eq!(value_of("a = false\n", &["a"]), Value::Boolean(false));
    }

    #[test]
    fn arrays() {
        let text = "a = [1, 2, 3]\nb = []\nc = [1, 2,]\nd = [[1, 2], [3]]\ne = [\"x\", \"y\"]\nf = [ 1 , 2 ]\n";
        let list = |path: &[&str]| match value_of(text, path) {
            Value::Array(items) => items,
            other => panic!("{other:?} is not an array"),
        };
        assert_eq!(
            list(&["a"]),
            vec![Value::Integer(1), Value::Integer(2), Value::Integer(3)]
        );
        assert!(list(&["b"]).is_empty());
        assert_eq!(list(&["c"]).len(), 2);
        assert_eq!(list(&["d"]).len(), 2);
        assert_eq!(
            list(&["e"]),
            vec![
                Value::String("x".to_string()),
                Value::String("y".to_string())
            ]
        );
        assert_eq!(list(&["f"]).len(), 2);
    }

    #[test]
    fn inline_tables() {
        let text = "a = {b = 1, c = \"x\"}\nd = {e = 2,}\nf = {}\ng = {h.i = 3}\n";
        assert_eq!(value_of(text, &["a", "b"]), Value::Integer(1));
        assert_eq!(value_of(text, &["a", "c"]), Value::String("x".to_string()));
        assert_eq!(table_of(text, &["a"]).origin, Origin::Inline);
        assert_eq!(value_of(text, &["d", "e"]), Value::Integer(2));
        assert!(table_of(text, &["f"]).is_empty());
        assert_eq!(value_of(text, &["g", "h", "i"]), Value::Integer(3));
    }

    #[test]
    fn arrays_of_tables() {
        let text = "[[a]]\nx = 1\n[[a]]\nx = 2\n[a.b]\ny = 3\n[[c.d]]\nz = 4\n";
        let items = |path: &[&str]| match value_of(text, path) {
            Value::TableArray(items) => items,
            other => panic!("{other:?} is not an array of tables"),
        };
        assert_eq!(items(&["a"]).len(), 2);
        assert_eq!(items(&["a"])[1].get("x"), Some(&Value::Integer(2)));
        assert_eq!(
            items(&["a"])[1]
                .get("b")
                .and_then(Value::as_table)
                .map(Table::len),
            Some(1)
        );
        assert_eq!(items(&["c", "d"]).len(), 1);
        assert_eq!(items(&["c", "d"])[0].get("z"), Some(&Value::Integer(4)));
    }

    #[test]
    fn table_header_goes_into_the_last_array_element() {
        let text = "[[a]]\n[[a]]\n[a.b]\nx = 1\n";
        let a = match value_of(text, &["a"]) {
            Value::TableArray(items) => items,
            other => panic!("{other:?} is not an array of tables"),
        };
        assert_eq!(a[0].get("b"), None);
        assert_eq!(
            a[1].get("b").and_then(Value::as_table).map(Table::len),
            Some(1)
        );
    }

    #[test]
    fn sub_table_of_a_dotted_key_table_is_allowed() {
        // `[fruit.apple]` is invalid, but `[fruit.apple.texture]` adds a sub-table
        let text = "[fruit]\napple.color = \"red\"\n[fruit.apple.texture]\nsmooth = true\n";
        assert_eq!(
            value_of(text, &["fruit", "apple", "texture", "smooth"]),
            Value::Boolean(true)
        );
    }

    #[test]
    fn last_statement_without_newline() {
        assert_eq!(value_of("a = 1", &["a"]), Value::Integer(1));
        assert_eq!(value_of("[a]\nb = 1", &["a", "b"]), Value::Integer(1));
    }

    #[test]
    fn empty_document() {
        assert!(parse("").unwrap().is_empty());
        assert!(parse("# nothing here\n\n").unwrap().is_empty());
    }

    #[test]
    fn keys_with_dash_and_underscore() {
        let text = "[hubbard-holstein]\nmy_key-1 = true\n";
        assert_eq!(
            value_of(text, &["hubbard-holstein", "my_key-1"]),
            Value::Boolean(true)
        );
    }

    #[test]
    fn entry_records_source_line() {
        let root = parse("a = 1\n\n[t]\nb = 2\n").unwrap();
        assert_eq!(root.line_of("a"), 1);
        assert_eq!(root.line_of("t"), 3);
        assert_eq!(table_of("a = 1\n\n[t]\nb = 2\n", &["t"]).line_of("b"), 4);
    }

    // --- C.1 errors ---

    #[test]
    fn duplicate_table_header() {
        let diag = error_of("[a]\n[a]\n");
        assert_eq!(diag.path, "a");
        assert_eq!(diag.line, Some(2));
    }

    #[test]
    fn table_header_after_array_of_tables() {
        let diag = error_of("[[a]]\n[a]\n");
        assert_eq!(diag.path, "a");
        assert_eq!(diag.line, Some(2));
    }

    #[test]
    fn array_of_tables_after_table_header() {
        let diag = error_of("[a]\n[[a]]\n");
        assert_eq!(diag.path, "a");
        assert_eq!(diag.line, Some(2));
    }

    #[test]
    fn header_conflicts_with_dotted_key_table() {
        let diag = error_of("a.b = 1\n[a]\n");
        assert_eq!(diag.path, "a");
        assert_eq!(diag.line, Some(2));
    }

    #[test]
    fn duplicate_nested_header_by_full_path() {
        let diag = error_of("[a.b]\n[a]\n[a.b]\n");
        assert_eq!(diag.path, "a.b");
        assert_eq!(diag.line, Some(3));
    }

    #[test]
    fn leading_zero_integers() {
        for text in ["01", "-01", "+007"] {
            let diag = error_of(&format!("a = {text}\n"));
            assert_eq!(diag.path, "a");
            assert_eq!(diag.line, Some(1));
        }
    }

    #[test]
    fn malformed_floats() {
        for text in [
            ".5", "1.", "1.e5", "1.5.", "1e", "1e+", "1e1.5", "01.5", "+-1", "-",
        ] {
            error_of(&format!("a = {text}\n"));
        }
    }

    #[test]
    fn unsupported_escapes() {
        let diag = error_of("a = \"\\x41\"\n");
        assert_eq!(diag.path, "a");
        assert_eq!(diag.line, Some(1));
        error_of("a = \"\\'\"\n");
        error_of("a = \"\\u0041\"\n");
    }

    #[test]
    fn unterminated_strings() {
        error_of("a = \"x\n");
        error_of("a = \"x\\");
    }

    #[test]
    fn heterogeneous_arrays() {
        error_of("a = [1, \"x\"]\n");
        error_of("a = [true, 1]\n");
    }

    #[test]
    fn numeric_arrays_mix_integers_and_floats() {
        let list = |text: &str| match value_of(text, &["a"]) {
            Value::Array(items) => items,
            other => panic!("{other:?} is not an array"),
        };
        // integers and floats form one numeric class; every element keeps
        // its type and the readers of the typed layer tell the two apart
        assert_eq!(
            list("a = [0.0, 1]\n"),
            vec![Value::Float(0.0), Value::Integer(1)]
        );
        assert_eq!(
            list("a = [1, 2.5, -3]\n"),
            vec![Value::Integer(1), Value::Float(2.5), Value::Integer(-3)]
        );
        assert_eq!(
            list("a = [[0, 0.5], [1.0, 2]]\n"),
            vec![
                Value::Array(vec![Value::Integer(0), Value::Float(0.5)]),
                Value::Array(vec![Value::Float(1.0), Value::Integer(2)])
            ]
        );
    }

    #[test]
    fn multi_line_arrays() {
        let diag = error_of("a = [1,\n2]\n");
        assert_eq!(diag.line, Some(1));
        error_of("a = [\n]\n");
    }

    #[test]
    fn inline_table_extended_by_dotted_key() {
        let diag = error_of("a = {b = 1}\na.c = 2\n");
        assert_eq!(diag.path, "a");
        assert_eq!(diag.line, Some(2));
    }

    #[test]
    fn inline_table_extended_by_header() {
        let diag = error_of("a = {b = 1}\n[a]\n");
        assert_eq!(diag.path, "a");
        assert_eq!(diag.line, Some(2));
        let diag = error_of("a = {b = {c = 1}}\n[a.b]\n");
        assert_eq!(diag.path, "a");
    }

    #[test]
    fn scalar_then_table_conflicts() {
        let diag = error_of("a = 1\na.b = 2\n");
        assert_eq!(diag.path, "a");
        assert_eq!(diag.line, Some(2));
        let diag = error_of("a = 1\n[a]\n");
        assert_eq!(diag.path, "a");
        let diag = error_of("[t]\na = 1\n[t.a]\n");
        assert_eq!(diag.path, "t.a");
    }

    #[test]
    fn scalar_then_dotted_key_inside_table() {
        let diag = error_of("[t]\na = 1\na.b = 2\n");
        assert_eq!(diag.path, "t.a");
        assert_eq!(diag.line, Some(3));
    }

    #[test]
    fn duplicate_keys() {
        let diag = error_of("a = 1\na = 2\n");
        assert_eq!(diag.path, "a");
        assert_eq!(diag.line, Some(2));
        let diag = error_of("[t]\na.b = 1\na.b = 2\n");
        assert_eq!(diag.path, "t.a.b");
        assert_eq!(diag.line, Some(3));
        let diag = error_of("a = {b = 1, b = 2}\n");
        assert_eq!(diag.path, "a.b");
    }

    #[test]
    fn non_finite_floats() {
        let diag = error_of("a = 1e999\n");
        assert_eq!(diag.path, "a");
        error_of("a = nan\n");
        error_of("a = inf\n");
        error_of("a = -inf\n");
    }

    #[test]
    fn integer_overflow() {
        error_of("a = 9223372036854775808\n");
        error_of("a = -9223372036854775809\n");
    }

    #[test]
    fn underscores_in_numbers() {
        error_of("a = 1_000\n");
        error_of("a = 1.5e1_0\n");
    }

    #[test]
    fn other_bases() {
        error_of("a = 0x1F\n");
        error_of("a = 0o17\n");
        error_of("a = 0b101\n");
    }

    #[test]
    fn datetimes() {
        error_of("a = 1979-05-27\n");
        error_of("a = 1979-05-27T07:32:00Z\n");
    }

    #[test]
    fn quoted_and_literal_keys() {
        error_of("\"a\" = 1\n");
        error_of("'a' = 1\n");
        error_of("[\"a\"]\n");
    }

    #[test]
    fn literal_and_multiline_strings() {
        error_of("a = 'x'\n");
        error_of("a = \"\"\"x\"\"\"\n");
        error_of("a = '''x'''\n");
    }

    #[test]
    fn non_ascii_bare_key() {
        error_of("\u{e9} = 1\n");
    }

    #[test]
    fn malformed_statements() {
        error_of("a\n");
        error_of("a 1\n");
        error_of("a =\n");
        error_of("a = 1 2\n");
        error_of("a = 1 b = 2\n");
        error_of("a = 1\n=\n");
        error_of("[]\n");
        error_of("[a\n");
        error_of("[a\nb = 1\n");
        error_of("a = [1\n");
        error_of("a = [1 2]\n");
        error_of("a = {b = 1\n");
        error_of("a = {b = 1 c = 2}\n");
        error_of("a = {b = 1,, c = 2}\n");
        error_of("a = truex\n");
        error_of("a = }\n");
        error_of("a = .\n");
    }

    #[test]
    fn static_array_then_array_of_tables() {
        let diag = error_of("a = [{b = 1}]\n[[a]]\n");
        assert_eq!(diag.path, "a");
    }

    #[test]
    fn array_of_tables_inside_a_scalar() {
        let diag = error_of("a = 1\n[[a.b]]\n");
        assert_eq!(diag.path, "a");
    }
}
