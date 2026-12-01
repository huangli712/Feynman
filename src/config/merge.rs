//
// Project : QuYuan (曲院)
// File    : src/config/merge.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : generic profile merging on the value tree
//

//! Generic profile merging on the value tree.

use crate::config::value::{Table, Value};

/// Recursively merges `overlay` into `base`: two tables are merged key by
/// key, every other value (arrays and arrays of tables included) replaces
/// the base value wholesale and takes the line of the overlay, which is the
/// origin of the effective value.
pub fn merge(base: &mut Table, overlay: &Table) {
    for entry in &overlay.entries {
        if let (Some(Value::Table(base_table)), Value::Table(overlay_table)) =
            (base.get_mut(&entry.key), &entry.value)
        {
            merge(base_table, overlay_table);
        } else if let Some(slot) = base.entries.iter_mut().find(|slot| slot.key == entry.key) {
            slot.line = entry.line;
            slot.value = entry.value.clone();
        } else {
            base.push(entry.key.clone(), entry.line, entry.value.clone());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::config::value::Origin;

    use crate::config::toml::parse;

    fn merged(base: &str, overlay: &str) -> Table {
        let mut base = parse(base).unwrap();
        merge(&mut base, &parse(overlay).unwrap());
        base
    }

    #[test]
    fn scalar_overridden_by_overlay() {
        let root = merged("alpha = 1\n", "alpha = 2\n");
        assert_eq!(root.get("alpha"), Some(&Value::Integer(2)));
    }

    /// An overridden value is reported at the line of the overlay, an
    /// untouched one keeps its own line.
    #[test]
    fn overridden_value_takes_the_overlay_line() {
        let root = merged("a = 1\nb = 2\n", "x = 0\na = 3\n");
        assert_eq!(root.line_of("a"), 2);
        assert_eq!(root.line_of("b"), 2);
        assert_eq!(root.line_of("x"), 1);
    }

    #[test]
    fn tables_merge_recursively_and_keep_untouched_keys() {
        let root = merged(
            "toy.a = 1\ntoy.inner.b = 2\ntoy.inner.c = 3\n",
            "toy.inner.c = 30\ntoy.inner.d = 4\n",
        );
        assert_eq!(root.lookup(&["toy", "a"]), Some(&Value::Integer(1)));
        assert_eq!(
            root.lookup(&["toy", "inner", "b"]),
            Some(&Value::Integer(2))
        );
        assert_eq!(
            root.lookup(&["toy", "inner", "c"]),
            Some(&Value::Integer(30))
        );
        assert_eq!(
            root.lookup(&["toy", "inner", "d"]),
            Some(&Value::Integer(4))
        );
    }

    #[test]
    fn arrays_are_replaced_wholesale() {
        let root = merged("xs = [1, 2, 3]\n", "xs = [9]\n");
        assert_eq!(root.get("xs"), Some(&Value::Array(vec![Value::Integer(9)])));
        let root = merged("xs = [1]\n", "xs = []\n");
        assert_eq!(root.get("xs"), Some(&Value::Array(Vec::new())));
    }

    #[test]
    fn arrays_of_tables_are_replaced_wholesale() {
        let root = merged("[[toy]]\na = 1\n[[toy]]\na = 2\n", "[[toy]]\nb = 3\n");
        match root.get("toy") {
            Some(Value::TableArray(items)) => {
                assert_eq!(items.len(), 1);
                assert_eq!(items[0].get("b"), Some(&Value::Integer(3)));
                assert_eq!(items[0].get("a"), None);
            }
            other => panic!("{other:?} is not an array of tables"),
        }
    }

    #[test]
    fn table_and_scalar_replace_each_other() {
        let root = merged("toy = {a = 1}\n", "toy = 5\n");
        assert_eq!(root.get("toy"), Some(&Value::Integer(5)));
        let root = merged("toy = 5\n", "toy = {a = 1}\n");
        assert_eq!(
            root.get("toy").and_then(Value::as_table).map(Table::len),
            Some(1)
        );
    }

    #[test]
    fn new_keys_are_added_with_their_overlay_line() {
        let root = merged("\n\nalpha = 1\n", "\nbeta = 2\n");
        assert_eq!(root.get("beta"), Some(&Value::Integer(2)));
        assert_eq!(root.line_of("beta"), 2);
        assert_eq!(root.line_of("alpha"), 3);
    }

    #[test]
    fn empty_overlay_changes_nothing() {
        let before = parse("toy = {a = 1}\n").unwrap();
        let mut root = before.clone();
        merge(&mut root, &Table::new(Origin::Implicit));
        assert_eq!(root, before);
    }
}
