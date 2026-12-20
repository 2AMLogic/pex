//! A JSON writer for the extraction report of the [SPICE writers](super).
//!
//! The report has a fixed schema, so it is built as a tree of [`Value`]s in
//! the order it is written: an object keeps its members and an array its
//! items in the order given, and no hash table takes part. An object or an
//! array writes one member or item per line, indented by two spaces per
//! level. A string escapes what JSON requires, the quote, the backslash and
//! the control characters U+0000 to U+001F, and writes every other character
//! as it is, those outside ASCII and U+007F included. A number is finite and
//! is written as [the SPICE writers write numbers](super#subcircuit). The
//! syntax is that of RFC 8259.

use std::fmt::Write as _;

/// One JSON value of a report.
pub(crate) enum Value {
    Number(f64),
    /// A count or an index.
    Count(usize),
    Text(String),
    Array(Vec<Value>),
    /// Its members in the order they are written.
    Object(Vec<(&'static str, Value)>),
}

impl Value {
    pub(crate) fn text(text: impl Into<String>) -> Self {
        Self::Text(text.into())
    }

    /// The value as JSON text, ending in one newline.
    pub(crate) fn write(&self) -> String {
        let mut out = String::new();
        self.write_at(&mut out, 0);
        out.push('\n');
        out
    }

    fn write_at(&self, out: &mut String, level: usize) {
        match self {
            Self::Number(value) => {
                debug_assert!(value.is_finite(), "{value} is not a JSON number");
                out.push_str(&super::number(*value));
            }
            Self::Count(value) => write!(out, "{value}").unwrap(),
            Self::Text(text) => write_string(text, out),
            Self::Array(items) => {
                out.push('[');
                for (k, item) in items.iter().enumerate() {
                    if k > 0 {
                        out.push(',');
                    }
                    newline_and_indent(out, level + 1);
                    item.write_at(out, level + 1);
                }
                if !items.is_empty() {
                    newline_and_indent(out, level);
                }
                out.push(']');
            }
            Self::Object(members) => {
                out.push('{');
                for (k, (key, value)) in members.iter().enumerate() {
                    if k > 0 {
                        out.push(',');
                    }
                    newline_and_indent(out, level + 1);
                    write_string(key, out);
                    out.push_str(": ");
                    value.write_at(out, level + 1);
                }
                if !members.is_empty() {
                    newline_and_indent(out, level);
                }
                out.push('}');
            }
        }
    }
}

fn newline_and_indent(out: &mut String, level: usize) {
    out.push('\n');
    out.extend(std::iter::repeat_n(' ', 2 * level));
}

/// `text` as a JSON string. `"` and `\` are escaped, and so is every
/// control character U+0000 to U+001F: line feed, carriage return and
/// horizontal tab as `\n`, `\r` and `\t`, backspace and form feed as `\b`
/// and `\f`, the others as `\u00xx`.
fn write_string(text: &str, out: &mut String) {
    out.push('"');
    for c in text.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '\u{08}' => out.push_str("\\b"),
            '\u{0c}' => out.push_str("\\f"),
            c if c < ' ' => {
                write!(out, "\\u{:04x}", u32::from(c)).unwrap();
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

#[cfg(test)]
mod tests {
    use super::Value;

    #[test]
    fn text_is_escaped() {
        let value = Value::text("a\"b\\c\n\u{1}\u{8}\u{c}\r\t\u{7f}\u{e9}");
        assert_eq!(
            value.write(),
            "\"a\\\"b\\\\c\\n\\u0001\\b\\f\\r\\t\u{7f}\u{e9}\"\n"
        );
    }

    #[test]
    fn members_and_items_are_one_per_line() {
        let value = Value::Object(vec![
            ("a", Value::Count(1)),
            (
                "b",
                Value::Array(vec![Value::Number(0.5), Value::Object(Vec::new())]),
            ),
            ("c", Value::Array(Vec::new())),
            ("d", Value::Object(Vec::new())),
        ]);
        assert_eq!(
            value.write(),
            "{\n  \"a\": 1,\n  \"b\": [\n    0.5,\n    {}\n  ],\n  \"c\": [],\n  \"d\": {}\n}\n"
        );
    }
}
