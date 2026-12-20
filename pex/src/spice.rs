//! SPICE subcircuit and JSON report writers for a resistance [`Extraction`].
//!
//! # Node names
//!
//! A terminal name is mapped onto a SPICE node name by a rule that depends
//! on the name alone and is kept narrow, to letters, digits and `_`, so that
//! the deck uses only the name syntax that SPICE dialects share:
//!
//! 1. Every character that is not an ASCII letter, a digit or `_` becomes one
//!    `_`: whitespace, control characters, punctuation and every character
//!    outside ASCII.
//! 2. Unless the first character is an ASCII letter, an `n` is put in front,
//!    so `1v8` is `n1v8`, `0` is `n0` and `_x` is `n_x`.
//! 3. A name that is `gnd` or `null`, in any case, is another name for the
//!    ground node in ngspice and would join the port to ground, so an `n` is
//!    put in front of it too: `gnd` is `ngnd` and `NULL` is `nNULL`.
//!
//! A node name is never empty, never the ground node `0`, `gnd` or `null`
//! and holds no whitespace or control character. Node names are compared without regard
//! to case, as a simulator may take `Left` and `left` for one node: two
//! terminals whose node names then coincide, by differing only in case or by
//! meeting under the rule, are an [`Error::NodeNameCollision`] naming both,
//! and nothing is written. [`node_names`] returns the mapping alone.
//!
//! # Subcircuit
//!
//! [`write_subckt`] returns the text of one subcircuit:
//!
//! ```text
//! * pex <version>: extracted sheet-resistance network
//! * sheet resistance: <ohms per square> ohm per square
//! * terminal: "name" -> SPICE node
//! *   <index>: "<terminal name>" -> <node>
//! * mesh: <cells> cells, <unknowns> unknowns
//! * conjugate gradient iterations per terminal: <iterations>...
//! * relative residual per terminal: <residuals>...
//! * symmetry error: <siemens> S
//! * passivity correction: <siemens> S
//! * row sum error: <siemens> S
//! .subckt <name> <node>...
//! R<k> <node a> <node b> <ohms>
//! .ends <name>
//! ```
//!
//! The comments record the version of pex, the sheet resistance of the
//! conductor, the mapping of every terminal, by the index that numbers the
//! matrices, onto its name and its node, and the mesh diagnostics of the
//! extraction. A terminal name is written between quotes, each backslash,
//! line break and control character escaped as `\\`, `\n` or `\u{7f}`, so no
//! name can add a line to the deck.
//!
//! The ports of the `.subckt` card are the node names in terminal order, the
//! order of [`Extraction::terminals`]. Each edge of [`Extraction::edges`] is
//! one resistor card `R<k>`, `k` from 1 in edge order, between its two nodes
//! and with its resistance in ohms. The `.ends` card repeats the name, which
//! must be an ASCII letter followed by ASCII letters, digits and `_`, and not
//! `gnd` in any case, or is an [`Error::InvalidSubcircuitName`]. The syntax is that of SPICE2 (L. W.
//! Nagel, *SPICE2: A computer program to simulate semiconductor circuits*,
//! Memorandum ERL-M520, University of California, Berkeley, 1975).
//!
//! A number is written in the shortest decimal that reads back as the same
//! binary64 number: plain notation from `1e-4` up to `1e16` in magnitude,
//! and scientific notation, `4e-9` or `1.5e20`, outside. Both notations are
//! within the SPICE number syntax, ngspice 47 reads them, and both are valid
//! JSON.
//!
//! # Report
//!
//! [`write_report`] returns the same extraction as one JSON object (RFC
//! 8259), one member per line and in this order:
//!
//! | Member | Content |
//! |--------|---------|
//! | `schema`, `schema_version` | `pex-extraction-report` and `1` |
//! | `pex_version` | Version of pex that wrote the report |
//! | `subcircuit` | The subcircuit name |
//! | `sheet_resistance_ohm_per_square` | Sheet resistance of the conductor |
//! | `ports` | One object per terminal, in order: `index`, the index of every matrix; `name`, the original terminal name; `node`, its SPICE node name |
//! | `conductance_s` | The terminal nodal conductance matrix in siemens |
//! | `effective_resistance_ohm` | The effective resistances in ohms |
//! | `resistors` | One object per resistor card, in order: `name`, `a` and `b`, the terminal indices of its ends, `node_a`, `node_b`, `conductance_s` and `resistance_ohm` |
//! | `diagnostics` | `cells`, `unknowns`, `iterations`, `residuals`, `symmetry_error_s`, `passivity_correction_s` and `row_sum_error_s` of the extraction |
//!
//! A matrix is an object of `rows`, `columns` and `row_major`, its entries
//! row by row, all `rows * columns` of them; entry `row * columns + column`
//! is [`Extraction::conductance_at`] or [`Extraction::effective_resistance_at`]
//! of that row and column. Residuals are relative and the three errors are
//! in siemens, as in [`Diagnostics`](crate::resistance::Diagnostics). A
//! terminal name is an exact JSON string of the original, escapes included,
//! so it reads back as it was.
//!
//! # Errors
//!
//! Both writers first check the same things and write nothing on a fault:
//! the subcircuit name, the node names, and that every number they print is
//! finite, since neither a card nor JSON carries an infinity or a NaN; one
//! that is not is an [`Error::NonFinite`] naming its field and entry. Both
//! outputs depend on the extraction and the name alone, so equal input gives
//! the same bytes.

use std::fmt;

use crate::resistance::Extraction;

mod json;
use json::Value;

/// An error of the writers.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `0` is empty, is not an ASCII letter followed by ASCII letters,
    /// digits and `_`, or is `gnd` in any case.
    InvalidSubcircuitName(String),
    /// Terminals `first` and `second`, their indices in ascending order,
    /// map to one SPICE node, compared without regard to case, which
    /// `second` spells `node`.
    NodeNameCollision {
        first: usize,
        second: usize,
        node: String,
    },
    /// Entry `index` of `field`, or all of `field` when `None`, is `value`,
    /// which cannot be written. `field` is the member of the extraction:
    /// `sheet_resistance`, `conductance`, `effective_resistance`, the
    /// `edge_conductance` or `edge_resistance` of the edges, `residuals`,
    /// `symmetry_error`, `passivity_correction` or `row_sum_error`.
    NonFinite {
        field: &'static str,
        index: Option<usize>,
        value: f64,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidSubcircuitName(name) => write!(
                f,
                "subcircuit name {name:?} must be an ASCII letter followed by ASCII letters, \
                 digits and `_`, and not `gnd` in any case"
            ),
            Self::NodeNameCollision {
                first,
                second,
                node,
            } => write!(
                f,
                "terminals {first} and {second} both map to the SPICE node `{node}`; rename \
                 one of them"
            ),
            Self::NonFinite {
                field,
                index,
                value,
            } => match index {
                Some(index) => {
                    write!(
                        f,
                        "entry {index} of {field} is {value}, which cannot be written"
                    )
                }
                None => write!(f, "{field} is {value}, which cannot be written"),
            },
        }
    }
}

impl std::error::Error for Error {}

/// The SPICE node name of every terminal in `terminals`, in order, by [the
/// rule above](#node-names).
///
/// # Errors
///
/// [`Error::NodeNameCollision`] for the first pair of terminals, in terminal
/// order, whose node names coincide without regard to case.
pub fn node_names(terminals: &[String]) -> Result<Vec<String>, Error> {
    let nodes: Vec<String> = terminals.iter().map(|t| node_name(t)).collect();
    for (second, node) in nodes.iter().enumerate() {
        if let Some(first) = nodes[..second]
            .iter()
            .position(|other| other.eq_ignore_ascii_case(node))
        {
            return Err(Error::NodeNameCollision {
                first,
                second,
                node: node.clone(),
            });
        }
    }
    Ok(nodes)
}

fn node_name(terminal: &str) -> String {
    let mut node: String = terminal
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if !node.starts_with(|c: char| c.is_ascii_alphabetic())
        || node.eq_ignore_ascii_case("gnd")
        || node.eq_ignore_ascii_case("null")
    {
        node.insert(0, 'n');
    }
    node
}

/// The subcircuit written for `extraction`: its name and the node name of
/// each terminal, once the name, the node names and the numbers are checked.
struct Subcircuit {
    name: String,
    nodes: Vec<String>,
}

impl Subcircuit {
    fn new(extraction: &Extraction, name: &str) -> Result<Self, Error> {
        check_name(name)?;
        let nodes = node_names(&extraction.terminals)?;
        check_numbers(extraction)?;
        Ok(Self {
            name: name.to_string(),
            nodes,
        })
    }
}

/// An ASCII letter followed by ASCII letters, digits and `_`, and nothing
/// else, is a subcircuit name, unless it is `gnd` in any case: ngspice reads
/// that as the ground node and cannot find the subcircuit.
fn check_name(name: &str) -> Result<(), Error> {
    let mut chars = name.chars();
    let valid = matches!(chars.next(), Some(c) if c.is_ascii_alphabetic())
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
        && !name.eq_ignore_ascii_case("gnd");
    if valid {
        Ok(())
    } else {
        Err(Error::InvalidSubcircuitName(name.to_string()))
    }
}

fn check_numbers(extraction: &Extraction) -> Result<(), Error> {
    check_finite("sheet_resistance", None, extraction.sheet_resistance())?;
    check_all("conductance", &extraction.conductance)?;
    check_all("effective_resistance", &extraction.effective_resistance)?;
    for edge in &extraction.edges {
        check_finite("edge_conductance", None, edge.conductance)?;
        check_finite("edge_resistance", None, edge.resistance)?;
    }
    let diagnostics = &extraction.diagnostics;
    check_all("residuals", &diagnostics.residuals)?;
    check_finite("symmetry_error", None, diagnostics.symmetry_error)?;
    check_finite(
        "passivity_correction",
        None,
        diagnostics.passivity_correction,
    )?;
    check_finite("row_sum_error", None, diagnostics.row_sum_error)
}

fn check_finite(field: &'static str, index: Option<usize>, value: f64) -> Result<(), Error> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(Error::NonFinite {
            field,
            index,
            value,
        })
    }
}

fn check_all(field: &'static str, values: &[f64]) -> Result<(), Error> {
    for (index, value) in values.iter().enumerate() {
        check_finite(field, Some(index), *value)?;
    }
    Ok(())
}

/// `value` in the shortest decimal that reads back as the same binary64
/// number: plain notation from `1e-4` up to `1e16` in magnitude and
/// scientific notation outside.
fn number(value: f64) -> String {
    let magnitude = value.abs();
    if magnitude != 0.0 && !(1e-4..1e16).contains(&magnitude) {
        format!("{value:e}")
    } else {
        value.to_string()
    }
}

/// A terminal name for a header comment, between quotes by the caller: each
/// backslash, line break and control character is escaped, `\\`, `\n` or
/// `\u{7f}`, so the name stays on one line.
fn comment(name: &str) -> String {
    let mut out = String::with_capacity(name.len());
    for c in name.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c.is_control() => out.push_str(&format!("\\u{{{:x}}}", u32::from(c))),
            c => out.push(c),
        }
    }
    out
}

fn joined(values: impl Iterator<Item = String>) -> String {
    values.collect::<Vec<_>>().join(" ")
}

/// Writes the resistor network of `extraction` as [the SPICE
/// subcircuit](#subcircuit) `name`.
///
/// # Errors
///
/// [`Error::InvalidSubcircuitName`], [`Error::NodeNameCollision`] or
/// [`Error::NonFinite`]; nothing is written.
///
/// # Panics
///
/// Panics if an edge of `extraction` names a terminal that does not exist,
/// which [`extract`](crate::resistance::extract) never returns.
pub fn write_subckt(extraction: &Extraction, name: &str) -> Result<String, Error> {
    let subcircuit = Subcircuit::new(extraction, name)?;
    let diagnostics = &extraction.diagnostics;
    let nodes = &subcircuit.nodes;
    let mut lines = vec![
        format!(
            "* pex {}: extracted sheet-resistance network",
            env!("CARGO_PKG_VERSION")
        ),
        format!(
            "* sheet resistance: {} ohm per square",
            number(extraction.sheet_resistance())
        ),
        "* terminal: \"name\" -> SPICE node".to_string(),
    ];
    lines.extend(extraction.terminals.iter().zip(nodes).enumerate().map(
        |(index, (terminal, node))| format!("*   {index}: \"{}\" -> {node}", comment(terminal)),
    ));
    lines.extend([
        format!(
            "* mesh: {} cells, {} unknowns",
            diagnostics.cells, diagnostics.unknowns
        ),
        format!(
            "* conjugate gradient iterations per terminal: {}",
            joined(diagnostics.iterations.iter().map(|done| done.to_string()))
        ),
        format!(
            "* relative residual per terminal: {}",
            joined(
                diagnostics
                    .residuals
                    .iter()
                    .map(|residual| number(*residual))
            )
        ),
        format!("* symmetry error: {} S", number(diagnostics.symmetry_error)),
        format!(
            "* passivity correction: {} S",
            number(diagnostics.passivity_correction)
        ),
        format!("* row sum error: {} S", number(diagnostics.row_sum_error)),
        format!(".subckt {} {}", subcircuit.name, nodes.join(" ")),
    ]);
    lines.extend(extraction.edges.iter().enumerate().map(|(k, edge)| {
        format!(
            "R{} {} {} {}",
            k + 1,
            nodes[edge.a],
            nodes[edge.b],
            number(edge.resistance)
        )
    }));
    lines.push(format!(".ends {}", subcircuit.name));
    Ok(lines.join("\n") + "\n")
}

/// Writes `extraction` and its SPICE subcircuit `name` as [the JSON
/// report](#report).
///
/// # Errors
///
/// As [`write_subckt`]; nothing is written.
///
/// # Panics
///
/// As [`write_subckt`].
pub fn write_report(extraction: &Extraction, name: &str) -> Result<String, Error> {
    let subcircuit = Subcircuit::new(extraction, name)?;
    let diagnostics = &extraction.diagnostics;
    let ports: Vec<Value> = extraction
        .terminals
        .iter()
        .zip(&subcircuit.nodes)
        .enumerate()
        .map(|(index, (name, node))| {
            Value::Object(vec![
                ("index", Value::Count(index)),
                ("name", Value::text(name)),
                ("node", Value::text(node)),
            ])
        })
        .collect();
    let resistors: Vec<Value> = extraction
        .edges
        .iter()
        .enumerate()
        .map(|(k, edge)| {
            Value::Object(vec![
                ("name", Value::text(format!("R{}", k + 1))),
                ("a", Value::Count(edge.a)),
                ("b", Value::Count(edge.b)),
                ("node_a", Value::text(&subcircuit.nodes[edge.a])),
                ("node_b", Value::text(&subcircuit.nodes[edge.b])),
                ("conductance_s", Value::Number(edge.conductance)),
                ("resistance_ohm", Value::Number(edge.resistance)),
            ])
        })
        .collect();
    let report = Value::Object(vec![
        ("schema", Value::text("pex-extraction-report")),
        ("schema_version", Value::Count(1)),
        ("pex_version", Value::text(env!("CARGO_PKG_VERSION"))),
        ("subcircuit", Value::text(&subcircuit.name)),
        (
            "sheet_resistance_ohm_per_square",
            Value::Number(extraction.sheet_resistance()),
        ),
        ("ports", Value::Array(ports)),
        (
            "conductance_s",
            matrix(extraction.terminal_count(), &extraction.conductance),
        ),
        (
            "effective_resistance_ohm",
            matrix(
                extraction.terminal_count(),
                &extraction.effective_resistance,
            ),
        ),
        ("resistors", Value::Array(resistors)),
        (
            "diagnostics",
            Value::Object(vec![
                ("cells", Value::Count(diagnostics.cells)),
                ("unknowns", Value::Count(diagnostics.unknowns)),
                (
                    "iterations",
                    Value::Array(
                        diagnostics
                            .iterations
                            .iter()
                            .map(|done| Value::Count(*done))
                            .collect(),
                    ),
                ),
                (
                    "residuals",
                    Value::Array(
                        diagnostics
                            .residuals
                            .iter()
                            .map(|residual| Value::Number(*residual))
                            .collect(),
                    ),
                ),
                (
                    "symmetry_error_s",
                    Value::Number(diagnostics.symmetry_error),
                ),
                (
                    "passivity_correction_s",
                    Value::Number(diagnostics.passivity_correction),
                ),
                ("row_sum_error_s", Value::Number(diagnostics.row_sum_error)),
            ]),
        ),
    ]);
    Ok(report.write())
}

/// `entries` as a row-major matrix object of `n` rows and `n` columns.
fn matrix(n: usize, entries: &[f64]) -> Value {
    Value::Object(vec![
        ("rows", Value::Count(n)),
        ("columns", Value::Count(n)),
        (
            "row_major",
            Value::Array(entries.iter().map(|value| Value::Number(*value)).collect()),
        ),
    ])
}

#[cfg(test)]
mod tests {
    use super::{comment, node_names, number};

    #[test]
    fn numbers_read_back_as_the_same_binary64() {
        for value in [
            0.6,
            1e-4,
            1.2345678901234567e16,
            4e-9,
            1.5e20,
            0.1 + 0.2,
            -0.0,
            5.120000000003334e11,
        ] {
            assert_eq!(
                number(value).parse::<f64>().unwrap().to_bits(),
                value.to_bits(),
                "{value:e}"
            );
        }
        assert_eq!(number(0.6), "0.6");
        assert_eq!(number(1e-4), "0.0001");
        assert_eq!(number(9.999999999999999e-5), "9.999999999999999e-5");
        assert_eq!(number(4e-9), "4e-9");
        assert_eq!(number(1e16), "1e16");
        assert_eq!(number(-0.0), "-0");
    }

    #[test]
    fn comment_keeps_a_name_on_one_line() {
        assert_eq!(
            comment("a\\b\n\r\t\u{7f} \"q\""),
            "a\\\\b\\n\\r\\t\\u{7f} \"q\""
        );
        assert!(!comment("a\n.subckt x\n").contains('\n'));
    }

    #[test]
    fn names_are_mapped() {
        let names = ["1v8", "0", "left pad", "A[3]", "é", ""];
        let terminals: Vec<String> = names.iter().map(|name| (*name).to_string()).collect();
        assert_eq!(
            node_names(&terminals).unwrap(),
            ["n1v8", "n0", "left_pad", "A_3_", "n_", "n"]
        );
    }
}
