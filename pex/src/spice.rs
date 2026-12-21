//! SPICE subcircuit and JSON report writers for an extracted resistor
//! [`Network`].
//!
//! # Networks
//!
//! Both writers take the network of one conductor, the [`Extraction`] of
//! [`extract`](crate::resistance::extract), or of several conductors joined
//! by cuts, a [`Multilayer`]: the [`TerminalNetwork`] of
//! [`extract_multilayer`](crate::resistance::extract_multilayer) with the
//! coordinate scale, layers and cuts it was extracted from. The terminal
//! mapping, the cards and the diagnostics are written the same way for both.
//! Only what records the extraction differs: the sheet resistance of the one
//! conductor, or the coordinate scale, each layer and each cut.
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
//! and nothing is written. The rule is the same whatever conductor a
//! terminal is on, so two layers may not name terminals alike.
//! [`node_names`] returns the mapping alone.
//!
//! # Subcircuit
//!
//! [`write_subckt`] returns the text of one subcircuit:
//!
//! ```text
//! * pex <version>: extracted sheet-resistance network
//! * sheet resistance: <ohms per square> ohm per square
//! * coordinate scale: <um per unit> um per coordinate unit
//! * layer <index>: "<layer name>", sheet resistance <ohms per square> ohm per square
//! * cut <index>: "<lower layer>" - "<upper layer>", <ohms> ohm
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
//! The comments record the version of pex, what the network was extracted
//! from, the mapping of every terminal, by the index that numbers the
//! matrices, onto its name and its node, and the mesh diagnostics of the
//! extraction. An [`Extraction`] writes the `sheet resistance` line. A
//! [`Multilayer`] writes the `coordinate scale` line, one `layer` line per
//! conductor layer and one `cut` line per cut instead, layers and cuts in
//! input order and a cut from its lower to its upper layer. A terminal name
//! or layer name is written between quotes, each backslash, line break and
//! control character escaped as `\\`, `\n` or `\u{7f}`, so no name can add a
//! line to the deck.
//!
//! The ports of the `.subckt` card are the node names in terminal order, the
//! order of [`Network::terminals`]. Each edge of [`Network::edges`] is one
//! resistor card `R<k>`, `k` from 1 in edge order, between its two nodes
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
//! [`write_report`] returns the same network as one JSON object (RFC
//! 8259), one member per line and in this order:
//!
//! | Member | Content |
//! |--------|---------|
//! | `schema`, `schema_version` | `pex-extraction-report` and `1` for an [`Extraction`], `pex-multilayer-extraction-report` and `1` for a [`Multilayer`] |
//! | `pex_version` | Version of pex that wrote the report |
//! | `subcircuit` | The subcircuit name |
//! | `sheet_resistance_ohm_per_square` | Of an [`Extraction`]: sheet resistance of the conductor in ohms per square |
//! | `coordinate_scale_um_per_unit` | Of a [`Multilayer`]: micrometres per coordinate unit |
//! | `layers` | Of a [`Multilayer`]: one object per conductor layer, in input order: `index`, `name`, `sheet_resistance_ohm_per_square` in ohms per square |
//! | `cuts` | Of a [`Multilayer`]: one object per cut, in input order: `index`, `lower` and `upper`, the names of the conductor layers it joins, `resistance_ohm` of one cut |
//! | `ports` | One object per terminal, in order: `index`, the index of every matrix; `name`, the original terminal name; `node`, its SPICE node name |
//! | `conductance_s` | The terminal nodal conductance matrix in siemens |
//! | `effective_resistance_ohm` | The effective resistances in ohms |
//! | `resistors` | One object per resistor card, in order: `name`, `a` and `b`, the terminal indices of its ends, `node_a`, `node_b`, `conductance_s` and `resistance_ohm` |
//! | `diagnostics` | `cells`, `unknowns`, `iterations`, `residuals`, `symmetry_error_s`, `passivity_correction_s` and `row_sum_error_s` of the extraction |
//!
//! A report carries `sheet_resistance_ohm_per_square` alone or the three
//! members after it, by what its network was extracted from. A matrix is an
//! object of `rows`, `columns` and `row_major`, its entries row by row, all
//! `rows * columns` of them; entry `row * columns + column` is that entry of
//! [`Network::conductance`] or [`Network::effective_resistance`]. Residuals
//! are relative and the three errors are in siemens, as in
//! [`Diagnostics`](crate::resistance::Diagnostics). A name is an exact JSON
//! string of the original, escapes included, so it reads back as it was.
//!
//! # Errors
//!
//! Both writers first check the same things and write nothing on a fault:
//! the subcircuit name, the node names, and that every number they print is
//! finite, since neither a card nor JSON carries an infinity or a NaN; one
//! that is not is an [`Error::NonFinite`] naming its field and entry. Both
//! outputs depend on the network and the name alone, so equal input gives
//! the same bytes.

use std::fmt;

use crate::resistance::{
    Conductor, Diagnostics, Extraction, ResistorEdge, TerminalNetwork, ViaCut,
};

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
    /// `sheet_resistance`, or for a multilayer network the
    /// `coordinate_scale`, the `layer_sheet_resistance` of a layer or the
    /// `cut_resistance` of a cut, `index` numbering the layers or the cuts;
    /// `conductance`, `effective_resistance`, the `edge_conductance` or
    /// `edge_resistance` of the edges, `residuals`, `symmetry_error`,
    /// `passivity_correction` or `row_sum_error`.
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

/// A reduced resistor network between named terminals, with the diagnostics
/// of its extraction and what it was extracted from: what both writers write.
///
/// It is the [`Extraction`] of one conductor or the [`Multilayer`] network of
/// several. `conductance` and `effective_resistance` hold one entry per pair
/// of terminals, row-major in the order of `terminals`, and the `a` and `b`
/// of every edge index `terminals`.
pub trait Network {
    /// Terminal names, the order of every matrix and of the ports.
    fn terminals(&self) -> &[String];

    /// Terminal nodal conductance matrix, row-major, in siemens.
    fn conductance(&self) -> &[f64];

    /// Effective resistance between each pair of terminals with the others
    /// floating, row-major, in ohms.
    fn effective_resistance(&self) -> &[f64];

    /// One edge per resistor card, in card order.
    fn edges(&self) -> &[ResistorEdge];

    /// Mesh and solver diagnostics of the extraction.
    fn diagnostics(&self) -> &Diagnostics;

    /// What the network was extracted from, as the writers record it.
    fn source(&self) -> Source<'_>;
}

impl Network for Extraction {
    fn terminals(&self) -> &[String] {
        &self.terminals
    }

    fn conductance(&self) -> &[f64] {
        &self.conductance
    }

    fn effective_resistance(&self) -> &[f64] {
        &self.effective_resistance
    }

    fn edges(&self) -> &[ResistorEdge] {
        &self.edges
    }

    fn diagnostics(&self) -> &Diagnostics {
        &self.diagnostics
    }

    fn source(&self) -> Source<'_> {
        Source::Sheet {
            sheet_resistance: self.sheet_resistance(),
        }
    }
}

/// What a [`Network`] was extracted from: [`write_subckt`] writes it in the
/// lines after the first and [`write_report`] in the members after
/// `subcircuit`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Source<'a> {
    /// One conductor layer of `sheet_resistance` ohms per square.
    Sheet { sheet_resistance: f64 },

    /// Conductor layers joined by cuts, laid out at
    /// `coordinate_scale_um_per_unit` micrometres per coordinate unit: each
    /// layer and each cut in input order.
    Multilayer {
        coordinate_scale_um_per_unit: f64,
        layers: &'a [Layer],
        cuts: &'a [Cut],
    },
}

/// One conductor layer of a [`Multilayer`] network, by name and sheet
/// resistance.
#[derive(Debug, Clone, PartialEq)]
pub struct Layer {
    /// Name that vias refer to, as given to the extraction.
    pub name: String,
    /// In ohms per square.
    pub sheet_resistance_ohm_per_square: f64,
}

/// One cut of a [`Multilayer`] network, by the conductor layers it joins and
/// its resistance.
#[derive(Debug, Clone, PartialEq)]
pub struct Cut {
    /// Name of the conductor layer below the cut.
    pub lower: String,
    /// Name of the conductor layer above the cut.
    pub upper: String,
    /// Of one cut, in ohms.
    pub resistance_ohm: f64,
}

/// The network of a multilayer extraction for the writers: the
/// [`TerminalNetwork`] with the coordinate scale, conductor layers and cuts
/// it was extracted from, which the network itself does not carry.
///
/// [`Multilayer::new`] takes them from the arguments of
/// [`extract_multilayer`](crate::resistance::extract_multilayer). The fields
/// are public, so a kept network can be written from its metadata alone.
#[derive(Debug, Clone)]
pub struct Multilayer<'a> {
    /// The reduced network of the layers and cuts below.
    pub network: &'a TerminalNetwork,
    /// Micrometres per coordinate unit of the layout.
    pub coordinate_scale_um_per_unit: f64,
    /// In input order.
    pub layers: Vec<Layer>,
    /// In input order.
    pub cuts: Vec<Cut>,
}

impl<'a> Multilayer<'a> {
    /// The network `network` as
    /// [`extract_multilayer`](crate::resistance::extract_multilayer) returns
    /// it for `layers` and `cuts` at `dbu_um` micrometres per coordinate
    /// unit: each layer of `layers` by name and sheet resistance, each cut of
    /// `cuts` by the layers it joins and its resistance, and the scale.
    /// Nothing checks that these are the inputs `network` was extracted from.
    pub fn new(
        network: &'a TerminalNetwork,
        layers: &[(&str, &Conductor)],
        cuts: &[ViaCut<'_>],
        dbu_um: f64,
    ) -> Self {
        Self {
            network,
            coordinate_scale_um_per_unit: dbu_um,
            layers: layers
                .iter()
                .map(|&(name, conductor)| Layer {
                    name: name.to_string(),
                    sheet_resistance_ohm_per_square: conductor.sheet_resistance,
                })
                .collect(),
            cuts: cuts
                .iter()
                .map(|cut| Cut {
                    lower: cut.layer.lower.clone(),
                    upper: cut.layer.upper.clone(),
                    resistance_ohm: cut.layer.resistance_per_cut_ohm,
                })
                .collect(),
        }
    }
}

impl Network for Multilayer<'_> {
    fn terminals(&self) -> &[String] {
        &self.network.terminals
    }

    fn conductance(&self) -> &[f64] {
        &self.network.conductance
    }

    fn effective_resistance(&self) -> &[f64] {
        &self.network.effective_resistance
    }

    fn edges(&self) -> &[ResistorEdge] {
        &self.network.edges
    }

    fn diagnostics(&self) -> &Diagnostics {
        &self.network.diagnostics
    }

    fn source(&self) -> Source<'_> {
        Source::Multilayer {
            coordinate_scale_um_per_unit: self.coordinate_scale_um_per_unit,
            layers: &self.layers,
            cuts: &self.cuts,
        }
    }
}

/// The subcircuit written for a network: its name and the node name of each
/// terminal, once the name, the node names and the numbers are checked.
struct Subcircuit {
    name: String,
    nodes: Vec<String>,
}

impl Subcircuit {
    fn new(network: &impl Network, name: &str) -> Result<Self, Error> {
        check_name(name)?;
        let nodes = node_names(network.terminals())?;
        check_numbers(network)?;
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

fn check_numbers(network: &impl Network) -> Result<(), Error> {
    match network.source() {
        Source::Sheet { sheet_resistance } => {
            check_finite("sheet_resistance", None, sheet_resistance)?;
        }
        Source::Multilayer {
            coordinate_scale_um_per_unit,
            layers,
            cuts,
        } => {
            check_finite("coordinate_scale", None, coordinate_scale_um_per_unit)?;
            for (index, layer) in layers.iter().enumerate() {
                check_finite(
                    "layer_sheet_resistance",
                    Some(index),
                    layer.sheet_resistance_ohm_per_square,
                )?;
            }
            for (index, cut) in cuts.iter().enumerate() {
                check_finite("cut_resistance", Some(index), cut.resistance_ohm)?;
            }
        }
    }
    check_all("conductance", network.conductance())?;
    check_all("effective_resistance", network.effective_resistance())?;
    for edge in network.edges() {
        check_finite("edge_conductance", None, edge.conductance)?;
        check_finite("edge_resistance", None, edge.resistance)?;
    }
    let diagnostics = network.diagnostics();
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

/// A terminal or layer name for a header comment, between quotes by the
/// caller: each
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

/// Writes the resistor network of `network` as [the SPICE
/// subcircuit](#subcircuit) `name`.
///
/// # Errors
///
/// [`Error::InvalidSubcircuitName`], [`Error::NodeNameCollision`] or
/// [`Error::NonFinite`]; nothing is written.
///
/// # Panics
///
/// Panics if an edge of `network` names a terminal that does not exist,
/// which neither [`extract`](crate::resistance::extract) nor
/// [`extract_multilayer`](crate::resistance::extract_multilayer) returns.
pub fn write_subckt(network: &impl Network, name: &str) -> Result<String, Error> {
    let subcircuit = Subcircuit::new(network, name)?;
    let diagnostics = network.diagnostics();
    let nodes = &subcircuit.nodes;
    let mut lines = vec![format!(
        "* pex {}: extracted sheet-resistance network",
        env!("CARGO_PKG_VERSION")
    )];
    lines.extend(source_lines(network.source()));
    lines.push("* terminal: \"name\" -> SPICE node".to_string());
    lines.extend(network.terminals().iter().zip(nodes).enumerate().map(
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
    lines.extend(network.edges().iter().enumerate().map(|(k, edge)| {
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

/// The header lines after the first, [what `source` records of the
/// extraction](#subcircuit).
fn source_lines(source: Source<'_>) -> Vec<String> {
    match source {
        Source::Sheet { sheet_resistance } => vec![format!(
            "* sheet resistance: {} ohm per square",
            number(sheet_resistance)
        )],
        Source::Multilayer {
            coordinate_scale_um_per_unit,
            layers,
            cuts,
        } => {
            let mut lines = vec![format!(
                "* coordinate scale: {} um per coordinate unit",
                number(coordinate_scale_um_per_unit)
            )];
            lines.extend(layers.iter().enumerate().map(|(index, layer)| {
                format!(
                    "* layer {index}: \"{}\", sheet resistance {} ohm per square",
                    comment(&layer.name),
                    number(layer.sheet_resistance_ohm_per_square)
                )
            }));
            lines.extend(cuts.iter().enumerate().map(|(index, cut)| {
                format!(
                    "* cut {index}: \"{}\" - \"{}\", {} ohm",
                    comment(&cut.lower),
                    comment(&cut.upper),
                    number(cut.resistance_ohm)
                )
            }));
            lines
        }
    }
}

/// Writes `network` and its SPICE subcircuit `name` as [the JSON
/// report](#report).
///
/// # Errors
///
/// As [`write_subckt`]; nothing is written.
///
/// # Panics
///
/// As [`write_subckt`].
pub fn write_report(network: &impl Network, name: &str) -> Result<String, Error> {
    let subcircuit = Subcircuit::new(network, name)?;
    let nodes = &subcircuit.nodes;
    let ports: Vec<Value> = network
        .terminals()
        .iter()
        .zip(nodes)
        .enumerate()
        .map(|(index, (name, node))| {
            Value::Object(vec![
                ("index", Value::Count(index)),
                ("name", Value::text(name)),
                ("node", Value::text(node)),
            ])
        })
        .collect();
    let resistors: Vec<Value> = network
        .edges()
        .iter()
        .enumerate()
        .map(|(k, edge)| {
            Value::Object(vec![
                ("name", Value::text(format!("R{}", k + 1))),
                ("a", Value::Count(edge.a)),
                ("b", Value::Count(edge.b)),
                ("node_a", Value::text(&nodes[edge.a])),
                ("node_b", Value::text(&nodes[edge.b])),
                ("conductance_s", Value::Number(edge.conductance)),
                ("resistance_ohm", Value::Number(edge.resistance)),
            ])
        })
        .collect();
    let (schema, source) = source_members(network.source());
    let n = network.terminals().len();
    let mut members = vec![
        ("schema", Value::text(schema)),
        ("schema_version", Value::Count(1)),
        ("pex_version", Value::text(env!("CARGO_PKG_VERSION"))),
        ("subcircuit", Value::text(&subcircuit.name)),
    ];
    members.extend(source);
    members.extend([
        ("ports", Value::Array(ports)),
        ("conductance_s", matrix(n, network.conductance())),
        (
            "effective_resistance_ohm",
            matrix(n, network.effective_resistance()),
        ),
        ("resistors", Value::Array(resistors)),
        ("diagnostics", diagnostics_member(network.diagnostics())),
    ]);
    Ok(Value::Object(members).write())
}

/// The `schema` of the report of `source`, and the members after `subcircuit`
/// [that record what the network was extracted from](#report).
fn source_members(source: Source<'_>) -> (&'static str, Vec<(&'static str, Value)>) {
    match source {
        Source::Sheet { sheet_resistance } => (
            "pex-extraction-report",
            vec![(
                "sheet_resistance_ohm_per_square",
                Value::Number(sheet_resistance),
            )],
        ),
        Source::Multilayer {
            coordinate_scale_um_per_unit,
            layers,
            cuts,
        } => (
            "pex-multilayer-extraction-report",
            vec![
                (
                    "coordinate_scale_um_per_unit",
                    Value::Number(coordinate_scale_um_per_unit),
                ),
                (
                    "layers",
                    Value::Array(
                        layers
                            .iter()
                            .enumerate()
                            .map(|(index, layer)| {
                                Value::Object(vec![
                                    ("index", Value::Count(index)),
                                    ("name", Value::text(&layer.name)),
                                    (
                                        "sheet_resistance_ohm_per_square",
                                        Value::Number(layer.sheet_resistance_ohm_per_square),
                                    ),
                                ])
                            })
                            .collect(),
                    ),
                ),
                (
                    "cuts",
                    Value::Array(
                        cuts.iter()
                            .enumerate()
                            .map(|(index, cut)| {
                                Value::Object(vec![
                                    ("index", Value::Count(index)),
                                    ("lower", Value::text(&cut.lower)),
                                    ("upper", Value::text(&cut.upper)),
                                    ("resistance_ohm", Value::Number(cut.resistance_ohm)),
                                ])
                            })
                            .collect(),
                    ),
                ),
            ],
        ),
    }
}

/// The `diagnostics` member of a report.
fn diagnostics_member(diagnostics: &Diagnostics) -> Value {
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
    ])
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
