//! The JSON report of the [SPICE writers](super), written by Serde.
//!
//! A report has one of two fixed schemas, of a single layer or of a multilayer
//! network, so it is one tree of private Serde structs:
//! a struct keeps its fields and a slice its items in the order declared, and
//! no hash table takes part. [`ReportFormatter`] writes a number as [the SPICE
//! writers write numbers](super#subcircuit), which is not the shortest decimal
//! Serde chooses, and leaves the rest to Serde's pretty formatter: an object
//! or an array writes one member or item per line, indented by two spaces per
//! level; a string escapes what JSON requires, the quote, the backslash and
//! the control characters U+0000 to U+001F, and writes every other character
//! as it is, those outside ASCII and U+007F included. The syntax is that of
//! RFC 8259.

use std::io;

use serde::Serialize;
use serde_json::ser::{Formatter, PrettyFormatter};
use serde_json::Serializer;

use super::{Network, Source, Subcircuit};

/// The report of a network, its members in the order they are written: the
/// sheet resistance of a single layer, or the coordinate scale, layers and
/// cuts of a multilayer network, never both and never neither.
#[derive(Serialize)]
struct Report<'a> {
    schema: &'static str,
    schema_version: usize,
    pex_version: &'static str,
    subcircuit: &'a str,
    #[serde(skip_serializing_if = "Option::is_none")]
    sheet_resistance_ohm_per_square: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    coordinate_scale_um_per_unit: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    layers: Option<Vec<Layer<'a>>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    cuts: Option<Vec<Cut<'a>>>,
    ports: Vec<Port<'a>>,
    conductance_s: Matrix<'a>,
    effective_resistance_ohm: Matrix<'a>,
    resistors: Vec<Resistor<'a>>,
    diagnostics: Diagnostics<'a>,
}

/// One terminal of `ports`.
#[derive(Serialize)]
struct Port<'a> {
    index: usize,
    name: &'a str,
    node: &'a str,
}

/// One conductor layer of `layers`.
#[derive(Serialize)]
struct Layer<'a> {
    index: usize,
    name: &'a str,
    sheet_resistance_ohm_per_square: f64,
}

/// One cut of `cuts`.
#[derive(Serialize)]
struct Cut<'a> {
    index: usize,
    lower: &'a str,
    upper: &'a str,
    resistance_ohm: f64,
}

/// A matrix object, its entries row by row.
#[derive(Serialize)]
struct Matrix<'a> {
    rows: usize,
    columns: usize,
    row_major: &'a [f64],
}

/// One resistor card of `resistors`.
#[derive(Serialize)]
struct Resistor<'a> {
    name: String,
    a: usize,
    b: usize,
    node_a: &'a str,
    node_b: &'a str,
    conductance_s: f64,
    resistance_ohm: f64,
}

/// The `diagnostics` of the extraction.
#[derive(Serialize)]
struct Diagnostics<'a> {
    cells: usize,
    unknowns: usize,
    iterations: &'a [usize],
    residuals: &'a [f64],
    symmetry_error_s: f64,
    passivity_correction_s: f64,
    row_sum_error_s: f64,
}

/// Writes `network` and its `subcircuit` as the JSON report, ending in one
/// newline.
pub(super) fn write(network: &impl Network, subcircuit: &Subcircuit) -> String {
    let diagnostics = network.diagnostics();
    let nodes = &subcircuit.nodes;
    let n = network.terminals().len();
    let (schema, sheet, scale, layers, cuts) = match network.source() {
        Source::Sheet { sheet_resistance } => (
            "pex-extraction-report",
            Some(sheet_resistance),
            None,
            None,
            None,
        ),
        Source::Multilayer {
            coordinate_scale_um_per_unit,
            layers,
            cuts,
        } => (
            "pex-multilayer-extraction-report",
            None,
            Some(coordinate_scale_um_per_unit),
            Some(
                layers
                    .iter()
                    .enumerate()
                    .map(|(index, layer)| Layer {
                        index,
                        name: layer.name.as_str(),
                        sheet_resistance_ohm_per_square: layer.sheet_resistance_ohm_per_square,
                    })
                    .collect(),
            ),
            Some(
                cuts.iter()
                    .enumerate()
                    .map(|(index, cut)| Cut {
                        index,
                        lower: cut.lower.as_str(),
                        upper: cut.upper.as_str(),
                        resistance_ohm: cut.resistance_ohm,
                    })
                    .collect(),
            ),
        ),
    };
    encode(&Report {
        schema,
        schema_version: 1,
        pex_version: env!("CARGO_PKG_VERSION"),
        subcircuit: &subcircuit.name,
        sheet_resistance_ohm_per_square: sheet,
        coordinate_scale_um_per_unit: scale,
        layers,
        cuts,
        ports: network
            .terminals()
            .iter()
            .zip(nodes)
            .enumerate()
            .map(|(index, (name, node))| Port {
                index,
                name: name.as_str(),
                node: node.as_str(),
            })
            .collect(),
        conductance_s: Matrix {
            rows: n,
            columns: n,
            row_major: network.conductance(),
        },
        effective_resistance_ohm: Matrix {
            rows: n,
            columns: n,
            row_major: network.effective_resistance(),
        },
        resistors: network
            .edges()
            .iter()
            .enumerate()
            .map(|(k, edge)| Resistor {
                name: format!("R{}", k + 1),
                a: edge.a,
                b: edge.b,
                node_a: &nodes[edge.a],
                node_b: &nodes[edge.b],
                conductance_s: edge.conductance,
                resistance_ohm: edge.resistance,
            })
            .collect(),
        diagnostics: Diagnostics {
            cells: diagnostics.cells,
            unknowns: diagnostics.unknowns,
            iterations: &diagnostics.iterations,
            residuals: &diagnostics.residuals,
            symmetry_error_s: diagnostics.symmetry_error,
            passivity_correction_s: diagnostics.passivity_correction,
            row_sum_error_s: diagnostics.row_sum_error,
        },
    })
}

/// `value` as JSON text by [`ReportFormatter`], ending in one newline.
fn encode<T: Serialize>(value: &T) -> String {
    let mut out = Vec::new();
    let mut serializer = Serializer::with_formatter(&mut out, ReportFormatter::new());
    value.serialize(&mut serializer).unwrap();
    out.push(b'\n');
    String::from_utf8(out).unwrap()
}

/// A Serde JSON formatter that writes a number as [the SPICE writers write
/// numbers](super#subcircuit) and the layout as Serde's pretty formatter.
struct ReportFormatter {
    pretty: PrettyFormatter<'static>,
}

impl ReportFormatter {
    fn new() -> Self {
        Self {
            pretty: PrettyFormatter::new(),
        }
    }
}

impl Formatter for ReportFormatter {
    fn write_f64<W>(&mut self, writer: &mut W, value: f64) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        writer.write_all(super::number(value).as_bytes())
    }

    fn begin_array<W>(&mut self, writer: &mut W) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        self.pretty.begin_array(writer)
    }

    fn end_array<W>(&mut self, writer: &mut W) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        self.pretty.end_array(writer)
    }

    fn begin_array_value<W>(&mut self, writer: &mut W, first: bool) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        self.pretty.begin_array_value(writer, first)
    }

    fn end_array_value<W>(&mut self, writer: &mut W) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        self.pretty.end_array_value(writer)
    }

    fn begin_object<W>(&mut self, writer: &mut W) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        self.pretty.begin_object(writer)
    }

    fn end_object<W>(&mut self, writer: &mut W) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        self.pretty.end_object(writer)
    }

    fn begin_object_key<W>(&mut self, writer: &mut W, first: bool) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        self.pretty.begin_object_key(writer, first)
    }

    fn begin_object_value<W>(&mut self, writer: &mut W) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        self.pretty.begin_object_value(writer)
    }

    fn end_object_value<W>(&mut self, writer: &mut W) -> io::Result<()>
    where
        W: ?Sized + io::Write,
    {
        self.pretty.end_object_value(writer)
    }
}

#[cfg(test)]
mod tests {
    use serde::Serialize;

    use super::encode;

    #[derive(Serialize)]
    struct Empty {}

    #[derive(Serialize)]
    struct Example {
        text: &'static str,
        count: u32,
        pair: (f64, Empty),
        none: Vec<u32>,
        unit: Empty,
    }

    #[test]
    fn strings_are_escaped_and_members_and_items_are_one_per_line() {
        let example = Example {
            text: "a\"b\\c\n\u{1}\u{1f}\u{8}\u{c}\r\t\u{7f}\u{e9}",
            count: 1,
            pair: (0.5, Empty {}),
            none: Vec::new(),
            unit: Empty {},
        };
        assert_eq!(
            encode(&example),
            "{\n  \"text\": \"a\\\"b\\\\c\\n\\u0001\\u001f\\b\\f\\r\\t\u{7f}\u{e9}\",\n  \"count\": 1,\n  \"pair\": [\n    0.5,\n    {}\n  ],\n  \"none\": [],\n  \"unit\": {}\n}\n"
        );
    }

    #[test]
    fn numbers_are_written_as_the_spice_writers_write_them() {
        let numbers = [
            1e-4,
            9.999999999999999e-5,
            1e16,
            9999999999999998.0,
            0.0,
            -0.0,
            4e-9,
        ];
        assert_eq!(
            encode(&numbers),
            "[\n  0.0001,\n  9.999999999999999e-5,\n  1e16,\n  9999999999999998,\n  0,\n  -0,\n  4e-9\n]\n"
        );
    }
}
