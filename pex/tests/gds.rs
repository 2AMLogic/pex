//! Acceptance tests for `pex::gds`, the reader of a binary GDSII stream
//! into the layout model, and for the `pex` command on a stream.
//!
//! The committed fixture `pex/tests/fixtures/wires.gds` is written by
//! `scripts/gds-fixture.py`, which documents what it draws, and the
//! writer of this file builds the same stream and holds the file to it
//! byte for byte. Its cell `CROSSING` is the crossing case of
//! the geode-fem reference (`pex/tests/fixtures/geode-fem.json`), read
//! from a stream this time; its top cell `WIRES` adds two parallel runs
//! joined by an array of cuts and a run placed by reflection. Every net
//! is named by its texts, which bind a port each; the pins of the
//! instances at the other ends of the wires are in the fixture's layer
//! map, `wires-map.json`. Every stream a fault needs is built in this
//! file, record by record.
//!
//! The fixture is held to the model drawn by hand, net for net, and the
//! pipeline is held to give the same bytes from the stream as from that
//! model. The capacitances of the crossing cell are held to the
//! geode-fem reference within the sum of its error, derived as
//! `pex/tests/geode_fem.rs` derives it, and the panel error of a series
//! through the pipeline. With ngspice on `PATH`, the subcircuit written
//! from the stream is run.

use std::fs;
use std::process::Command;

mod common;

#[path = "common/acceptance.rs"]
mod acceptance;
#[path = "common/network.rs"]
mod network;

use acceptance::{close, options, schur, Directory};
use common::{ngspice_on_path, ngspice_raw, parse_raw};
use network::{capacitance, check_invariants};
use pex::capacitance::{Boundary, Medium};
use pex::gds::{Error, FillMap, LabelMap, LayerMap, Library, Read, ViaMap, Warning};
use pex::layout::{Cut, Direction, Layout, Pin, PinKind, Shape};
use pex::pipeline::{self, Dielectric, Extraction, Options};
use pex::resistance::Point;
use pex::stackup::Stackup;
use serde::Deserialize;

const GDS: &[u8] = include_bytes!("fixtures/wires.gds");
const STACKUP: &str = include_str!("fixtures/wires-stackup.toml");
const MAP: &str = include_str!("fixtures/wires-map.json");
const FILL_GDS: &[u8] = include_bytes!("fixtures/fill.gds");
const FILL_MAP: &str = include_str!("fixtures/fill-map.json");
const DBU_UM: f64 = 0.001;
const OXIDE: f64 = 3.9;
const PANEL_SAFETY: f64 = 2.0;

// The fixture, as the library reads it.

fn stackup() -> Stackup {
    Stackup::from_toml(STACKUP).unwrap()
}

/// The stackup with the heights of its two conductor layers exchanged,
/// the negative control of the reference comparison.
fn exchanged() -> Stackup {
    let text = STACKUP
        .replace(
            "z_bottom_um = 0.5\nthickness_um = 0.5",
            "z_bottom_um = 1.4\nthickness_um = 0.5",
        )
        .replace(
            "z_bottom_um = 1.4\nthickness_um = 0.4",
            "z_bottom_um = 0.5\nthickness_um = 0.4",
        );
    let stackup = Stackup::from_toml(&text).unwrap();
    assert_eq!(stackup.conductors[0].z_bottom_um, 1.4);
    assert_eq!(stackup.conductors[1].z_bottom_um, 0.5);
    stackup
}

/// The fixture map for the cell: for `CROSSING`, without the pins of
/// the instances on the metal of `WIRES` alone.
fn map(cell: &str) -> LayerMap {
    let mut map = LayerMap::from_json(MAP).unwrap();
    if cell == "CROSSING" {
        map.pins.retain(
            |pin| matches!(&pin.kind, PinKind::Instance { path } if path.as_slice() == ["U1"]),
        );
    }
    LayerMap {
        cell: Some(cell.to_owned()),
        ..map
    }
}

/// A pin of an instance `instance` named `name` on the rectangle.
fn instance(
    name: &str,
    instance: &str,
    direction: Direction,
    layer: &str,
    min: (i64, i64),
    max: (i64, i64),
) -> Pin {
    Pin {
        name: name.to_owned(),
        kind: PinKind::Instance {
            path: vec![instance.to_owned()],
        },
        direction,
        layer: layer.to_owned(),
        min: Point::new(min.0, min.1),
        max: Point::new(max.0, max.1),
    }
}

fn read(cell: &str) -> Read {
    Library::from_bytes(GDS)
        .unwrap()
        .read(&stackup(), &map(cell))
        .unwrap()
}

// The model by hand.

fn rect(x0: i64, y0: i64, x1: i64, y1: i64) -> Vec<Point> {
    vec![
        Point::new(x0, y0),
        Point::new(x1, y0),
        Point::new(x1, y1),
        Point::new(x0, y1),
    ]
}

fn shape(layer: &str, net: &str, outline: Vec<Point>) -> Shape {
    Shape {
        layer: layer.to_owned(),
        floating: false,
        net: Some(net.to_owned()),
        outline,
        holes: Vec::new(),
    }
}

fn cut(x: i64, y: i64) -> Cut {
    Cut {
        via: 0,
        centre: Point::new(x, y),
    }
}

/// The port a text binds: the square micrometre about `(x, y)`.
fn port(name: &str, layer: &str, x: i64, y: i64) -> Pin {
    Pin {
        name: name.to_owned(),
        kind: PinKind::Port,
        direction: Direction::InOut,
        layer: layer.to_owned(),
        min: Point::new(x - 500, y - 500),
        max: Point::new(x + 500, y + 500),
    }
}

/// `CROSSING`: the along_x wire on `M1` and the along_y wire on `M2`,
/// each named by a text that binds a port at one end, with the pin of
/// an instance at the other.
fn crossing() -> Layout {
    Layout {
        dbu_um: DBU_UM,
        shapes: vec![
            shape("M1", "AX0", rect(0, 4500, 10000, 5500)),
            shape("M2", "AY0", rect(4700, 0, 5300, 10000)),
        ],
        cuts: Vec::new(),
        pins: vec![
            instance(
                "AX9",
                "U1",
                Direction::Output,
                "M1",
                (9000, 4500),
                (10000, 5500),
            ),
            instance(
                "AY9",
                "U1",
                Direction::Output,
                "M2",
                (4500, 9000),
                (5500, 10000),
            ),
            port("AX0", "M1", 500, 5000),
            port("AY0", "M2", 5000, 500),
        ],
    }
}

/// `WIRES`: the crossing, a box on `M1` joined through four cuts to a
/// run on `M2`, and a second run on `M2` placed by reflection; each net
/// named by its texts, a port at one end and the pin of an instance at
/// the other.
fn wires() -> Layout {
    Layout {
        dbu_um: DBU_UM,
        shapes: vec![
            shape("M1", "P0", rect(0, 0, 10000, 1000)),
            shape("M1", "AX0", rect(0, 4500, 10000, 5500)),
            shape("M2", "AY0", rect(4700, 0, 5300, 10000)),
            shape("M2", "P0", rect(8000, 0, 18000, 1000)),
            shape("M2", "Q0", rect(12000, 3000, 22000, 4000)),
        ],
        cuts: vec![
            cut(8500, 300),
            cut(9000, 300),
            cut(8500, 500),
            cut(9000, 500),
        ],
        pins: vec![
            instance(
                "AX9",
                "U1",
                Direction::Output,
                "M1",
                (9000, 4500),
                (10000, 5500),
            ),
            instance(
                "AY9",
                "U1",
                Direction::Output,
                "M2",
                (4500, 9000),
                (5500, 10000),
            ),
            instance(
                "P9",
                "U2",
                Direction::Input,
                "M2",
                (17000, 0),
                (18000, 1000),
            ),
            instance(
                "Q9",
                "U2",
                Direction::Input,
                "M2",
                (21000, 3000),
                (22000, 4000),
            ),
            port("AX0", "M1", 500, 5000),
            port("AY0", "M2", 5000, 500),
            port("P0", "M1", 500, 500),
            port("Q0", "M2", 12500, 3500),
        ],
    }
}

// The pipeline.

fn dielectric() -> Dielectric {
    Dielectric::Homogeneous(Medium {
        epsilon_r: OXIDE,
        boundary: Boundary::GroundPlane { z_um: 0.0 },
    })
}

fn extract(layout: &Layout, stackup: &Stackup, options: &Options) -> Extraction {
    pipeline::extract(layout, stackup, &dielectric(), options).unwrap()
}

/// The SPEF, the SPICE and the JSON of an extraction, as the command
/// writes them.
fn bytes(extraction: &Extraction) -> [String; 3] {
    [
        extraction.spef().unwrap(),
        extraction.spice("dut").unwrap(),
        extraction.json().unwrap(),
    ]
}

// A writer of streams, for the faults.

mod gds {
    pub const NO_DATA: u8 = 0x00;
    pub const BIT_ARRAY: u8 = 0x01;
    pub const INT2: u8 = 0x02;
    pub const INT4: u8 = 0x03;
    pub const REAL8: u8 = 0x05;
    pub const ASCII: u8 = 0x06;
    pub const HEADER: u8 = 0x00;
    pub const BGNLIB: u8 = 0x01;
    pub const LIBNAME: u8 = 0x02;
    pub const UNITS: u8 = 0x03;
    pub const ENDLIB: u8 = 0x04;
    pub const BGNSTR: u8 = 0x05;
    pub const STRNAME: u8 = 0x06;
    pub const ENDSTR: u8 = 0x07;
    pub const BOUNDARY: u8 = 0x08;
    pub const PATH: u8 = 0x09;
    pub const SREF: u8 = 0x0A;
    pub const AREF: u8 = 0x0B;
    pub const TEXT: u8 = 0x0C;
    pub const LAYER: u8 = 0x0D;
    pub const DATATYPE: u8 = 0x0E;
    pub const WIDTH: u8 = 0x0F;
    pub const XY: u8 = 0x10;
    pub const ENDEL: u8 = 0x11;
    pub const SNAME: u8 = 0x12;
    pub const COLROW: u8 = 0x13;
    pub const NODE: u8 = 0x15;
    pub const TEXTTYPE: u8 = 0x16;
    pub const STRING: u8 = 0x19;
    pub const STRANS: u8 = 0x1A;
    pub const MAG: u8 = 0x1B;
    pub const ANGLE: u8 = 0x1C;
    pub const PATHTYPE: u8 = 0x21;
    pub const PLEX: u8 = 0x2F;
    pub const ELFLAGS: u8 = 0x26;
    pub const NODETYPE: u8 = 0x2A;
    pub const PROPATTR: u8 = 0x2B;
    pub const PROPVALUE: u8 = 0x2C;
    pub const BOX: u8 = 0x2D;
    pub const BOXTYPE: u8 = 0x2E;
    pub const BGNEXTN: u8 = 0x30;
    pub const ENDEXTN: u8 = 0x31;

    /// A record: its length, the header included, its type, its data
    /// type and its data.
    pub fn record(kind: u8, data_type: u8, body: &[u8]) -> Vec<u8> {
        let length = (body.len() + 4) as u16;
        let mut record = Vec::with_capacity(body.len() + 4);
        record.extend_from_slice(&length.to_be_bytes());
        record.push(kind);
        record.push(data_type);
        record.extend_from_slice(body);
        record
    }

    pub fn int2(kind: u8, values: &[i16]) -> Vec<u8> {
        let body: Vec<u8> = values.iter().flat_map(|v| v.to_be_bytes()).collect();
        record(kind, INT2, &body)
    }

    pub fn int4(kind: u8, values: &[i32]) -> Vec<u8> {
        let body: Vec<u8> = values.iter().flat_map(|v| v.to_be_bytes()).collect();
        record(kind, INT4, &body)
    }

    pub fn bits(kind: u8, value: u16) -> Vec<u8> {
        record(kind, BIT_ARRAY, &value.to_be_bytes())
    }

    /// The points of an XY record, or of several in a row for `records`.
    pub fn xy(points: &[(i32, i32)], records: usize) -> Vec<u8> {
        let mut bytes = Vec::new();
        for part in points.chunks(points.len().div_ceil(records).max(1)) {
            let values: Vec<i32> = part.iter().flat_map(|&(x, y)| [x, y]).collect();
            bytes.extend(int4(XY, &values));
        }
        bytes
    }

    pub fn string(kind: u8, text: &[u8]) -> Vec<u8> {
        let mut body = text.to_vec();
        if !body.len().is_multiple_of(2) {
            body.push(0);
        }
        record(kind, ASCII, &body)
    }

    /// An eight-byte real of the format, as the fixture script writes it.
    pub fn real(value: f64) -> [u8; 8] {
        if value == 0.0 {
            return [0; 8];
        }
        let (sign, value) = if value < 0.0 {
            (0x80, -value)
        } else {
            (0, value)
        };
        let mut exponent = (value.log(16.0).ceil() as i32).clamp(-64, 63);
        let mut mantissa = value / 16f64.powi(exponent);
        if mantissa >= 1.0 {
            exponent += 1;
            mantissa /= 16.0;
        }
        let mut bits = (mantissa * 2f64.powi(56)).round() as u64;
        if bits >= 1 << 56 {
            bits >>= 4;
            exponent += 1;
        }
        let mut bytes = [0u8; 8];
        bytes[0] = sign | ((exponent + 64) as u8);
        bytes[1..].copy_from_slice(&bits.to_be_bytes()[1..]);
        bytes
    }

    pub fn reals(kind: u8, values: &[f64]) -> Vec<u8> {
        let body: Vec<u8> = values.iter().flat_map(|v| real(*v)).collect();
        record(kind, REAL8, &body)
    }

    /// The record an element or a structure opens with, of no data.
    pub fn open(kind: u8) -> Vec<u8> {
        record(kind, NO_DATA, &[])
    }

    pub fn boundary(layer: u8, datatype: u8, points: &[(i32, i32)]) -> Vec<u8> {
        let mut element = open(BOUNDARY);
        element.extend(int2(LAYER, &[layer as i16]));
        element.extend(int2(DATATYPE, &[datatype as i16]));
        element.extend(xy(points, 1));
        element.extend(open(ENDEL));
        element
    }

    pub fn path(
        layer: u8,
        pathtype: Option<i16>,
        width: Option<i32>,
        extensions: Option<(i32, i32)>,
        points: &[(i32, i32)],
    ) -> Vec<u8> {
        let mut element = open(PATH);
        element.extend(int2(LAYER, &[layer as i16]));
        element.extend(int2(DATATYPE, &[20]));
        if let Some(pathtype) = pathtype {
            element.extend(int2(PATHTYPE, &[pathtype]));
        }
        if let Some(width) = width {
            element.extend(int4(WIDTH, &[width]));
        }
        if let Some((begin, end)) = extensions {
            element.extend(int4(BGNEXTN, &[begin]));
            element.extend(int4(ENDEXTN, &[end]));
        }
        element.extend(xy(points, 1));
        element.extend(open(ENDEL));
        element
    }

    pub fn r#box(layer: u8, boxtype: u8, points: &[(i32, i32)]) -> Vec<u8> {
        let mut element = open(BOX);
        element.extend(int2(LAYER, &[layer as i16]));
        element.extend(int2(BOXTYPE, &[boxtype as i16]));
        element.extend(xy(points, 1));
        element.extend(open(ENDEL));
        element
    }

    /// An SREF; `strans` is its flags with the magnification and the
    /// angle that follow them.
    pub fn sref(
        name: &str,
        at: (i32, i32),
        strans: Option<(u16, Option<f64>, Option<f64>)>,
    ) -> Vec<u8> {
        let mut element = open(SREF);
        element.extend(string(SNAME, name.as_bytes()));
        if let Some((flags, magnification, angle)) = strans {
            element.extend(record(STRANS, BIT_ARRAY, &flags.to_be_bytes()));
            if let Some(magnification) = magnification {
                element.extend(reals(MAG, &[magnification]));
            }
            if let Some(angle) = angle {
                element.extend(reals(ANGLE, &[angle]));
            }
        }
        element.extend(xy(&[at], 1));
        element.extend(open(ENDEL));
        element
    }

    pub fn aref(name: &str, columns: i16, rows: i16, points: &[(i32, i32)]) -> Vec<u8> {
        let mut element = open(AREF);
        element.extend(string(SNAME, name.as_bytes()));
        element.extend(int2(COLROW, &[columns, rows]));
        element.extend(xy(points, 1));
        element.extend(open(ENDEL));
        element
    }

    pub fn text(layer: u8, texttype: u8, name: &str, at: (i32, i32)) -> Vec<u8> {
        let mut element = open(TEXT);
        element.extend(int2(LAYER, &[layer as i16]));
        element.extend(int2(TEXTTYPE, &[texttype as i16]));
        element.extend(xy(&[at], 1));
        element.extend(string(STRING, name.as_bytes()));
        element.extend(open(ENDEL));
        element
    }

    pub fn node(layer: u8, points: &[(i32, i32)]) -> Vec<u8> {
        let mut element = open(NODE);
        element.extend(int2(LAYER, &[layer as i16]));
        element.extend(int2(NODETYPE, &[0]));
        element.extend(xy(points, 1));
        element.extend(open(ENDEL));
        element
    }

    /// A library of one or more cells, each with its elements.
    pub fn library(cells: &[(&str, &[Vec<u8>])]) -> Vec<u8> {
        named(b"test", cells)
    }

    /// A library of the name, as [`library`].
    pub fn named(name: &[u8], cells: &[(&str, &[Vec<u8>])]) -> Vec<u8> {
        let mut library = int2(HEADER, &[600]);
        library.extend(int2(BGNLIB, &[0; 12]));
        library.extend(string(LIBNAME, name));
        library.extend(reals(UNITS, &[0.001, 1e-9]));
        for (name, elements) in cells {
            library.extend(int2(BGNSTR, &[0; 12]));
            library.extend(string(STRNAME, name.as_bytes()));
            for element in elements.iter() {
                library.extend_from_slice(element);
            }
            library.extend(open(ENDSTR));
        }
        library.extend(open(ENDLIB));
        library
    }

    /// The library of one cell with its elements.
    pub fn one(elements: &[Vec<u8>]) -> Vec<u8> {
        library(&[("TOP", elements)])
    }

    pub fn square(x0: i32, y0: i32, x1: i32, y1: i32) -> Vec<(i32, i32)> {
        vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]
    }
}

// The tests.

/// The stream the fixture script writes, from the writer of this file.
fn fixture() -> Vec<u8> {
    use gds::*;
    let square = |x0: i32, y0: i32, x1: i32, y1: i32| square(x0, y0, x1, y1);
    let bar_x = (
        "BAR_X",
        vec![boundary(68, 20, &square(0, 4500, 10000, 5500))],
    );
    let bar_y = ("BAR_Y", vec![boundary(69, 20, &square(0, 0, 10000, 600))]);
    let via1 = ("VIA1", vec![r#box(67, 44, &square(-100, -100, 100, 100))]);
    let run = (
        "RUN",
        vec![path(
            69,
            Some(0),
            Some(1000),
            None,
            &[(0, 500), (10000, 500)],
        )],
    );
    let crossing = (
        "CROSSING",
        vec![
            sref("BAR_X", (0, 0), None),
            sref("BAR_Y", (5300, 0), Some((0, None, Some(90.0)))),
            text(68, 5, "AX0", (500, 5000)),
            text(68, 5, "AX0", (9500, 5000)),
            text(69, 5, "AY0", (5000, 500)),
            text(69, 5, "AY0", (5000, 9500)),
        ],
    );
    let mut top = r#box(68, 20, &square(0, 0, 10000, 1000));
    let end = top.len() - open(ENDEL).len();
    top.splice(
        end..end,
        [int2(PROPATTR, &[1]), string(PROPVALUE, b"pex fixture")].concat(),
    );
    let top = (
        "WIRES",
        vec![
            top,
            sref("CROSSING", (0, 0), None),
            sref("RUN", (8000, 0), None),
            sref("RUN", (12000, 4000), Some((0x8000, None, None))),
            aref("VIA1", 2, 2, &[(8500, 300), (9500, 300), (8500, 700)]),
            text(68, 5, "P0", (500, 500)),
            text(69, 5, "P0", (17500, 500)),
            text(69, 5, "Q0", (12500, 3500)),
            text(69, 5, "Q0", (21500, 3500)),
            boundary(64, 20, &square(0, -3000, 10000, -2000)),
        ],
    );
    let cells: [(&str, &[Vec<u8>]); 6] = [
        (bar_x.0, &bar_x.1),
        (bar_y.0, &bar_y.1),
        (via1.0, &via1.1),
        (run.0, &run.1),
        (crossing.0, &crossing.1),
        (top.0, &top.1),
    ];
    named(b"wires", &cells)
}

#[test]
fn the_fixture_is_the_one_the_script_writes() {
    assert_eq!(GDS, fixture());
    let library = Library::from_bytes(GDS).unwrap();
    assert_eq!(library.dbu_um(), DBU_UM);
    assert_eq!(
        library.cells().collect::<Vec<_>>(),
        ["BAR_X", "BAR_Y", "VIA1", "RUN", "CROSSING", "WIRES"]
    );
    assert_eq!(library.top().unwrap(), "WIRES");
}

#[test]
fn the_fixture_reads_to_the_model_by_hand() {
    let stackup = stackup();
    for (cell, hand) in [("WIRES", wires()), ("CROSSING", crossing())] {
        let read = read(cell);
        let nets = read.layout.resolve(&stackup).unwrap();
        let hand_nets = hand.resolve(&stackup).unwrap();
        assert_eq!(nets, hand_nets, "{cell}");
        let names: Vec<&str> = nets.nets().iter().map(|net| net.name.as_str()).collect();
        let pins: Vec<(&str, Vec<String>)> = nets
            .nets()
            .iter()
            .map(|net| {
                (
                    net.name.as_str(),
                    net.pins().map(|pin| pin.node_name()).collect(),
                )
            })
            .collect();
        let cuts: Vec<(&str, usize)> = nets
            .nets()
            .iter()
            .map(|net| (net.name.as_str(), net.cuts.len()))
            .collect();
        if cell == "WIRES" {
            assert_eq!(names, ["AX0", "AY0", "P0", "Q0"]);
            assert_eq!(cuts, [("AX0", 0), ("AY0", 0), ("P0", 4), ("Q0", 0)]);
            let text = |pins: &[&str]| pins.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>();
            assert_eq!(
                pins,
                [
                    ("AX0", text(&["AX0", "U1:AX9"])),
                    ("AY0", text(&["AY0", "U1:AY9"])),
                    ("P0", text(&["P0", "U2:P9"])),
                    ("Q0", text(&["Q0", "U2:Q9"])),
                ]
            );
            assert_eq!(
                read.warnings,
                vec![Warning::UnmappedLayer {
                    gds_layer: 64,
                    gds_datatype: 20,
                    polygons: 1,
                    texts: 0
                }]
            );
        } else {
            assert_eq!(names, ["AX0", "AY0"]);
            assert!(read.warnings.is_empty());
            let text = |pins: &[&str]| pins.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>();
            assert_eq!(
                pins,
                [
                    ("AX0", text(&["AX0", "U1:AX9"])),
                    ("AY0", text(&["AY0", "U1:AY9"]))
                ]
            );
        }
        assert_eq!(
            pins.iter().map(|(name, _)| *name).collect::<Vec<_>>(),
            names
        );
        for (name, pins) in pins {
            assert_eq!(pins.len(), 2, "{name}");
            assert_eq!(pins[0], name, "the port is named as its net");
            assert!(pins[0] < pins[1]);
        }
    }
}

#[test]
fn oasis_conversion_matches_the_resolved_gds_cells_and_all_three_outputs() {
    let library = pex::oasis::Library::from_bytes(include_bytes!("fixtures/wires.oas")).unwrap();
    let stackup = stackup();
    for cell in ["WIRES", "CROSSING"] {
        let gds = read(cell);
        let oasis = library.read(&stackup, &map(cell)).unwrap();
        assert_eq!(oasis.warnings, gds.warnings);
        assert_eq!(
            oasis.layout.resolve(&stackup).unwrap(),
            gds.layout.resolve(&stackup).unwrap()
        );
        assert_eq!(
            bytes(&extract(&oasis.layout, &stackup, &options())),
            bytes(&extract(&gds.layout, &stackup, &options()))
        );
    }
}

#[test]
fn the_pipeline_gives_the_same_bytes_from_the_stream_as_from_the_model() {
    let stackup = stackup();
    let options = options();
    let from_stream = bytes(&extract(&read("WIRES").layout, &stackup, &options));
    let from_model = bytes(&extract(&wires(), &stackup, &options));
    assert_eq!(from_stream, from_model);
    // Read again: the same layout, and the same bytes.
    let again = Library::from_bytes(GDS)
        .unwrap()
        .read(&stackup, &map("WIRES"))
        .unwrap();
    assert_eq!(again, read("WIRES"));
    assert_eq!(
        bytes(&extract(&again.layout, &stackup, &options)),
        from_model
    );
    // The network holds the invariants of an RC network.
    let extraction = extract(&again.layout, &stackup, &options);
    check_invariants(&extraction.network, 1e-9, 1e-9);
    assert_eq!(extraction.summary.warnings, Vec::new());
    assert_eq!(extraction.summary.net_count, 4);
    assert_eq!(extraction.summary.port_count, 8);
    // The SPEF writes the ports of the texts as the connections.
    let spef = extraction.spef().unwrap();
    assert_eq!(
        spef.lines()
            .filter(|line| line.starts_with("*D_NET "))
            .count(),
        4
    );
    assert_eq!(
        spef.lines()
            .filter(|line| line.starts_with("*CONN"))
            .count(),
        4
    );
    assert_eq!(
        spef.lines().filter(|line| line.starts_with("*P ")).count(),
        4
    );
    assert_eq!(
        spef.lines().filter(|line| line.starts_with("*I ")).count(),
        4
    );
    assert!(spef.contains("*I U1:AX9 O\n"), "{spef}");
    // The net P0 crosses the layers through the four cuts: its
    // resistance is finite between its port on M1 and the pin of U2 on M2.
    let p = extraction
        .summary
        .nets
        .iter()
        .find(|net| net.name == "P0")
        .unwrap();
    assert_eq!(p.pins, ["P0", "U2:P9"]);
    let ohm = p.resistance_ohm[0].ohm;
    assert!(ohm.is_finite() && ohm > 0.0, "{ohm}");
    eprintln!("P: {ohm} ohm between P0 and P1 through four cuts");
}

#[test]
fn windows_and_patches_are_options_of_the_map() {
    let stackup = stackup();
    // A window around the second run alone keeps it whole, with its two
    // texts, and nothing of the other cells; the pins of the map are the
    // caller's and stay.
    let window = LayerMap {
        window_um: Some([11.0, 2.5, 23.0, 4.5]),
        ..map("WIRES")
    };
    let read = Library::from_bytes(GDS)
        .unwrap()
        .read(&stackup, &window)
        .unwrap();
    assert_eq!(
        read.layout.shapes,
        vec![shape("M2", "Q0", rect(12000, 3000, 22000, 4000))]
    );
    assert!(read.layout.cuts.is_empty());
    let mut bound: Vec<String> = read.layout.pins.iter().map(|pin| pin.node_name()).collect();
    bound.sort_unstable();
    assert_eq!(
        bound,
        ["Q0", "U2:Q9"],
        "a text or a pin outside the window binds nothing"
    );
    assert!(
        read.warnings.is_empty(),
        "the boundary on 64/20 is outside the window"
    );
    // A window that cuts the box of P0 and the run it joins keeps both
    // whole; no text and no pin of the map is inside it, so no net is
    // named and no port bound.
    let window = LayerMap {
        window_um: Some([9.0, -0.5, 11.0, 1.5]),
        ..map("WIRES")
    };
    let read = Library::from_bytes(GDS)
        .unwrap()
        .read(&stackup, &window)
        .unwrap();
    let mut outlines: Vec<(&str, Vec<Point>)> = read
        .layout
        .shapes
        .iter()
        .map(|s| (s.layer.as_str(), s.outline.clone()))
        .collect();
    outlines.sort_by_key(|(layer, outline)| {
        (
            *layer,
            outline.iter().map(|p| (p.x, p.y)).collect::<Vec<_>>(),
        )
    });
    assert_eq!(
        outlines,
        [
            ("M1", rect(0, 0, 10000, 1000)),
            ("M2", rect(8000, 0, 18000, 1000)),
        ]
    );
    assert!(read.layout.shapes.iter().all(|s| s.net.is_none()));
    // The two cuts at x = 8.5 um are outside the window.
    assert_eq!(read.layout.cuts.len(), 2);
    assert!(read.layout.pins.is_empty());
    // A patch of half a micrometre, and the pins the caller supplies.
    let instance = LayerMap {
        pin_patch_um: Some(0.5),
        ..map("WIRES")
    };
    let read = Library::from_bytes(GDS)
        .unwrap()
        .read(&stackup, &instance)
        .unwrap();
    assert_eq!(read.layout.pins.len(), 8);
    assert_eq!(read.layout.pins[0].node_name(), "U1:AX9");
    let q0 = read
        .layout
        .pins
        .iter()
        .find(|pin| pin.name == "Q0")
        .unwrap();
    assert_eq!(
        (q0.min, q0.max),
        (Point::new(12250, 3250), Point::new(12750, 3750))
    );
}

fn names(pins: &[Pin]) -> Vec<&str> {
    pins.iter().map(|pin| pin.name.as_str()).collect()
}

#[test]
fn the_layer_map_loads_from_json_and_toml() {
    let json = LayerMap::from_json(
        r#"{ "cell": "TOP", "window_um": [0.0, 0.0, 20.0, 20.0], "pin_patch_um": 1.0,
             "expansion_limit": 4096,
             "vias": [ { "via": 0, "gds_layer": 67, "gds_datatype": 44 } ],
             "labels": [ { "gds_layer": 68, "gds_datatype": 5, "direction": "input" },
                         { "gds_layer": 69, "gds_datatype": 5 } ],
             "fill": [ { "gds_layer": 68, "gds_datatype": 21, "layer": "M1" } ],
             "pins": [ { "name": "A", "kind": "instance", "path": ["U1"], "direction": "input",
                         "layer": "M2", "min": [0, 0], "max": [1000, 1000] },
                       { "name": "in", "kind": "port", "direction": "output", "layer": "M1",
                         "min": { "x": 0, "y": 0 }, "max": { "x": 1000, "y": 1000 } } ] }"#,
    )
    .unwrap();
    let toml = LayerMap::from_toml(
        r#"cell = "TOP"
window_um = [0.0, 0.0, 20.0, 20.0]
pin_patch_um = 1.0
expansion_limit = 4096
vias = [ { via = 0, gds_layer = 67, gds_datatype = 44 } ]
[[labels]]
gds_layer = 68
gds_datatype = 5
direction = "input"
[[labels]]
gds_layer = 69
gds_datatype = 5
[[fill]]
gds_layer = 68
gds_datatype = 21
layer = "M1"
[[pins]]
name = "A"
kind = "instance"
path = ["U1"]
direction = "input"
layer = "M2"
min = [0, 0]
max = [1000, 1000]
[[pins]]
name = "in"
kind = "port"
direction = "output"
layer = "M1"
min = { x = 0, y = 0 }
max = { x = 1000, y = 1000 }
"#,
    )
    .unwrap();
    assert_eq!(json, toml);
    assert_eq!(
        json.labels,
        vec![
            LabelMap {
                gds_layer: 68,
                gds_datatype: 5,
                direction: Direction::Input
            },
            LabelMap {
                gds_layer: 69,
                gds_datatype: 5,
                direction: Direction::InOut
            },
        ]
    );
    assert_eq!(
        json.vias,
        vec![ViaMap {
            via: 0,
            gds_layer: 67,
            gds_datatype: 44
        }]
    );
    assert_eq!(json.pins[0].node_name(), "U1:A");
    assert_eq!(json.pins[1].direction, Direction::Output);
    assert_eq!(
        json.fill,
        vec![FillMap {
            layer: "M1".into(),
            gds_layer: 68,
            gds_datatype: 21
        }]
    );
    assert_eq!(json.cell.as_deref(), Some("TOP"));
    assert_eq!(json.window_um, Some([0.0, 0.0, 20.0, 20.0]));
    assert_eq!(json.expansion_limit, Some(4096));
    // An empty document is a default map.
    assert_eq!(LayerMap::from_json("{}").unwrap(), LayerMap::default());
    assert_eq!(LayerMap::from_toml("").unwrap(), LayerMap::default());
    assert!(LayerMap::from_json("{ \"vias\": [ { \"via\": \"0\" } ] }").is_err());
}

// The fill fixture.

/// The stream the fixture script writes with `--fixture fill`, from the
/// writer of this file.
fn fill_fixture() -> Vec<u8> {
    use gds::*;
    let square = |x0: i32, y0: i32, x1: i32, y1: i32| square(x0, y0, x1, y1);
    let wire_a = (
        "WIRE_A",
        vec![
            boundary(68, 20, &square(0, 0, 10000, 500)),
            text(68, 5, "A", (500, 250)),
            text(68, 5, "A", (9500, 250)),
        ],
    );
    let wire_b = (
        "WIRE_B",
        vec![
            boundary(68, 20, &square(0, 2000, 10000, 2500)),
            text(68, 5, "B", (500, 2250)),
            text(68, 5, "B", (9500, 2250)),
        ],
    );
    let piece = ("SQUARE", vec![r#box(68, 21, &square(0, 0, 1000, 1000))]);
    let top = (
        "FILL",
        vec![
            sref("WIRE_A", (0, 0), None),
            sref("WIRE_B", (0, 0), None),
            aref("SQUARE", 5, 1, &[(1000, 750), (11000, 750), (1000, 750)]),
            boundary(64, 20, &square(0, -3000, 10000, -2000)),
        ],
    );
    let cells: [(&str, &[Vec<u8>]); 4] = [
        (wire_a.0, &wire_a.1),
        (wire_b.0, &wire_b.1),
        (piece.0, &piece.1),
        (top.0, &top.1),
    ];
    named(b"fill", &cells)
}

#[test]
fn the_fill_fixture_is_the_one_the_script_writes() {
    assert_eq!(FILL_GDS, fill_fixture());
    let library = Library::from_bytes(FILL_GDS).unwrap();
    assert_eq!(library.dbu_um(), DBU_UM);
    assert_eq!(
        library.cells().collect::<Vec<_>>(),
        ["WIRE_A", "WIRE_B", "SQUARE", "FILL"]
    );
    assert_eq!(library.top().unwrap(), "FILL");
}

/// The fill map of the fixture, as the command reads it.
fn fill_map() -> LayerMap {
    LayerMap::from_json(FILL_MAP).unwrap()
}

#[test]
fn fill_on_its_own_datatype_is_read_as_floating_metal() {
    let read = Library::from_bytes(FILL_GDS)
        .unwrap()
        .read(&stackup(), &fill_map())
        .unwrap();
    // The boundary on 64/20 maps to nothing; the fill is taken.
    assert_eq!(
        read.warnings,
        vec![Warning::UnmappedLayer {
            gds_layer: 64,
            gds_datatype: 20,
            polygons: 1,
            texts: 0
        }]
    );
    let layout = &read.layout;
    let square = |x0: i64, y0: i64| {
        vec![
            Point::new(x0, y0),
            Point::new(x0 + 1000, y0),
            Point::new(x0 + 1000, y0 + 1000),
            Point::new(x0, y0 + 1000),
        ]
    };
    let wire = |name: &str, outline: Vec<Point>| Shape {
        layer: "M1".into(),
        net: Some(name.into()),
        floating: false,
        outline,
        holes: Vec::new(),
    };
    let fill = |k: i64| {
        let mut outline = square(0, 0);
        for point in &mut outline {
            point.x += 1000 + 2000 * k;
            point.y += 750;
        }
        Shape {
            layer: "M1".into(),
            net: None,
            floating: true,
            outline,
            holes: Vec::new(),
        }
    };
    // The wires, 10 by 0.5 µm, the fill squares of 1 µm in the array.
    let mut a = square(0, 0);
    a[2] = Point::new(10_000, 500);
    a[1] = Point::new(10_000, 0);
    a[3] = Point::new(0, 500);
    let mut b = square(0, 2000);
    b[1] = Point::new(10_000, 2000);
    b[2] = Point::new(10_000, 2500);
    b[3] = Point::new(0, 2500);
    let expected: Vec<Shape> = vec![wire("A", a), wire("B", b)]
        .into_iter()
        .chain((0..5).map(fill))
        .collect();
    assert_eq!(layout.shapes, expected);
    let pins: Vec<String> = layout.pins.iter().map(Pin::node_name).collect();
    // The pins of the map first, then the ports the first text of a name
    // binds: the second terminal of each wire is the caller's to give.
    assert_eq!(pins, ["U1:A9", "U1:B9", "A", "B"]);
    // The fill is five derived nets that float: no network, no warning,
    // counted in the summary, in no file.
    let stackup = stackup();
    let nets = layout.resolve(&stackup).unwrap();
    let names: Vec<&str> = nets.nets().iter().map(|net| net.name.as_str()).collect();
    assert_eq!(names, ["A", "B", "net0", "net1", "net2", "net3", "net4"]);
    let floating: Vec<&str> = nets
        .nets()
        .iter()
        .filter(|net| net.floating)
        .map(|net| net.name.as_str())
        .collect();
    assert_eq!(floating, ["net0", "net1", "net2", "net3", "net4"]);
    assert!(nets.nets()[0].given && !nets.nets()[0].floating);
    let mut options = options();
    options.surface = pex::capacitance::SurfaceConvention::ThinSheet;
    let extraction = extract(layout, &stackup, &options);
    let summary = &extraction.summary;
    assert_eq!(summary.floating.conductors, 5);
    assert_eq!(summary.net_count, 2);
    assert_eq!(summary.port_count, 4);
    assert!(summary.warnings.is_empty(), "{:?}", summary.warnings);
    let [spef, spice, json] = bytes(&extraction);
    assert_eq!(
        spef.lines()
            .filter(|line| line.starts_with("*D_NET "))
            .count(),
        2
    );
    for text in [&spef, &spice, &json] {
        assert!(!text.contains("net0") && !text.contains("net4"), "{text}");
    }
    assert!(json.contains("\"floating\""), "{json}");
    // The same from a TOML map.
    let toml =
        LayerMap::from_toml("fill = [ { gds_layer = 68, gds_datatype = 21, layer = \"M1\" } ]")
            .unwrap();
    let other = Library::from_bytes(FILL_GDS)
        .unwrap()
        .read(&stackup, &toml)
        .unwrap();
    // No label layer there, so the wires are unnamed; the fill is taken.
    assert_eq!(
        other
            .layout
            .shapes
            .iter()
            .map(|shape| (shape.floating, shape.outline.clone()))
            .collect::<Vec<_>>(),
        read.layout
            .shapes
            .iter()
            .map(|shape| (shape.floating, shape.outline.clone()))
            .collect::<Vec<_>>()
    );
    assert_eq!(other.warnings[0], read.warnings[0]);
    assert_eq!(other.warnings.len(), 2);
    assert!(other.layout.pins.is_empty());
    // Without the fill layer the squares are an unmapped pair.
    let unmapped = Library::from_bytes(FILL_GDS)
        .unwrap()
        .read(&stackup, &LayerMap::default())
        .unwrap();
    assert_eq!(unmapped.layout.shapes.len(), 2);
    assert_eq!(
        unmapped.warnings,
        vec![
            Warning::UnmappedLayer {
                gds_layer: 64,
                gds_datatype: 20,
                polygons: 1,
                texts: 0
            },
            Warning::UnmappedLayer {
                gds_layer: 68,
                gds_datatype: 5,
                polygons: 0,
                texts: 4
            },
            Warning::UnmappedLayer {
                gds_layer: 68,
                gds_datatype: 21,
                polygons: 5,
                texts: 0
            },
        ]
    );
}

#[test]
fn a_text_over_fill_names_it_and_it_floats_no_more() {
    use gds::*;
    // A text over a fill square of the layer the square lies on: the
    // square joins the net the text names and binds its port there, so
    // it is a net of one pin, not floating metal.
    let square = |x0: i32, y0: i32, x1: i32, y1: i32| square(x0, y0, x1, y1);
    let cells: [(&str, &[Vec<u8>]); 2] = [
        ("SQUARE", &[r#box(68, 21, &square(0, 0, 1000, 1000))]),
        (
            "TOP",
            &[
                aref("SQUARE", 2, 1, &[(1000, 1000), (5000, 1000), (1000, 1000)]),
                text(68, 5, "A", (1500, 1500)),
            ],
        ),
    ];
    let stream = named(b"named", &cells);
    let mut map = fill_map();
    map.pins.clear();
    let stackup = stackup();
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    let nets = read.layout.resolve(&stackup).unwrap();
    assert_eq!(nets.nets().len(), 2);
    let named = nets.net("A").unwrap();
    assert!(named.given && !named.floating);
    assert_eq!(named.pins().count(), 1);
    assert_eq!(nets.nets()[1].name, "net0");
    assert!(nets.nets()[1].floating);
    assert!(!nets.nets()[1].given);
    let extraction = extract(&read.layout, &stackup, &options());
    assert_eq!(extraction.summary.floating.conductors, 1);
    // The named net has one pin, so it is extracted.
    assert_eq!(extraction.summary.net_count, 1);
    assert_eq!(extraction.summary.nets[0].name, "A");
    assert!(extraction.summary.warnings.is_empty());
}

#[test]
fn a_text_names_fill_on_a_gds_layer_that_no_conductor_is_drawn_on() {
    use gds::*;
    // Fill of M1 on GDS layer 80, which the stackup draws nothing on, and
    // a text of a label layer of that number over it.
    let outline = square(0, 0, 1000, 1000);
    let stream = named(
        b"apart",
        &[(
            "TOP",
            &[r#box(80, 21, &outline), text(80, 5, "SENSE", (500, 500))],
        )],
    );
    let library = Library::from_bytes(&stream).unwrap();
    let fill = |layer: &str, gds_datatype: u32| FillMap {
        gds_layer: 80,
        gds_datatype,
        layer: layer.to_owned(),
    };
    let mut map = fill_map();
    map.pins.clear();
    map.labels[0].gds_layer = 80;
    let stackup = stackup();
    // One fill pair, or two of the same conductor layer.
    for fills in [vec![fill("M1", 21)], vec![fill("M1", 21), fill("M1", 22)]] {
        map.fill = fills;
        let read = library.read(&stackup, &map).unwrap();
        assert!(read.warnings.is_empty(), "{:?}", read.warnings);
        let nets = read.layout.resolve(&stackup).unwrap();
        assert_eq!(nets.nets().len(), 1);
        let named = nets.net("SENSE").unwrap();
        assert!(named.given && !named.floating);
        assert_eq!(named.pins().count(), 1);
    }
    // Fill of two conductor layers on one GDS layer: the text names two.
    map.fill = vec![fill("M1", 21), fill("M2", 22)];
    assert_eq!(
        library.read(&stackup, &map).unwrap_err(),
        Error::AmbiguousLabelLayer { gds_layer: 80 }
    );
}

#[test]
fn a_fill_layer_that_cannot_be_read_is_refused_by_name() {
    use gds::*;
    let stream = named(
        b"fill",
        &[("TOP", &[boundary(68, 21, &square(0, 0, 10, 10))])],
    );
    let fill = |layer: &str, gds_layer: u32, gds_datatype: u32| FillMap {
        layer: layer.into(),
        gds_layer,
        gds_datatype,
    };
    let mut map = LayerMap::default();
    map.fill.push(fill("M3", 68, 21));
    refused(
        &stream,
        &map,
        Error::UnknownFillLayer {
            fill: 0,
            layer: "M3".into(),
        },
        "fill layer 0 of the layer map names conductor layer `M3`, which the stackup does not \
         hold",
    );
    map.fill = vec![fill("M1", 68, 21), fill("M2", 68, 21)];
    refused(
        &stream,
        &map,
        Error::DuplicateFillLayer {
            gds_layer: 68,
            gds_datatype: 21,
        },
        "two fill layers of the map share GDS layer/datatype 68/21",
    );
    map.fill = vec![fill("M1", 68, 20)];
    refused(
        &stream,
        &map,
        Error::FillOverConductor {
            gds_layer: 68,
            gds_datatype: 20,
            conductor: "M1".into(),
        },
        "a fill layer of the layer map shares GDS layer/datatype 68/20 with conductor `M1`",
    );
    map.fill = vec![fill("M1", 67, 44)];
    map.vias.push(ViaMap {
        via: 0,
        gds_layer: 67,
        gds_datatype: 44,
    });
    refused(
        &stream,
        &map,
        Error::FillOverVia {
            gds_layer: 67,
            gds_datatype: 44,
        },
        "a fill layer of the layer map shares GDS layer/datatype 67/44 with a via of the map",
    );
    // A pin of the map over floating metal is refused when the layout
    // is resolved, by name.
    map.fill = vec![fill("M1", 68, 21)];
    map.vias.clear();
    map.pins.push(Pin {
        name: "P".into(),
        kind: PinKind::Port,
        direction: Direction::InOut,
        layer: "M1".into(),
        min: Point::new(2, 2),
        max: Point::new(8, 8),
    });
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup(), &map)
        .unwrap();
    assert_eq!(
        read.layout.resolve(&stackup()),
        Err(pex::layout::Error::PinOnFloating { pin: 0 })
    );
    assert_eq!(
        pex::layout::Error::PinOnFloating { pin: 0 }.to_string(),
        "pin 0 lies on floating metal, which no net holds and no node names: unmark the metal \
         or move the pin"
    );
}

// The geode-fem reference.

#[derive(Deserialize)]
struct Fixture {
    cases: Vec<Case>,
}

#[derive(Deserialize, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "lowercase")]
enum Walls {
    Grounded,
    Natural,
}

#[derive(Deserialize)]
struct Case {
    name: String,
    runs: Vec<Run>,
}

#[derive(Deserialize)]
struct Run {
    #[serde(rename = "box")]
    box_: String,
    walls: Walls,
    mesh: String,
    terminals: Vec<String>,
    c_farad: Vec<Vec<f64>>,
}

impl Case {
    fn run(&self, box_: &str, walls: Walls, mesh: &str) -> &Run {
        self.runs
            .iter()
            .find(|run| run.box_ == box_ && run.walls == walls && run.mesh == mesh)
            .unwrap()
    }
}

/// The value a series of three meshes converges to, and its observed
/// order, as `pex/tests/geode_fem.rs` takes it.
fn extrapolated(series: [f64; 3]) -> (f64, f64) {
    let (first, last) = (series[0] - series[1], series[1] - series[2]);
    if last == 0.0 {
        return (series[2], f64::INFINITY);
    }
    let ratio = first / last;
    (series[2] - last / (ratio - 1.0), ratio.log2())
}

/// The reference of the crossing case: the middle of the bracket of the
/// far box, each side extrapolated in the mesh size, and its error, the
/// mesh error and half the bracket.
fn crossing_reference() -> Vec<Vec<(f64, f64)>> {
    let fixture: Fixture = serde_json::from_str(include_str!("fixtures/geode-fem.json")).unwrap();
    let case = fixture
        .cases
        .iter()
        .find(|case| case.name == "crossing")
        .unwrap();
    let far = |i: usize, j: usize, walls: Walls| {
        [
            case.run("far", walls, "coarse").c_farad[i][j],
            case.run("far", walls, "medium").c_farad[i][j],
            case.run("far", walls, "fine").c_farad[i][j],
        ]
    };
    let n = case.runs[0].terminals.len();
    let mut entries = vec![vec![(0.0, 0.0); n]; n];
    for (i, row) in entries.iter_mut().enumerate() {
        for (j, entry) in row.iter_mut().enumerate() {
            let (grounded, order_g) = extrapolated(far(i, j, Walls::Grounded));
            let (natural, order_n) = extrapolated(far(i, j, Walls::Natural));
            assert!(
                order_g.min(order_n) >= 1.0,
                "the series of C[{i}][{j}] converges"
            );
            let fine = case.run("far", Walls::Grounded, "fine").c_farad[i][j];
            let natural_fine = case.run("far", Walls::Natural, "fine").c_farad[i][j];
            *entry = (
                0.5 * (grounded + natural),
                (far(i, j, Walls::Grounded)[1] - far(i, j, Walls::Grounded)[2])
                    .abs()
                    .max((far(i, j, Walls::Natural)[1] - far(i, j, Walls::Natural)[2]).abs())
                    + 0.5 * (fine - natural_fine).abs(),
            );
        }
    }
    entries
}

/// The Maxwell matrix of the crossing cell read from the stream and
/// taken through the pipeline, at a grading of the panels: the summary
/// gives the capacitance of each net to ground and its coupling to the
/// other, and the matrix is their sum on the diagonal, less the
/// coupling, and the negated coupling off it, as `pex::rc` joins the
/// panel charges: the ground capacitance is the row of the matrix, the
/// diagonal less its couplings.
fn crossing_capacitances(stackup: &Stackup, grading: u32) -> Vec<Vec<f64>> {
    let mut options = options();
    options.panels.max_edge_um = 0.5;
    options.panels.edge_grading = grading;
    options.sheets.max_cell = 2000.0;
    let extraction = extract(&read("CROSSING").layout, stackup, &options);
    let net = |name: &str| {
        extraction
            .summary
            .nets
            .iter()
            .find(|net| net.name == name)
            .unwrap()
    };
    let (ax, ay) = (net("AX0"), net("AY0"));
    let coupling = ax.coupling_capacitance_f["AY0"];
    assert!((coupling - ay.coupling_capacitance_f["AX0"]).abs() <= 1e-9 * coupling);
    vec![
        vec![ax.ground_capacitance_f + coupling, -coupling],
        vec![-coupling, ay.ground_capacitance_f + coupling],
    ]
}

/// Holds every entry of `pex` to `reference` within `panel` and the
/// reference's own error, and prints the table.
fn assert_agrees(
    pex: &[Vec<f64>],
    panel: &[Vec<f64>],
    reference: &[Vec<(f64, f64)>],
    what: &str,
) -> bool {
    let terms = ["AX0", "AY0"];
    let mut agrees = true;
    for i in 0..2 {
        for j in 0..2 {
            let (value, error) = reference[i][j];
            let difference = (pex[i][j] - value).abs();
            let bound = panel[i][j] + error;
            let fails = difference > bound;
            eprintln!(
                "{what} C[{i}][{j}] ({}, {}): pex {:.6} fF, geode {:.6} fF, {:+.3} %, bound {:.3} % {}",
                terms[i],
                terms[j],
                pex[i][j] * 1e15,
                value * 1e15,
                100.0 * (pex[i][j] - value) / value.abs(),
                100.0 * bound / value.abs(),
                if fails { "FAILS" } else { "holds" }
            );
            agrees &= !fails;
        }
    }
    agrees
}

#[test]
fn the_crossing_wires_read_from_a_stream_agree_with_geode_fem() {
    let reference = crossing_reference();
    let fine = crossing_capacitances(&stackup(), 3);
    let before = crossing_capacitances(&stackup(), 2);
    let panel: Vec<Vec<f64>> = fine
        .iter()
        .zip(&before)
        .map(|(f, b)| {
            f.iter()
                .zip(b)
                .map(|(f, b)| PANEL_SAFETY * (f - b).abs())
                .collect()
        })
        .collect();
    assert!(
        assert_agrees(&fine, &panel, &reference, "crossing"),
        "the crossing wires disagree"
    );
    // The invariants hold on the network the stream gives.
    let mut options = options();
    options.panels.max_edge_um = 0.5;
    options.panels.edge_grading = 3;
    let extraction = extract(&read("CROSSING").layout, &stackup(), &options);
    check_invariants(&extraction.network, 1e-9, 1e-9);
    // Negative control: the heights of the two layers exchanged move a
    // self and a coupling entry beyond their bounds.
    let swapped = crossing_capacitances(&exchanged(), 3);
    let before = crossing_capacitances(&exchanged(), 2);
    let panel: Vec<Vec<f64>> = swapped
        .iter()
        .zip(&before)
        .map(|(f, b)| {
            f.iter()
                .zip(b)
                .map(|(f, b)| PANEL_SAFETY * (f - b).abs())
                .collect()
        })
        .collect();
    assert!(
        !assert_agrees(&swapped, &panel, &reference, "heights exchanged"),
        "the exchanged heights agree: the comparison refuses nothing"
    );
}

// ngspice.

/// The ports of a written subcircuit, in the order of its header.
fn ports(subckt: &str) -> Vec<String> {
    let header = subckt
        .lines()
        .find(|line| line.starts_with(".subckt "))
        .unwrap();
    header
        .split_whitespace()
        .skip(2)
        .map(str::to_owned)
        .collect()
}

fn deck(
    subckt: &str,
    ports: &[String],
    volts: &[f64],
    frequency: f64,
    raw: &std::path::Path,
) -> String {
    let mut deck = String::from("* pex::gds acceptance test\n");
    deck.push_str(subckt);
    for (p, (port, volt)) in ports.iter().zip(volts).enumerate() {
        deck.push_str(&format!("Vp{p} {port} 0 DC 0 AC {volt} 0\n"));
    }
    deck.push_str(&format!("XDUT {} dut\n", ports.join(" ")));
    deck.push_str(&format!(
        ".ac dec 10 {frequency} {}\n.control\nrun\nset filetype=ascii\nwrite {}",
        10.0 * frequency,
        raw.display()
    ));
    for p in 0..ports.len() {
        deck.push_str(&format!(" i(vp{p})"));
    }
    deck.push_str("\n.endc\n.end\n");
    deck
}

fn ngspice_currents(
    subckt: &str,
    ports: &[String],
    volts: &[f64],
    frequency: f64,
) -> Vec<[f64; 2]> {
    let text = ngspice_raw(|raw| deck(subckt, ports, volts, frequency, raw));
    let points = parse_raw(&text).points;
    points[0][1..].iter().map(|[re, im]| [-re, -im]).collect()
}

#[test]
fn ngspice_runs_the_subcircuit_written_from_the_stream() {
    if !ngspice_on_path() {
        eprintln!("skipped: ngspice is not on PATH");
        return;
    }
    let extraction = extract(&read("WIRES").layout, &stackup(), &options());
    let spice = extraction.spice("dut").unwrap();
    let ports = ports(&spice);
    assert_eq!(ports.len(), 8);
    let network = &extraction.network;
    let nodes: Vec<String> = network
        .nodes()
        .iter()
        .map(|node| node.name.clone())
        .collect();
    let spice_nodes = pex::spice::node_names(&nodes).unwrap();
    let indexes: Vec<usize> = ports
        .iter()
        .map(|port| {
            spice_nodes
                .iter()
                .position(|node| node == port)
                .expect("the port")
        })
        .collect();
    let g = schur(network, &indexes);
    let scale = g.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
    let mut worst = 0.0_f64;
    for (excited, column) in g.iter().enumerate() {
        let volts: Vec<f64> = (0..ports.len()).map(|p| f64::from(p == excited)).collect();
        let currents = ngspice_currents(&spice, &ports, &volts, 1.0);
        for (p, [re, im]) in currents.iter().enumerate() {
            worst = worst.max((re - column[p]).abs() / scale);
            assert!(
                (re - column[p]).abs() <= 1e-9 * scale,
                "port {p}, port {excited} at 1 V"
            );
            assert!(
                im.abs() <= 1e-9 * scale,
                "port {p}: {im} A at a low frequency"
            );
        }
    }
    eprintln!(
        "{} nodes: the port currents at 1 Hz are the direct-current matrix within {worst:e}",
        nodes.len()
    );
    let frequency = 1e6;
    let currents = ngspice_currents(&spice, &ports, &vec![1.0; ports.len()], frequency);
    let total: f64 = currents
        .iter()
        .map(|[_, im]| im / (std::f64::consts::TAU * frequency))
        .sum();
    let expected: f64 = capacitance(network).iter().flatten().sum();
    assert!(
        close(total, expected, 1e-9),
        "{total:e} F against {expected:e} F"
    );
    let summary: f64 = extraction
        .summary
        .nets
        .iter()
        .map(|n| n.ground_capacitance_f)
        .sum();
    assert!(close(total, summary, 1e-9));
}

/// The label layers of the fixture map alone.
fn labels_only() -> LayerMap {
    LayerMap {
        labels: LayerMap::from_json(MAP).unwrap().labels,
        ..LayerMap::default()
    }
}

// Faults.

fn refused(stream: &[u8], map: &LayerMap, expected: Error, text: &str) {
    let error = match Library::from_bytes(stream) {
        Err(error) => error,
        Ok(library) => match library.read(&stackup(), map) {
            Err(error) => error,
            Ok(_) => panic!("{text}: the stream was read"),
        },
    };
    assert_eq!(error, expected, "{text}");
    assert_eq!(error.to_string(), text, "{text}");
}

#[test]
fn a_malformed_stream_is_refused_by_name() {
    use gds::*;
    let map = LayerMap::default();
    // Nothing, and a file of text.
    refused(
        &[],
        &map,
        Error::UnexpectedEnd { expected: "HEADER" },
        "the stream ends where HEADER is due",
    );
    refused(
        b"{ \"dbu_um\": 0.001 }\n",
        &map,
        Error::NotGdsii { offset: 0 },
        "the stream is no GDSII library: no HEADER record at byte 0",
    );
    // A library without a cell, and one that ends before ENDLIB.
    refused(
        &library(&[]),
        &map,
        Error::NoCells,
        "the stream holds no cell",
    );
    let without_end = &GDS[..GDS.len() - 4];
    refused(
        without_end,
        &map,
        Error::UnexpectedEnd {
            expected: "a structure or ENDLIB",
        },
        "the stream ends where a structure or ENDLIB is due",
    );
    // Every truncation of the fixture is refused; the last one names
    // the ENDLIB record and what it needs.
    for cut in 0..GDS.len() {
        assert!(Library::from_bytes(&GDS[..cut]).is_err(), "cut at {cut}");
    }
    refused(
        &GDS[..GDS.len() - 1],
        &map,
        Error::Truncated {
            offset: GDS.len() - 4,
            needed: 4,
            available: 3,
        },
        "the record at byte 1246 needs 4 bytes and 3 remain: the stream is truncated",
    );
    // A record length below the header, odd, and past the end.
    let short = |length: u16, error: Error, text: &str| {
        let mut stream = Vec::new();
        stream.extend_from_slice(&length.to_be_bytes());
        stream.extend_from_slice(&[HEADER, INT2, 0x02, 0x58, 0, 4, 1, 0]);
        refused(&stream, &map, error, text);
    };
    short(
        0,
        Error::BadLength {
            offset: 0,
            length: 0,
        },
        "the record at byte 0 declares a length of 0 bytes, below its header or odd",
    );
    short(
        2,
        Error::BadLength {
            offset: 0,
            length: 2,
        },
        "the record at byte 0 declares a length of 2 bytes, below its header or odd",
    );
    short(
        5,
        Error::BadLength {
            offset: 0,
            length: 5,
        },
        "the record at byte 0 declares a length of 5 bytes, below its header or odd",
    );
    short(
        1000,
        Error::Truncated {
            offset: 0,
            needed: 1000,
            available: 10,
        },
        "the record at byte 0 needs 1000 bytes and 10 remain: the stream is truncated",
    );
    // An unknown record type, and an unknown data type: the BOUNDARY
    // record of the only cell, and the LAYER record after it.
    let first = library(&[("TOP", &[boundary(68, 20, &square(0, 0, 10, 10))])]);
    let at = first
        .windows(4)
        .position(|w| w == open(BOUNDARY).as_slice())
        .unwrap();
    let mut stream = first.clone();
    stream[at + 2] = 0x25;
    refused(
        &stream,
        &map,
        Error::UnknownRecordType {
            offset: at,
            record_type: 0x25,
        },
        &format!("the record at byte {at} is of unknown type 0x25"),
    );
    let mut stream = first;
    stream[at + open(BOUNDARY).len() + 3] = 0x07;
    let layer = at + open(BOUNDARY).len();
    refused(
        &stream,
        &map,
        Error::UnknownDataType {
            offset: layer,
            data_type: 0x07,
        },
        &format!("the record at byte {layer} is of unknown data type 0x07"),
    );
    // A record of the wrong data type, a bad body, and one out of place.
    // The offsets below: the only cell's first element follows the
    // library header, BGNSTR and its name, `TOP`.
    let first = library(&[("TOP", &[])]).len() - open(ENDLIB).len() - open(ENDSTR).len();
    assert_eq!(first, 98);
    let offset = first + open(BOUNDARY).len();
    let mut element = open(BOUNDARY);
    element.extend(int2(LAYER, &[68]));
    element[open(BOUNDARY).len() + 3] = ASCII;
    element.extend(int2(DATATYPE, &[20]));
    element.extend(xy(&square(0, 0, 10, 10), 1));
    element.extend(open(ENDEL));
    refused(
        &library(&[("TOP", &[element])]),
        &map,
        Error::WrongDataType {
            offset,
            record: "LAYER",
            data_type: "an ASCII string",
        },
        "the LAYER record at byte 102 holds an ASCII string, which the format does not take there",
    );
    let mut element = open(BOUNDARY);
    element.extend(int2(LAYER, &[68, 20, 0]));
    element.extend(int2(DATATYPE, &[20]));
    element.extend(xy(&square(0, 0, 10, 10), 1));
    element.extend(open(ENDEL));
    refused(
        &library(&[("TOP", &[element])]),
        &map,
        Error::BadBody {
            offset,
            record: "LAYER",
        },
        "the LAYER record at byte 102 holds a data the format does not take",
    );
    let mut element = open(BOUNDARY);
    element.extend(string(SNAME, b"OTHER"));
    element.extend(xy(&square(0, 0, 10, 10), 1));
    element.extend(open(ENDEL));
    refused(
        &library(&[("TOP", &[element])]),
        &map,
        Error::UnexpectedRecord {
            offset: first + open(BOUNDARY).len(),
            found: "SNAME",
            expected: "LAYER",
            context: "an element",
        },
        "the SNAME record at byte 102 is out of place in an element, where LAYER is due",
    );
    let mut element = open(BOUNDARY);
    element.extend(int2(LAYER, &[68]));
    element.extend(int2(DATATYPE, &[20]));
    element.extend(int4(XY, &[0, 0, 10, 0, 10]));
    element.extend(open(ENDEL));
    refused(
        &library(&[("TOP", &[element])]),
        &map,
        Error::BadBody {
            offset: offset + 12,
            record: "XY",
        },
        "the XY record at byte 114 holds a data the format does not take",
    );
    // A string that is not UTF-8.
    let mut stream = library(&[("TOP", &[])]);
    let start = first - string(STRNAME, b"TOP").len();
    stream[start + 4] = 0xFF;
    refused(
        &stream,
        &map,
        Error::InvalidString { offset: start },
        "the string record at byte 90 is not UTF-8 once its padding is stripped",
    );
    // A database unit of zero.
    let mut stream = library(&[]);
    let units =
        int2(HEADER, &[600]).len() + int2(BGNLIB, &[0; 12]).len() + string(LIBNAME, b"test").len();
    stream[units + 12..units + 20].copy_from_slice(&real(0.0));
    refused(
        &stream,
        &map,
        Error::Units { db_in_meters: 0.0 },
        "the database unit of the stream, 0 metres, is not finite and positive",
    );
}

#[test]
fn a_hierarchy_that_cannot_be_flattened_is_refused_by_name() {
    use gds::*;
    let bar = square(0, 0, 10, 10);
    let map = LayerMap::default();
    // Unknown cells: a reference, and the cell the map names.
    refused(
        &one(&[sref("NOPE", (0, 0), None)]),
        &map,
        Error::UnknownCell {
            name: "NOPE".to_owned(),
        },
        "no cell of the stream is named `NOPE`",
    );
    refused(
        &library(&[("TOP", &[])]),
        &LayerMap {
            cell: Some("NOPE".to_owned()),
            ..LayerMap::default()
        },
        Error::UnknownCell {
            name: "NOPE".to_owned(),
        },
        "no cell of the stream is named `NOPE`",
    );
    // A cell named twice.
    refused(
        &library(&[("A", &[]), ("A", &[])]),
        &map,
        Error::DuplicateCell {
            name: "A".to_owned(),
        },
        "two cells are named `A`",
    );
    // No top: two cells in a ring. A cycle under a top. Two tops.
    refused(
        &library(&[
            ("A", &[sref("B", (0, 0), None)]),
            ("B", &[sref("A", (0, 0), None)]),
        ]),
        &map,
        Error::NoTop,
        "every cell of the stream is referenced by another: none is the top cell",
    );
    refused(
        &library(&[
            ("TOP", &[sref("A", (0, 0), None)]),
            ("A", &[sref("B", (0, 0), None)]),
            ("B", &[sref("A", (0, 0), None)]),
        ]),
        &map,
        Error::CyclicHierarchy {
            cell: "A".to_owned(),
        },
        "cell `A` is referenced in its own tree",
    );
    refused(
        &library(&[("B", &[]), ("A", &[])]),
        &map,
        Error::AmbiguousTop {
            candidates: vec!["B".to_owned(), "A".to_owned()],
        },
        "the cells `B`, `A` are referenced by none: name the cell to read",
    );
    // Transforms the grid cannot hold, on a reference to another cell.
    let place = |element: usize| pex::gds::Place {
        cell: "TOP".to_owned(),
        element,
    };
    let over =
        |reference: Vec<u8>| library(&[("TOP", &[reference]), ("LEAF", &[boundary(68, 20, &bar)])]);
    refused(
        &over(sref("LEAF", (0, 0), Some((0x0002, None, None)))),
        &map,
        Error::AbsoluteTransform { place: place(0) },
        "element 0 of cell `TOP` has an absolute magnification or angle, which places it in the frame of the top cell: not read",
    );
    refused(
        &over(sref("LEAF", (0, 0), Some((0x8000, Some(2.0), None)))),
        &map,
        Error::UnsupportedMagnification {
            place: place(0),
            magnification: 2.0,
        },
        "element 0 of cell `TOP` is magnified by 2: an outline off the database grid, not read",
    );
    refused(
        &over(sref("LEAF", (0, 0), Some((0, None, Some(45.0))))),
        &map,
        Error::UnsupportedAngle { place: place(0), angle: 45.0 },
        "element 0 of cell `TOP` is turned by 45 degrees: an outline off the database grid, not read",
    );
    // Arrays.
    refused(
        &over(aref("LEAF", 0, 1, &[(0, 0), (10, 0), (0, 10)])),
        &map,
        Error::BadArray { place: place(0) },
        "element 0 of cell `TOP` is an array with a count that is not positive",
    );
    refused(
        &over(aref("LEAF", 3, 1, &[(0, 0), (10, 0), (0, 10)])),
        &map,
        Error::OffGridArray { place: place(0) },
        "element 0 of cell `TOP` is an array whose spacing is not a whole number of database units",
    );
    refused(
        &library(&[
            (
                "TOP",
                &[aref("V", 100, 100, &[(0, 0), (9900, 0), (0, 9900)])],
            ),
            ("V", &[boundary(68, 20, &bar)]),
        ]),
        &LayerMap {
            expansion_limit: Some(50),
            ..LayerMap::default()
        },
        Error::ExpansionLimit { limit: 50 },
        "more than 50 elements and instances are placed: narrow the window or raise the limit",
    );
    // A coordinate beyond the limit: 513 references, each 2^31 - 1 out.
    let mut cells: Vec<(String, Vec<Vec<u8>>)> = Vec::new();
    for level in 0..513 {
        cells.push((
            format!("C{level}"),
            vec![sref(&format!("C{}", level + 1), (i32::MAX, 0), None)],
        ));
    }
    cells.push(("C513".to_owned(), vec![boundary(68, 20, &bar)]));
    let cells: Vec<(&str, &[Vec<u8>])> = cells
        .iter()
        .map(|(name, elements)| (name.as_str(), elements.as_slice()))
        .collect();
    let value = i128::from(i32::MAX) * 513;
    refused(
        &library(&cells),
        &map,
        Error::CoordinateOutOfRange { place: pex::gds::Place { cell: "C513".to_owned(), element: 0 }, value },
        "element 0 of cell `C513` reaches the coordinate 1101659110911, beyond the +/-2^40 limit once placed",
    );
}

#[test]
fn geometry_the_grid_cannot_hold_is_refused_by_name() {
    use gds::*;
    let map = LayerMap::default();
    let place = |element: usize| pex::gds::Place {
        cell: "TOP".to_owned(),
        element,
    };
    let cases: Vec<(Vec<u8>, Error, &str)> = vec![
        (
            one(&[boundary(68, 20, &[(0, 0), (10, 0), (10, 10), (0, 10), (1, 10)])]),
            Error::OpenBoundary { place: place(0), points: 5 },
            "element 0 of cell `TOP` is a boundary of 5 points whose last is not its first",
        ),
        (
            one(&[boundary(68, 20, &[(0, 0), (0, 0), (0, 0), (0, 0), (0, 0)])]),
            Error::DegenerateBoundary { place: place(0), points: 5 },
            "element 0 of cell `TOP` is a boundary of 5 points with fewer than three apart",
        ),
        (
            one(&[boundary(68, 20, &[(0, 0), (10, 10), (10, 0), (0, 10), (0, 0)])]),
            Error::InvalidPolygon { place: place(0), source: pex::resistance::RegionError::SelfIntersecting { first: 0, second: 2 } },
            "element 0 of cell `TOP` is no simple ring: ring edges 0 and 2 cross or touch",
        ),
        (
            one(&[r#box(68, 0, &[(0, 0), (10, 0), (10, 10), (5, 5), (0, 0)])]),
            Error::SkewedBox { place: place(0) },
            "element 0 of cell `TOP` is a box without five points tracing a closed rectangle",
        ),
        (
            one(&[path(68, Some(0), None, None, &[(0, 0), (100, 0)])]),
            Error::ZeroWidthPath { place: place(0) },
            "element 0 of cell `TOP` is a path of no width",
        ),
        (
            one(&[path(68, Some(0), Some(3), None, &[(0, 0), (100, 0)])]),
            Error::OddPathWidth { place: place(0), width: 3 },
            "element 0 of cell `TOP` is a path of width 3 database units, odd: its outline leaves the grid",
        ),
        (
            one(&[path(68, Some(0), Some(10), None, &[(0, 0)])]),
            Error::DegeneratePath { place: place(0) },
            "element 0 of cell `TOP` is a path of one point",
        ),
        (
            one(&[path(68, Some(4), Some(10), Some((-5, 0)), &[(0, 0), (100, 0)])]),
            Error::NegativePathExtension { place: place(0) },
            "element 0 of cell `TOP` is a path drawn with a negative extension",
        ),
        (
            one(&[path(68, Some(7), Some(10), None, &[(0, 0), (100, 0)])]),
            Error::UnknownPathType { place: place(0), pathtype: 7 },
            "element 0 of cell `TOP` is a path of type 7, which the format does not define",
        ),
    ];
    for (stream, error, text) in cases {
        refused(&stream, &map, error, text);
    }
}

#[test]
fn paths_and_boxes_become_polygons() {
    use gds::*;
    let stackup = stackup();
    let map = LayerMap::default();
    // A bent path makes one L-shaped polygon with flush ends.
    let stream = one(&[path(
        68,
        Some(0),
        Some(200),
        None,
        &[(0, 100), (1000, 100), (1000, 1000)],
    )]);
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(read.layout.shapes.len(), 1);
    assert_eq!(
        read.layout.shapes[0].outline,
        [
            Point::new(0, 0),
            Point::new(1100, 0),
            Point::new(1100, 1000),
            Point::new(900, 1000),
            Point::new(900, 200),
            Point::new(0, 200),
        ]
    );
    let nets = read.layout.resolve(&stackup).unwrap();
    assert_eq!(nets.nets().len(), 1);
    assert_eq!(
        nets.nets()[0].regions[0].region.outline,
        vec![
            Point::new(0, 0),
            Point::new(1100, 0),
            Point::new(1100, 1000),
            Point::new(900, 1000),
            Point::new(900, 200),
            Point::new(0, 200)
        ]
    );
    // Extended ends add half the width at each end. A custom extension
    // lengthens the outline. Negative widths use their magnitude and a
    // single extended point gives a square.
    let stream = one(&[path(
        68,
        Some(2),
        Some(200),
        None,
        &[(100, 100), (1000, 100)],
    )]);
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(
        read.layout
            .shapes
            .iter()
            .map(|s| s.outline.clone())
            .collect::<Vec<_>>(),
        [rect(0, 0, 1100, 200)]
    );
    let stream = one(&[path(
        68,
        Some(4),
        Some(200),
        Some((300, 0)),
        &[(100, 100), (1000, 100)],
    )]);
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(
        read.layout
            .shapes
            .iter()
            .map(|s| s.outline.clone())
            .collect::<Vec<_>>(),
        [rect(-200, 0, 1000, 200)]
    );
    let stream = one(&[path(
        68,
        Some(0),
        Some(-200),
        None,
        &[(0, 100), (1000, 100)],
    )]);
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(read.layout.shapes[0].outline, rect(0, 0, 1000, 200));
    let stream = one(&[path(68, Some(2), Some(200), None, &[(100, 100)])]);
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(read.layout.shapes[0].outline, rect(0, 0, 200, 200));
    // A box drawn clockwise, with a closing point, is the rectangle from
    // its lowest corner.
    let stream = one(&[r#box(
        68,
        20,
        &[(0, 1000), (0, 0), (1000, 0), (1000, 1000), (0, 1000)],
    )]);
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(read.layout.shapes[0].outline, rect(0, 0, 1000, 1000));
    // A boundary with its vertex repeated and several XY records.
    let mut element = open(BOUNDARY);
    element.extend(int2(LAYER, &[68]));
    element.extend(int2(DATATYPE, &[20]));
    element.extend(xy(&[(0, 0), (10, 0), (10, 10), (0, 10), (0, 0)], 2));
    element.extend(open(ENDEL));
    let read = Library::from_bytes(&one(&[element]))
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(read.layout.shapes[0].outline, rect(0, 0, 10, 10));
    let mut element = open(BOUNDARY);
    element.extend(int2(LAYER, &[68]));
    element.extend(int2(DATATYPE, &[20]));
    element.extend(xy(
        &[(0, 0), (0, 0), (10, 0), (10, 10), (0, 10), (0, 0), (0, 0)],
        1,
    ));
    element.extend(open(ENDEL));
    let read = Library::from_bytes(&one(&[element]))
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(read.layout.shapes[0].outline, rect(0, 0, 10, 10));
    // A turn and a reflection compose through two levels, exactly.
    let stream = library(&[
        (
            "TOP",
            &[
                sref("MID", (1000, 2000), Some((0, None, Some(90.0)))),
                sref("MID", (0, 0), Some((0x8000, None, None))),
            ],
        ),
        ("MID", &[sref("LEAF", (100, 300), None)]),
        ("LEAF", &[boundary(68, 20, &square(0, 0, 10, 20))]),
    ]);
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    // The corners of each placed leaf, whatever order the transform
    // leaves them in: turned, (x, y) -> (-y, x), then (1000, 2000), the
    // leaf is at x in 680..700 and y in 2100..2110; reflected about the
    // x axis, (x, y) -> (x, -y), at x in 100..110 and y in -320..-300.
    let mut corners: Vec<Vec<(i64, i64)>> = read
        .layout
        .shapes
        .iter()
        .map(|s| s.outline.iter().map(|p| (p.x, p.y)).collect())
        .collect();
    for outline in &mut corners {
        outline.sort_unstable();
    }
    corners.sort_unstable();
    let mut expected: Vec<Vec<(i64, i64)>> =
        vec![rect(100, -320, 110, -300), rect(680, 2100, 700, 2110)]
            .into_iter()
            .map(|outline| outline.iter().map(|p| (p.x, p.y)).collect())
            .collect();
    for outline in &mut expected {
        outline.sort_unstable();
    }
    expected.sort_unstable();
    assert_eq!(corners, expected);
    assert_eq!(read.layout.shapes.len(), 2);
}

#[test]
fn a_wire_at_45_degrees_on_a_biased_layer_runs_through_the_pipeline_to_spef() {
    use gds::*;
    // A wire 0.2 µm wide running east, then north-east, with flush ends,
    // named by a text that binds its port; the pin B of U1 is on its run.
    let stream = one(&[
        path(
            68,
            Some(0),
            Some(200),
            None,
            &[(0, 100), (1000, 100), (2000, 1100)],
        ),
        text(68, 5, "A", (100, 100)),
    ]);
    let map = LayerMap {
        pins: vec![instance(
            "B",
            "U1",
            Direction::Output,
            "M1",
            (700, 50),
            (800, 150),
        )],
        ..labels_only()
    };
    let etched = |bias: &str| {
        let text = STACKUP.replacen("etch_bias_um = 0.0", &format!("etch_bias_um = {bias}"), 1);
        let stackup = Stackup::from_toml(&text).unwrap();
        assert_eq!(
            stackup.conductors[0].etch_bias_um,
            bias.parse::<f64>().unwrap()
        );
        assert_eq!(stackup.conductors[1].etch_bias_um, 0.0);
        stackup
    };
    let biased = etched("0.02");
    let drawn = Library::from_bytes(&stream)
        .unwrap()
        .read(&biased, &map)
        .unwrap()
        .layout;
    assert_eq!(drawn.shapes.len(), 1);
    assert_eq!(
        drawn.shapes[0].outline,
        vec![
            Point::new(0, 0),
            Point::new(1042, 0),
            Point::new(2071, 1029),
            Point::new(1929, 1171),
            Point::new(958, 200),
            Point::new(0, 200),
        ]
    );
    // The same wire drawn at its etched size on a layer of no bias, M1
    // etched by 0.02 µm: the ends 20 out, each 45 degree edge 14 on each
    // axis, the corners where the moved edges cross. The pipeline gives
    // the same SPEF, SPICE and JSON from the stream as from that model.
    let mut model = drawn.clone();
    model.shapes[0].outline = vec![
        Point::new(-20, -20),
        Point::new(1050, -20),
        Point::new(2099, 1029),
        Point::new(1929, 1199),
        Point::new(950, 220),
        Point::new(-20, 220),
    ];
    let options = options();
    let from_stream = bytes(&extract(&drawn, &biased, &options));
    let from_model = bytes(&extract(&model, &stackup(), &options));
    assert_eq!(from_stream, from_model);
    let extraction = extract(&drawn, &biased, &options);
    check_invariants(&extraction.network, 1e-9, 1e-9);
    assert_eq!(extraction.summary.net_count, 1);
    let spef = &from_stream[0];
    assert_eq!(
        spef.lines()
            .filter(|line| line.starts_with("*D_NET "))
            .count(),
        1
    );
    assert!(
        spef.contains("*P A B\n") && spef.contains("*I U1:B O\n"),
        "{spef}"
    );
    // More metal than drawn: the wire resists less and holds more charge.
    // Etched the other way, more resistance and less charge.
    let figures = |extraction: &Extraction| {
        let net = &extraction.summary.nets[0];
        (net.resistance_ohm[0].ohm, net.ground_capacitance_f)
    };
    let ignored = figures(&extract(&drawn, &stackup(), &options));
    let shrunk = figures(&extract(&drawn, &etched("-0.02"), &options));
    let (r, c) = figures(&extraction);
    assert!(
        r < ignored.0 && ignored.0 < shrunk.0,
        "{r} {ignored:?} {shrunk:?}"
    );
    assert!(
        c > ignored.1 && ignored.1 > shrunk.1,
        "{c:e} {ignored:?} {shrunk:?}"
    );
}

#[test]
fn a_layer_map_that_cannot_be_read_is_refused_by_name() {
    use gds::*;
    let stream = one(&[
        boundary(67, 44, &square(0, 0, 200, 200)),
        text(68, 5, "A", (500, 500)),
        boundary(68, 20, &square(0, 0, 1000, 1000)),
    ]);
    let via = |via: usize, layer: u32, datatype: u32| ViaMap {
        via,
        gds_layer: layer,
        gds_datatype: datatype,
    };
    let with_vias = |vias: Vec<ViaMap>, stackup: &Stackup| {
        let map = LayerMap {
            vias,
            ..LayerMap::default()
        };
        Library::from_bytes(&stream)
            .unwrap()
            .read(stackup, &map)
            .err()
            .unwrap()
    };
    let place = |element: usize| pex::gds::Place {
        cell: "TOP".to_owned(),
        element,
    };
    assert_eq!(
        with_vias(vec![via(3, 67, 44)], &stackup()),
        Error::UnknownVia { via: 3 }
    );
    assert_eq!(
        Error::UnknownVia { via: 3 }.to_string(),
        "via 3 of the layer map is no via layer of the stackup"
    );
    assert_eq!(
        with_vias(vec![via(0, 67, 44), via(0, 67, 44)], &stackup()),
        Error::DuplicateViaLayer {
            gds_layer: 67,
            gds_datatype: 44
        }
    );
    assert_eq!(
        with_vias(vec![via(0, 68, 20)], &stackup()),
        Error::ViaOverConductor {
            gds_layer: 68,
            gds_datatype: 20,
            conductor: "M1".to_owned()
        }
    );
    // A cut whose extent is odd in a coordinate has no centre.
    let odd = one(&[boundary(67, 44, &square(-100, 0, 101, 200))]);
    assert_eq!(
        Library::from_bytes(&odd)
            .unwrap()
            .read(
                &stackup(),
                &LayerMap {
                    vias: vec![via(0, 67, 44)],
                    ..LayerMap::default()
                }
            )
            .err()
            .unwrap(),
        Error::HalfUnitCut { place: place(0) }
    );
    assert_eq!(Error::HalfUnitCut { place: place(0) }.to_string(), "element 0 of cell `TOP` is a cut whose centre is no database point: its extent is odd in a coordinate");
    // Label layers.
    let label = |layer: u32, datatype: u32| LabelMap {
        gds_layer: layer,
        gds_datatype: datatype,
        direction: Direction::InOut,
    };
    let with_labels = |labels: Vec<LabelMap>, stackup: &Stackup| {
        let map = LayerMap {
            labels,
            ..LayerMap::default()
        };
        Library::from_bytes(&stream)
            .unwrap()
            .read(stackup, &map)
            .err()
            .unwrap()
    };
    assert_eq!(
        with_labels(vec![label(68, 5), label(68, 5)], &stackup()),
        Error::DuplicateLabelLayer {
            gds_layer: 68,
            gds_datatype: 5
        }
    );
    let two_conductors = STACKUP
        .replace("[[vias]]", "[[conductors]]\nname = \"M1B\"\ngds_layer = 68\ngds_datatype = 44\nz_bottom_um = 0.5\nthickness_um = 0.5\nsheet_resistance_ohm_per_sq = 0.1\netch_bias_um = 0.0\n\n[[vias]]");
    let two = Stackup::from_toml(&two_conductors).unwrap();
    assert_eq!(two.conductors.len(), 3);
    assert_eq!(
        with_labels(vec![label(68, 5)], &two),
        Error::AmbiguousLabelLayer { gds_layer: 68 }
    );
    // The patch and the window, on a stream with a port to bind.
    let stream = one(&[
        boundary(68, 20, &square(0, 0, 1000, 1000)),
        text(68, 5, "A", (500, 500)),
    ]);
    let with = |patch: Option<f64>, window: Option<[f64; 4]>| {
        let map = LayerMap {
            pin_patch_um: patch,
            window_um: window,
            ..labels_only()
        };
        Library::from_bytes(&stream)
            .unwrap()
            .read(&stackup(), &map)
            .err()
            .unwrap()
    };
    assert_eq!(
        with(Some(0.0), None),
        Error::InvalidPatch { pin_patch_um: 0.0 }
    );
    assert_eq!(
        with(Some(f64::INFINITY), None),
        Error::InvalidPatch {
            pin_patch_um: f64::INFINITY
        }
    );
    assert_eq!(
        with(Some(0.0004), None),
        Error::InvalidPatch {
            pin_patch_um: 0.0004
        }
    );
    assert_eq!(
        with(None, Some([0.0, 0.0, 0.0, 1.0])),
        Error::InvalidWindow {
            window_um: [0.0, 0.0, 0.0, 1.0]
        }
    );
    assert_eq!(
        with(None, Some([0.0, 0.0, f64::INFINITY, 1.0])),
        Error::InvalidWindow {
            window_um: [0.0, 0.0, f64::INFINITY, 1.0]
        }
    );
}

#[test]
fn what_is_left_out_is_listed() {
    use gds::*;
    let stackup = stackup();
    // A text over no metal, a NODE, a text on an unmapped pair and a
    // boundary on one: each a warning, and the net under the metal
    // that is named is named.
    // The first boundary opens with ELFLAGS and PLEX records and
    // closes with a property, which name no geometry.
    let mut flagged = open(BOUNDARY);
    flagged.extend(bits(ELFLAGS, 0));
    flagged.extend(int4(PLEX, &[0]));
    flagged.extend(int2(LAYER, &[68]));
    flagged.extend(int2(DATATYPE, &[20]));
    flagged.extend(xy(&square(0, 0, 1000, 1000), 1));
    flagged.extend(int2(PROPATTR, &[1]));
    flagged.extend(string(PROPVALUE, b"name"));
    flagged.extend(open(ENDEL));
    let stream = one(&[
        text(68, 5, "A", (500, 500)),
        text(68, 5, "LOST", (5000, 5000)),
        text(68, 6, "UNMAPPED", (500, 500)),
        text(64, 5, "OTHER", (500, 500)),
        node(68, &[(500, 500), (600, 500)]),
        node(68, &[(700, 500)]),
        boundary(64, 20, &square(0, 0, 10, 10)),
        boundary(65, 20, &square(0, 0, 10, 10)),
        flagged,
    ]);
    let map = labels_only();
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(
        read.warnings,
        vec![
            Warning::UnmappedLayer {
                gds_layer: 64,
                gds_datatype: 5,
                polygons: 0,
                texts: 1
            },
            Warning::UnmappedLayer {
                gds_layer: 64,
                gds_datatype: 20,
                polygons: 1,
                texts: 0
            },
            Warning::UnmappedLayer {
                gds_layer: 65,
                gds_datatype: 20,
                polygons: 1,
                texts: 0
            },
            Warning::UnmappedLayer {
                gds_layer: 68,
                gds_datatype: 6,
                polygons: 0,
                texts: 1
            },
            Warning::Nodes { count: 2 },
            Warning::LabelOffMetal {
                text: "LOST".to_owned(),
                layer: "M1".to_owned(),
                at: Point::new(5000, 5000)
            },
        ]
    );
    let texts: Vec<String> = read.warnings.iter().map(|w| w.to_string()).collect();
    assert_eq!(texts[0], "GDS layer/datatype 64/5 maps to no conductor, via or label layer: 0 polygons and 1 texts are left out");
    assert_eq!(texts[1], "GDS layer/datatype 64/20 maps to no conductor, via or label layer: 1 polygons and 0 texts are left out");
    assert_eq!(
        texts[4],
        "2 NODE elements, which draw no geometry, are left out"
    );
    assert_eq!(texts[5], "text `LOST` at (5000, 5000) is over no metal of layer `M1`: it names no net and binds no port");
    assert_eq!(names(&read.layout.pins), ["A"]);
    assert_eq!(read.layout.shapes[0].net.as_deref(), Some("A"));
    // A second text of the same name on the same metal binds no second
    // port.
    let stream = one(&[
        boundary(68, 20, &square(0, 0, 1000, 1000)),
        text(68, 5, "A", (100, 100)),
        text(68, 5, "A", (900, 900)),
    ]);
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(names(&read.layout.pins), ["A"]);
    assert!(read.warnings.is_empty());
    // A text of another name on the same metal is a short, refused
    // where the text is; on another shape of the same net it is the
    // model's short.
    let stream = one(&[
        boundary(68, 20, &square(0, 0, 1000, 1000)),
        text(68, 5, "A", (100, 100)),
        text(68, 5, "B", (900, 900)),
    ]);
    refused(
        &stream,
        &map,
        Error::Short {
            place: pex::gds::Place {
                cell: "TOP".to_owned(),
                element: 2,
            },
            first: "A".to_owned(),
            second: "B".to_owned(),
        },
        "element 2 of cell `TOP`, the text `B`, lies on metal already named `A`: a short",
    );
    let stream = one(&[
        boundary(68, 20, &square(0, 0, 500, 1000)),
        boundary(68, 20, &square(500, 0, 1000, 1000)),
        text(68, 5, "A", (100, 100)),
        text(68, 5, "B", (900, 900)),
    ]);
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(
        read.layout.resolve(&stackup).err(),
        Some(pex::layout::Error::Short {
            first: "A".to_owned(),
            second: "B".to_owned()
        })
    );
    // A text on a label layer with a direction binds its port with it.
    let stream = one(&[
        boundary(68, 20, &square(0, 0, 1000, 1000)),
        text(68, 5, "A", (100, 100)),
    ]);
    let map = LayerMap {
        labels: vec![LabelMap {
            gds_layer: 68,
            gds_datatype: 5,
            direction: Direction::Output,
        }],
        ..LayerMap::default()
    };
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(read.layout.pins[0].direction, Direction::Output);
    assert_eq!(read.layout.pins[0].kind, PinKind::Port);
}

// The command.

impl Directory {
    /// A directory with the fixture, its stackup and its map.
    fn new() -> Self {
        let dir = std::env::temp_dir().join(format!("pex-gds-cli-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("wires.gds"), GDS).unwrap();
        fs::write(dir.join("stackup.toml"), STACKUP).unwrap();
        fs::write(dir.join("stackup.json"), "{ \"dielectrics\": [], \"conductors\": [\
            { \"name\": \"M1\", \"gds_layer\": 68, \"gds_datatype\": 20, \"z_bottom_um\": 0.5, \"thickness_um\": 0.5, \
              \"sheet_resistance_ohm_per_sq\": 0.1, \"etch_bias_um\": 0.0 }, \
            { \"name\": \"M2\", \"gds_layer\": 69, \"gds_datatype\": 20, \"z_bottom_um\": 1.4, \"thickness_um\": 0.4, \
              \"sheet_resistance_ohm_per_sq\": 0.05, \"etch_bias_um\": 0.0 }], \
            \"vias\": [ { \"lower\": \"M1\", \"upper\": \"M2\", \"resistance_per_cut_ohm\": 2.0, \"cut_width_um\": 0.2 } ] }").unwrap();
        fs::write(dir.join("map.json"), MAP).unwrap();
        fs::write(dir.join("map.txt"), MAP).unwrap();
        fs::write(dir.join("copy.gds"), GDS).unwrap();
        // The map of `CROSSING` in TOML: the vias, the labels and the pins
        // of U1, whose metal is in that cell.
        fs::write(
            dir.join("map.toml"),
            "vias = [ { via = 0, gds_layer = 67, gds_datatype = 44 } ]\n\
             [[labels]]\ngds_layer = 68\ngds_datatype = 5\n\
             [[labels]]\ngds_layer = 69\ngds_datatype = 5\ndirection = \"inout\"\n\
             [[pins]]\nname = \"AX9\"\nkind = \"instance\"\npath = [\"U1\"]\ndirection = \"output\"\n\
             layer = \"M1\"\nmin = [9000, 4500]\nmax = [10000, 5500]\n\
             [[pins]]\nname = \"AY9\"\nkind = \"instance\"\npath = [\"U1\"]\ndirection = \"output\"\n\
             layer = \"M2\"\nmin = [4500, 9000]\nmax = [5500, 10000]\n",
        )
        .unwrap();
        Self(dir)
    }
}

const COMMON: &[&str] = &[
    "--epsilon-r",
    "3.9",
    "--ground-plane",
    "0",
    "--max-edge",
    "1",
    "--max-cell",
    "1000",
];

#[test]
fn the_command_reads_a_stream_with_a_layer_map() {
    let dir = Directory::new();
    let stackup = stackup();
    let from_stream = bytes(&extract(&read("WIRES").layout, &stackup, &options()));
    let run_layout = |layout: &str, more: &[&str]| {
        let mut args = vec!["--layout", layout, "--stackup", "stackup.json"];
        args.extend_from_slice(more);
        args.extend_from_slice(COMMON);
        dir.pex(&args)
    };
    let run = |more: &[&str]| run_layout("wires.gds", more);
    // Without a map the stream is read with its top cell, and the one
    // boundary on 64/20 is a warning on the standard error.
    let (ok, stderr) = run(&[
        "--spef",
        "out.spef",
        "--spice",
        "out.spice",
        "--json",
        "out.json",
        "--layer-map",
        "map.json",
        "--subckt",
        "dut",
    ]);
    assert!(ok, "{stderr}");
    assert!(
        stderr.contains("pex: warning: GDS layer/datatype 64/20 maps to no conductor"),
        "{stderr}"
    );
    for (name, text) in ["out.spef", "out.spice", "out.json"]
        .iter()
        .zip(&from_stream)
    {
        assert_eq!(&fs::read_to_string(dir.path(name)).unwrap(), text, "{name}");
    }
    // The map in TOML, the cell and the window on the command line, and
    // the map naming the cell.
    let crossing = bytes(&extract(&read("CROSSING").layout, &stackup, &options()));
    let (ok, stderr) = run(&[
        "--json",
        "a.json",
        "--layer-map",
        "map.toml",
        "--cell",
        "CROSSING",
        "--spef",
        "a.spef",
        "--spice",
        "a.spice",
        "--subckt",
        "dut",
    ]);
    assert!(ok, "{stderr}");
    assert!(!stderr.contains("warning"), "{stderr}");
    for (name, text) in ["a.spef", "a.spice", "a.json"].iter().zip(&crossing) {
        assert_eq!(&fs::read_to_string(dir.path(name)).unwrap(), text, "{name}");
    }
    let (ok, stderr) = run(&[
        "--json",
        "b.json",
        "--layer-map",
        "map.json",
        "--window",
        "11,2.5,23,4.5",
    ]);
    assert!(ok, "{stderr}");
    assert!(
        !stderr.contains("warning"),
        "{stderr}: the boundary on 64/20 is outside the window"
    );
    let windowed = LayerMap {
        window_um: Some([11.0, 2.5, 23.0, 4.5]),
        ..map("WIRES")
    };
    let windowed = Library::from_bytes(GDS)
        .unwrap()
        .read(&stackup, &windowed)
        .unwrap();
    assert_eq!(
        fs::read_to_string(dir.path("b.json")).unwrap(),
        extract(&windowed.layout, &stackup, &options())
            .json()
            .unwrap()
    );
    // OASIS detection precedes filename dispatch. Compare the selected cell
    // and cropped top separately, so ignoring either option changes the result.
    let window_bytes = bytes(&extract(&windowed.layout, &stackup, &options()));
    for (name, selection, expected) in [
        (
            "converted.gds",
            ["--layer-map", "map.toml", "--cell", "CROSSING"],
            &crossing,
        ),
        (
            "layout.data",
            ["--layer-map", "map.json", "--window", "11,2.5,23,4.5"],
            &window_bytes,
        ),
    ] {
        fs::write(dir.path(name), include_bytes!("fixtures/wires.oas")).unwrap();
        let mut args = selection.to_vec();
        args.extend([
            "--spef",
            "oas.spef",
            "--spice",
            "oas.spice",
            "--json",
            "oas.json",
            "--subckt",
            "dut",
        ]);
        let (ok, stderr) = run_layout(name, &args);
        assert!(ok, "{stderr}");
        for (file, text) in ["oas.spef", "oas.spice", "oas.json"].iter().zip(expected) {
            assert_eq!(fs::read(dir.path(file)).unwrap(), text.as_bytes());
        }
    }
    let missing = Command::new(env!("CARGO_BIN_EXE_pex"))
        .current_dir(&dir.0)
        .args([
            "--layout",
            "missing.oas",
            "--stackup",
            "stackup.json",
            "--layer-map",
            "map.json",
            "--epsilon-r",
            "3.9",
            "--json",
            "missing.json",
        ])
        .output()
        .unwrap();
    assert_eq!(missing.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&missing.stderr).contains("cannot read missing.oas"));

    // A sparse file exercises the real 1 GiB limit without reading a gigabyte.
    let large = dir.path("oversized.oas");
    fs::write(&large, pex::oasis::SIGNATURE).unwrap();
    fs::OpenOptions::new()
        .write(true)
        .open(&large)
        .unwrap()
        .set_len(pex::oasis::FILE_LIMIT as u64 + 1)
        .unwrap();
    let (ok, stderr) = run_layout("oversized.oas", &["--json", "oversized.json"]);
    assert!(
        !ok && stderr.contains("stream bytes limit (1073741824) exceeded"),
        "{stderr}"
    );
    assert!(!dir.exists("oversized.json"));
    // Faults: named, and no file written.
    let (ok, stderr) = run(&[
        "--json",
        "x.json",
        "--layer-map",
        "map.json",
        "--cell",
        "NOPE",
    ]);
    assert!(
        !ok && stderr.contains("no cell of the stream is named `NOPE`"),
        "{stderr}"
    );
    let (ok, stderr) = run(&[
        "--json",
        "x.json",
        "--layer-map",
        "map.json",
        "--window",
        "0,0,0,1",
    ]);
    assert!(
        !ok && stderr
            .contains("the window, [0.0, 0.0, 0.0, 1.0] micrometres, is not finite, or empty"),
        "{stderr}"
    );
    let (ok, stderr) = run(&[
        "--json",
        "x.json",
        "--layer-map",
        "map.json",
        "--window",
        "1,2,3",
    ]);
    assert!(
        !ok && stderr.contains("--window needs four numbers") && stderr.contains("USAGE"),
        "{stderr}"
    );
    let (ok, stderr) = run(&["--json", "x.json", "--layer-map", "stackup.toml"]);
    assert!(
        !ok && stderr.contains("the layer map is not in its TOML form"),
        "{stderr}: a via of a stackup names no index"
    );
    let (ok, stderr) = run(&["--json", "x.json", "--layer-map", "map.txt"]);
    assert!(
        !ok && stderr.contains("neither a .json nor a .toml file"),
        "{stderr}"
    );
    let (ok, stderr) = run(&["--json", "x.json", "--layer-map", "copy.gds"]);
    assert!(!ok && stderr.contains("cannot read copy.gds"), "{stderr}");
    let (ok, stderr) = run(&[
        "--json",
        "x.json",
        "--cell",
        "WIRES",
        "--window",
        "0,0,10,10",
        "extra",
    ]);
    assert!(
        !ok && stderr.contains("unknown option") && stderr.contains("USAGE"),
        "{stderr}"
    );
    let (ok, stderr) = run(&["--json", "x.json", "--layer-map", "x.json"]);
    assert!(!ok && stderr.contains("name the same file"), "{stderr}");
    assert!(!dir.exists("x.json"));
    let absolute_map = dir.path("map.json");
    let (ok, stderr) = run(&[
        "--json",
        absolute_map.to_str().unwrap(),
        "--layer-map",
        "map.json",
    ]);
    assert!(!ok && stderr.contains("name the same file"), "{stderr}");
    assert_eq!(fs::read_to_string(&absolute_map).unwrap(), MAP);
    fs::create_dir(dir.path("sub")).unwrap();
    let (ok, stderr) = run(&[
        "--spef",
        "out-new",
        "--json",
        "sub/../out-new",
        "--layer-map",
        "map.json",
    ]);
    assert!(!ok && stderr.contains("name the same file"), "{stderr}");
    assert!(!dir.exists("out-new"));
    // A truncated stream and a file of text are refused by name.
    fs::write(dir.path("cut.gds"), &GDS[..GDS.len() - 1]).unwrap();
    fs::write(dir.path("text.gds"), "hello").unwrap();
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "cut.gds",
        "--stackup",
        "stackup.json",
        "--json",
        "x.json",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(
        !ok && stderr.contains("the record at byte 1246 needs 4 bytes and 3 remain"),
        "{stderr}"
    );
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "text.gds",
        "--stackup",
        "stackup.json",
        "--json",
        "x.json",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(
        !ok && stderr.contains("no HEADER record at byte 0"),
        "{stderr}"
    );
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "map.txt",
        "--stackup",
        "stackup.json",
        "--json",
        "x.json",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(
        !ok && stderr.contains("the layout is not in its JSON form"),
        "{stderr}"
    );
    // A JSON layout is read whatever its name, and takes none of the
    // options of a stream.
    fs::write(
        dir.path("model"),
        r#"{ "dbu_um": 0.001, "shapes": [
            { "layer": "M1", "net": "a", "outline": [[0,0],[10,0],[10,10],[0,10]] } ] }"#,
    )
    .unwrap();
    let json_layout = |more: &[&str]| {
        let mut args = vec!["--layout", "model", "--stackup", "stackup.json"];
        args.extend_from_slice(more);
        args.extend_from_slice(COMMON);
        dir.pex(&args)
    };
    let (ok, stderr) = json_layout(&["--json", "model.out"]);
    assert!(ok, "{stderr}");
    for (flag, value) in [
        ("--layer-map", "map.json"),
        ("--cell", "WIRES"),
        ("--window", "50,50,60,60"),
    ] {
        let (ok, stderr) = json_layout(&["--json", "x.json", flag, value]);
        assert!(
            !ok && stderr.contains(&format!("{flag} requires a GDSII or OASIS layout"))
                && stderr.contains("USAGE"),
            "{stderr}"
        );
    }
    assert!(!dir.exists("x.json"));
    // Without a map the vias and the labels are not read: the box of P0
    // and its run are two nets, no net has two pins, each is a warning,
    // and the files hold no net.
    let (ok, stderr) = run(&["--json", "nomap.json"]);
    assert!(ok, "{stderr}");
    assert!(
        stderr.contains("GDS layer/datatype 67/44 maps to no conductor"),
        "{stderr}"
    );
    assert!(
        stderr.contains("GDS layer/datatype 68/5 maps to no conductor"),
        "{stderr}"
    );
    assert!(
        stderr.contains("GDS layer/datatype 69/5 maps to no conductor"),
        "{stderr}"
    );
    assert!(stderr.matches("and no network").count() == 5, "{stderr}");
    let json = fs::read_to_string(dir.path("nomap.json")).unwrap();
    assert!(json.contains("\"net_count\": 0"), "{json}");
}

#[test]
fn the_summary_names_the_coupling_of_two_nets_once_in_each() {
    let summary = extract(&read("WIRES").layout, &stackup(), &options()).summary;
    let net = |name: &str| summary.nets.iter().find(|net| net.name == name).unwrap();
    let (p, q) = (net("P0"), net("Q0"));
    // Every net couples to every other in a dense solve, each naming
    // the others; the two runs of M2 side by side couple the most.
    assert_eq!(
        q.coupling_capacitance_f.keys().collect::<Vec<_>>(),
        ["AX0", "AY0", "P0"]
    );
    assert!(q.coupling_capacitance_f["P0"] > q.coupling_capacitance_f["AX0"]);
    let coupling = p.coupling_capacitance_f["Q0"];
    assert!((coupling - q.coupling_capacitance_f["P0"]).abs() <= 1e-9 * coupling);
    // P crosses the layers through four cuts in parallel and a run of
    // M1: its resistance is that of the path, finite and positive.
    assert!(p.resistance_ohm[0].ohm.is_finite() && p.resistance_ohm[0].ohm > 0.0);
    assert_eq!(summary.warnings, Vec::new());
}

/// The outlines of the shapes a stream of `cells` reads to, sorted.
fn outlines(stream: &[u8], map: &LayerMap) -> Vec<Vec<(i64, i64)>> {
    let read = Library::from_bytes(stream)
        .unwrap()
        .read(&stackup(), map)
        .unwrap();
    let mut outlines: Vec<Vec<(i64, i64)>> = read
        .layout
        .shapes
        .iter()
        .map(|shape| shape.outline.iter().map(|p| (p.x, p.y)).collect())
        .collect();
    for outline in &mut outlines {
        outline.sort_unstable();
    }
    outlines.sort_unstable();
    outlines
}

/// The corners of the rectangle, sorted as [`outlines`] sorts them.
fn corners(x0: i64, y0: i64, x1: i64, y1: i64) -> Vec<(i64, i64)> {
    vec![(x0, y0), (x0, y1), (x1, y0), (x1, y1)]
}

#[test]
fn an_array_spacing_turns_and_reflects_with_the_parent() {
    use gds::*;
    for (strans, second) in [
        ((0, None, Some(90.0)), corners(-10, 1000, 0, 1010)),
        ((0x8000, None, None), corners(1000, -10, 1010, 0)),
        // Reflected, then turned: (x, y) -> (y, x).
        ((0x8000, None, Some(90.0)), corners(0, 1000, 10, 1010)),
    ] {
        let stream = library(&[
            ("TOP", &[sref("ROW", (0, 0), Some(strans))]),
            ("ROW", &[aref("LEAF", 2, 1, &[(0, 0), (2000, 0), (0, 10)])]),
            ("LEAF", &[boundary(68, 20, &square(0, 0, 10, 10))]),
        ]);
        let all = outlines(&stream, &LayerMap::default());
        assert!(all.contains(&second), "{all:?} lacks {second:?}");
        // A window about the second member keeps it alone.
        let um = |v: i64| v as f64 * DBU_UM;
        let window = LayerMap {
            window_um: Some([
                um(second[0].0),
                um(second[0].1),
                um(second[3].0),
                um(second[3].1),
            ]),
            ..LayerMap::default()
        };
        assert_eq!(outlines(&stream, &window), [second]);
    }
}

#[test]
fn a_skew_array_is_entered_by_a_window_on_its_last_corner_member() {
    use gds::*;
    // Columns step by (100, 20) and rows by (-30, -200) in `ROW`, which
    // `TOP` reflects and then turns: (x, y) -> (y, x).
    let stream = library(&[
        (
            "TOP",
            &[sref("ROW", (0, 0), Some((0x8000, None, Some(90.0))))],
        ),
        (
            "ROW",
            &[aref("LEAF", 3, 2, &[(0, 0), (300, 60), (-60, -400)])],
        ),
        ("LEAF", &[boundary(68, 20, &square(0, 0, 10, 10))]),
    ]);
    let member = |x, y| corners(x, y, x + 10, y + 10);
    // Members in stream order: by row, the columns varying fastest.
    let expected = [
        member(0, 0),
        member(20, 100),
        member(40, 200),
        member(-200, -30),
        member(-180, 70),
        member(-160, 170),
    ];
    let read = |map: &LayerMap| -> Vec<Vec<(i64, i64)>> {
        let read = Library::from_bytes(&stream)
            .unwrap()
            .read(&stackup(), map)
            .unwrap();
        read.layout
            .shapes
            .iter()
            .map(|shape| {
                let mut outline: Vec<_> = shape.outline.iter().map(|p| (p.x, p.y)).collect();
                outline.sort_unstable();
                outline
            })
            .collect()
    };
    assert_eq!(read(&LayerMap::default()), expected);
    // Inside the last corner member only, away from its edges.
    let window = LayerMap {
        window_um: Some([-0.158, 0.172, -0.152, 0.178]),
        ..LayerMap::default()
    };
    assert_eq!(read(&window), [member(-160, 170)]);
}

#[test]
fn an_array_beyond_the_limit_is_refused_before_it_is_built() {
    use gds::*;
    // A thousand million members: collected, they would not fit.
    let stream = library(&[
        (
            "TOP",
            &[aref(
                "LEAF",
                i16::MAX,
                i16::MAX,
                &[(0, 0), (32767, 0), (0, 32767)],
            )],
        ),
        ("LEAF", &[]),
    ]);
    let map = LayerMap {
        expansion_limit: Some(10),
        ..LayerMap::default()
    };
    refused(
        &stream,
        &map,
        Error::ExpansionLimit { limit: 10 },
        "more than 10 elements and instances are placed: narrow the window or raise the limit",
    );
}

#[test]
fn a_via_polygon_that_is_not_the_cut_is_refused_by_name() {
    use gds::*;
    let map = map("WIRES");
    let map = LayerMap {
        cell: None,
        pins: Vec::new(),
        ..map
    };
    let footprints = [
        // An L about the centre of its extent.
        vec![
            (0, 0),
            (200, 0),
            (200, 40),
            (40, 40),
            (40, 200),
            (0, 200),
            (0, 0),
        ],
        // A square and a rectangle of other sides.
        square(0, 0, 400, 400),
        square(0, 0, 200, 400),
    ];
    for footprint in footprints {
        refused(
            &one(&[boundary(67, 44, &footprint)]),
            &map,
            Error::CutFootprint {
                place: pex::gds::Place {
                    cell: "TOP".to_owned(),
                    element: 0,
                },
                cut_width_um: 0.2,
            },
            "element 0 of cell `TOP` is on a via layer and is not the square cut of 0.2 \
             micrometres of the stackup",
        );
    }
}

#[test]
fn a_via_path_lands_once_with_the_footprint_of_its_entire_stroke() {
    use gds::*;
    let map = LayerMap {
        vias: vec![pex::gds::ViaMap {
            via: 0,
            gds_layer: 67,
            gds_datatype: 20,
        }],
        ..LayerMap::default()
    };
    let stream = |length, extension| {
        one(&[
            path(
                67,
                Some(4),
                Some(200),
                Some((extension, extension)),
                &[(0, 0), (length, 0)],
            ),
            boundary(68, 20, &square(-300, -200, 500, 200)),
            boundary(69, 20, &square(-300, -200, 500, 200)),
        ])
    };
    refused(
        &stream(200, 200),
        &map,
        Error::CutFootprint {
            place: pex::gds::Place {
                cell: "TOP".to_owned(),
                element: 0,
            },
            cut_width_um: 0.2,
        },
        "element 0 of cell `TOP` is on a via layer and is not the square cut of 0.2 \
         micrometres of the stackup",
    );
    let stackup = stackup();
    let read = Library::from_bytes(&stream(100, 50))
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    assert_eq!(read.layout.cuts, [cut(50, 0)]);
    let nets = read.layout.resolve(&stackup).unwrap();
    assert_eq!(nets.nets().len(), 1);
    assert_eq!(nets.nets()[0].cuts.len(), 1);
}

#[test]
fn a_short_flush_leg_does_not_add_metal_beyond_its_end() {
    use gds::*;
    let map = LayerMap {
        pin_patch_um: Some(0.02),
        ..labels_only()
    };
    let stackup = stackup();
    // Reverse the centreline too, so the short leg is tested at both ends.
    for points in [[(0, 0), (50, 0), (50, 1000)], [(50, 1000), (50, 0), (0, 0)]] {
        let stream = one(&[
            path(68, Some(0), Some(200), None, &points),
            boundary(68, 20, &square(-40, 20, -20, 50)),
            text(68, 5, "A", (50, 500)),
            text(68, 5, "B", (-30, 35)),
        ]);
        let read = Library::from_bytes(&stream)
            .unwrap()
            .read(&stackup, &map)
            .unwrap();
        let nets = read.layout.resolve(&stackup).unwrap();
        let [a, b] = nets.nets() else {
            panic!("expected two separate nets");
        };
        assert_eq!((&*a.name, &*b.name), ("A", "B"));
        let outline = &a.regions[0].region.outline;
        let doubled_area: i64 = outline
            .iter()
            .zip(outline.iter().cycle().skip(1))
            .map(|(a, b)| a.x * b.y - b.x * a.y)
            .sum();
        assert_eq!(doubled_area, 420_000);
    }
}

#[test]
fn labels_at_a_round_end_follow_its_grid_polygon() {
    use gds::*;
    // Both texts lie inside the radius-20 semicircle about (60, 80).
    // At x = 54 the rounded chord from (49, 98) to (66, 101) passes
    // between y = 98 and y = 99.
    let stream = one(&[
        path(68, Some(1), Some(40), None, &[(0, 0), (60, 80)]),
        text(68, 5, "A", (54, 98)),
        text(68, 5, "B", (54, 99)),
    ]);
    let stackup = stackup();
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &labels_only())
        .unwrap();
    assert_eq!(
        read.warnings,
        [Warning::LabelOffMetal {
            text: "B".to_owned(),
            layer: "M1".to_owned(),
            at: Point::new(54, 99),
        }]
    );
    let nets = read.layout.resolve(&stackup).unwrap();
    assert_eq!(
        nets.net("A")
            .unwrap()
            .pins()
            .map(|pin| pin.node_name())
            .collect::<Vec<_>>(),
        ["A"]
    );
}

#[test]
fn labels_on_a_sloped_boundary_bind_in_either_winding() {
    use gds::*;
    let stackup = stackup();
    let map = labels_only();
    let mut triangle = [(0, 0), (0, 20), (40, 20), (0, 0)];
    for _ in 0..2 {
        // The diagonal joins (0, 0) and (40, 20). At x = 20 the point
        // one unit below its midpoint lies outside the metal.
        for at in [(40, 20), (20, 10)] {
            let stream = one(&[
                boundary(68, 20, &triangle),
                text(68, 5, "A", at),
                text(68, 5, "OUT", (20, 9)),
            ]);
            let read = Library::from_bytes(&stream)
                .unwrap()
                .read(&stackup, &map)
                .unwrap();
            assert_eq!(
                read.warnings,
                [Warning::LabelOffMetal {
                    text: "OUT".to_owned(),
                    layer: "M1".to_owned(),
                    at: Point::new(20, 9),
                }]
            );
            assert_eq!(read.layout.shapes[0].net.as_deref(), Some("A"));
            assert_eq!(names(&read.layout.pins), ["A"]);
        }
        triangle.reverse();
    }
}

#[test]
fn a_text_at_an_edge_places_its_port_on_the_metal_it_names() {
    use gds::*;
    let stream = one(&[
        boundary(68, 20, &square(-5, -1, 0, 1)),
        boundary(68, 20, &[(0, 4), (1, -1), (3, -1), (3, 4), (0, 4)]),
        text(68, 5, "A", (0, 0)),
    ]);
    let stackup = stackup();
    let map = LayerMap {
        pin_patch_um: Some(0.001),
        ..labels_only()
    };
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    let nets = read.layout.resolve(&stackup).unwrap();
    let [a, other] = nets.nets() else {
        panic!("expected the labelled metal and a separate conductor");
    };
    assert_eq!(a.name, "A");
    assert_eq!(
        a.pins().map(|pin| pin.node_name()).collect::<Vec<_>>(),
        ["A"]
    );
    assert_eq!(other.pins().count(), 0);
}

#[test]
fn a_layout_with_only_described_pins_needs_no_text_patch() {
    use gds::*;
    let mut stream = one(&[boundary(68, 20, &square(0, 0, 10, 2))]);
    let units = reals(UNITS, &[0.001, 1e-9]);
    let at = stream
        .windows(units.len())
        .position(|bytes| bytes == units)
        .unwrap();
    stream.splice(at..at + units.len(), reals(UNITS, &[0.001, 5e-6]));
    let stackup = stackup();
    let map = LayerMap {
        pins: vec![
            instance("A", "U1", Direction::Input, "M1", (0, 0), (1, 2)),
            instance("B", "U1", Direction::Output, "M1", (9, 0), (10, 2)),
        ],
        ..LayerMap::default()
    };
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    let nets = read.layout.resolve(&stackup).unwrap();
    assert_eq!(nets.nets()[0].pins().count(), 2);
}

#[test]
fn a_box_requires_a_closed_walk_around_its_four_corners() {
    use gds::*;
    for points in [
        [(0, 0), (100, 0), (100, 100), (0, 100)].as_slice(),
        &[(0, 0), (100, 100), (100, 0), (0, 100), (0, 0)],
    ] {
        let stream = one(&[r#box(68, 20, points)]);
        assert_eq!(
            Library::from_bytes(&stream)
                .unwrap()
                .read(&stackup(), &LayerMap::default())
                .unwrap_err(),
            Error::SkewedBox {
                place: pex::gds::Place {
                    cell: "TOP".to_owned(),
                    element: 0
                },
            }
        );
    }
}

#[test]
fn a_port_and_a_pin_of_an_instance_of_one_name_are_two_terminals() {
    use gds::*;
    let stream = one(&[
        boundary(68, 20, &square(0, 0, 10000, 1000)),
        text(68, 5, "A", (500, 500)),
    ]);
    let map = LayerMap {
        pins: vec![instance(
            "A",
            "U1",
            Direction::Input,
            "M1",
            (9000, 0),
            (10000, 1000),
        )],
        ..map("WIRES")
    };
    let map = LayerMap { cell: None, ..map };
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup(), &map)
        .unwrap();
    let names: Vec<String> = read.layout.pins.iter().map(Pin::node_name).collect();
    assert_eq!(names, ["U1:A", "A"]);
}

#[test]
fn a_path_keeps_its_footprint_and_is_windowed_whole() {
    use gds::*;
    let map = LayerMap::default();
    // A point on a straight run adds nothing beyond the flush end.
    let straight = one(&[path(
        68,
        Some(0),
        Some(200),
        None,
        &[(0, 0), (50, 0), (1000, 0)],
    )]);
    assert_eq!(outlines(&straight, &map), [corners(0, -100, 1000, 100)]);
    // A window on the horizontal leg of an L alone keeps both legs and
    // the joint.
    let bent = one(&[path(
        68,
        Some(0),
        Some(200),
        None,
        &[(0, 0), (1000, 0), (1000, 1000)],
    )]);
    let window = LayerMap {
        window_um: Some([0.0, -0.05, 0.1, 0.05]),
        ..LayerMap::default()
    };
    assert_eq!(outlines(&bent, &window), outlines(&bent, &map));
    assert_eq!(outlines(&bent, &window).len(), 1);
    // No points, and a segment that doubles back.
    let place = pex::gds::Place {
        cell: "TOP".to_owned(),
        element: 0,
    };
    let mut empty = open(PATH);
    empty.extend(int2(LAYER, &[68]));
    empty.extend(int2(DATATYPE, &[20]));
    empty.extend(int4(WIDTH, &[200]));
    empty.extend(int4(XY, &[]));
    empty.extend(open(ENDEL));
    refused(
        &one(&[empty]),
        &map,
        Error::DegeneratePath {
            place: place.clone(),
        },
        "element 0 of cell `TOP` is a path of one point",
    );
    refused(
        &one(&[path(
            68,
            Some(0),
            Some(200),
            None,
            &[(0, 0), (1000, 0), (500, 0)],
        )]),
        &map,
        Error::ReversedPath {
            place: place.clone(),
        },
        "element 0 of cell `TOP` is a path that doubles back on itself",
    );
    let crossing_offsets = one(&[path(
        68,
        Some(0),
        Some(200),
        None,
        &[(0, 0), (1000, 0), (1000, 100), (0, 100)],
    )]);
    assert!(matches!(
        Library::from_bytes(&crossing_offsets)
            .unwrap()
            .read(&stackup(), &map),
        Err(Error::InvalidPolygon {
            place: found,
            source: pex::resistance::RegionError::SelfIntersecting { .. },
        }) if found == place
    ));
}

#[test]
fn only_the_tree_of_the_cell_read_is_validated() {
    use gds::*;
    let stream = library(&[
        ("LEAF", &[boundary(68, 20, &square(0, 0, 10, 10))]),
        (
            "PREVIEW",
            &[
                sref("LEAF", (0, 0), Some((0, None, Some(45.0)))),
                sref("NOPE", (0, 0), None),
            ],
        ),
    ]);
    let map = LayerMap {
        cell: Some("LEAF".to_owned()),
        ..LayerMap::default()
    };
    assert_eq!(outlines(&stream, &map), [corners(0, 0, 10, 10)]);
}

/// `stream` with the one record `from` replaced by `to`.
fn replaced(mut stream: Vec<u8>, from: &[u8], to: Vec<u8>) -> Vec<u8> {
    let at = stream
        .windows(from.len())
        .position(|bytes| bytes == from)
        .unwrap();
    stream.splice(at..at + from.len(), to);
    stream
}

#[test]
fn a_text_and_a_map_port_of_one_name_name_the_same_metal() {
    use gds::*;
    let stream = one(&[
        boundary(68, 20, &square(0, 0, 10000, 1000)),
        boundary(68, 20, &square(0, 5000, 10000, 6000)),
        text(68, 5, "A", (500, 500)),
        text(68, 5, "B", (500, 5500)),
    ]);
    // A port `A` of the map on the patch from `(9000, y)`.
    let port_at = |y: i64| LayerMap {
        pins: vec![port("A", "M1", 9000, y)],
        ..labels_only()
    };
    let stackup = stackup();
    let library = Library::from_bytes(&stream).unwrap();
    let read = library.read(&stackup, &port_at(0)).unwrap();
    assert_eq!(read.layout.pins.len(), 2);
    let error = library.read(&stackup, &port_at(5000)).unwrap_err();
    assert_eq!(
        error.to_string(),
        "element 2 of cell `TOP`, the text `A`, names other metal than the pin `A` of the \
         map lands on"
    );
}

#[test]
fn a_one_unit_text_patch_lands_on_one_region_alone() {
    use gds::*;
    let stream = one(&[
        boundary(
            68,
            20,
            &[(-10, -5), (10, 5), (10, 0), (-10, -10), (-10, -5)],
        ),
        boundary(68, 20, &[(-11, -5), (9, 5), (9, 10), (-11, 0), (-11, -5)]),
        text(68, 5, "A", (0, 0)),
    ]);
    let stream = replaced(
        stream,
        &reals(UNITS, &[0.001, 1e-9]),
        reals(UNITS, &[0.1, 1e-7]),
    );
    let stackup = stackup();
    let map = LayerMap {
        pin_patch_um: Some(0.1),
        ..labels_only()
    };
    let read = Library::from_bytes(&stream)
        .unwrap()
        .read(&stackup, &map)
        .unwrap();
    let nets = read.layout.resolve(&stackup).unwrap();
    let a = nets.net("A").unwrap();
    assert_eq!(a.pins().count(), 1);
}

#[test]
fn a_short_leg_of_half_the_width_strokes_to_a_rectangle() {
    use gds::*;
    for points in [[(0, 0), (100, 0), (100, 50)], [(100, 50), (100, 0), (0, 0)]] {
        let stream = one(&[path(68, Some(0), Some(200), None, &points)]);
        assert_eq!(
            outlines(&stream, &LayerMap::default()),
            [corners(0, -100, 200, 50)]
        );
    }
}

#[test]
fn a_record_that_is_read_past_has_the_type_and_length_of_its_kind() {
    use gds::*;
    let mut flagged = open(BOUNDARY);
    flagged.extend(bits(ELFLAGS, 0));
    flagged.extend(int4(PLEX, &[0]));
    flagged.extend(int2(LAYER, &[68]));
    flagged.extend(int2(DATATYPE, &[20]));
    flagged.extend(xy(&square(0, 0, 10, 10), 1));
    flagged.extend(open(ENDEL));
    let good = one(&[flagged]);
    let read = |stream: &[u8]| Library::from_bytes(stream).map(|_| ());
    assert_eq!(read(&good), Ok(()));
    for (record, kind, name) in [
        (int2(BGNLIB, &[0; 12]), BGNLIB, "BGNLIB"),
        (int2(BGNSTR, &[0; 12]), BGNSTR, "BGNSTR"),
        (open(BOUNDARY), BOUNDARY, "BOUNDARY"),
        (bits(ELFLAGS, 0), ELFLAGS, "ELFLAGS"),
        (int4(PLEX, &[0]), PLEX, "PLEX"),
    ] {
        let bad = replaced(good.clone(), &record, string(kind, b"OK"));
        assert!(
            matches!(read(&bad), Err(Error::WrongDataType { record, .. }) if record == name),
            "{name}: {:?}",
            read(&bad)
        );
    }
    let short = replaced(good.clone(), &int2(BGNSTR, &[0; 12]), int2(BGNSTR, &[0; 6]));
    assert!(matches!(
        read(&short),
        Err(Error::BadBody {
            record: "BGNSTR",
            ..
        })
    ));
}

#[test]
fn a_transform_an_f64_rounds_to_a_supported_one_is_refused() {
    use gds::*;
    let stream = library(&[
        (
            "TOP",
            &[sref("LEAF", (0, 0), Some((0, Some(1.0), Some(90.0))))],
        ),
        ("LEAF", &[boundary(68, 20, &square(0, 0, 10, 10))]),
    ]);
    let refusal = |from: f64, to: u64| {
        let value = reals(if from == 1.0 { MAG } else { ANGLE }, &[from]);
        let mut next = value.clone();
        next[4..].copy_from_slice(&to.to_be_bytes());
        Library::from_bytes(&replaced(stream.clone(), &value, next))
            .unwrap()
            .read(&stackup(), &LayerMap::default())
            .unwrap_err()
            .to_string()
    };
    assert_eq!(
        refusal(90.0, 0x425a_0000_0000_0001),
        "element 0 of cell `TOP` is turned by an angle next to 90 degrees: an outline off \
         the database grid, not read"
    );
    assert_eq!(
        refusal(1.0, 0x40ff_ffff_ffff_ffff),
        "element 0 of cell `TOP` is magnified by a factor next to 1: an outline off the \
         database grid, not read"
    );
}
