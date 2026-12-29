//! A binary GDSII stream, read into the [layout model](crate::layout)
//! against a stackup and a [layer map](LayerMap).
//!
//! # What is read
//!
//! The stream is read record by record from its bytes, in the grammar
//! of the format: the library header with its units, and the cells
//! with the elements they draw, `BOUNDARY`, `PATH`, `BOX`, `SREF`,
//! `AREF` and `TEXT`. A `NODE` draws no geometry and is counted in a
//! warning. The properties of an element, its `ELFLAGS` and its `PLEX`
//! are read past: they name no geometry. See [`crate::oasis`] for OASIS streams.
//!
//! # The model
//!
//! A conductor layer of the stackup takes every polygon drawn on its
//! `gds_layer` and `gds_datatype`, as the stackup already names them.
//! A via layer has no GDS layer of its own, so the layer map gives each
//! one a pair. Each element there must have the square footprint of the
//! via layer's `cut_width_um` and becomes one cut at its centre. A pair
//! the map names a fill layer takes its polygons as
//! [floating](crate::layout#floating-metal) shapes on the conductor
//! layer the entry names: dummy fill is drawn on a datatype of its own,
//! and nothing in the stream says which metal it lies on, so the entry
//! says it. Such a shape is like any other on that conductor layer, which
//! a text over it names like the rest, and floats in the capacitance
//! solve as the layout model says. A polygon
//! on any other pair is listed in a warning with its count, by layer and
//! datatype; so is a text.
//!
//! A text on a pair the map names a label layer names the net under it:
//! the conductor layer drawn or filled on the same GDS layer, and the
//! shapes of it that hold the point of the text. A GDS layer that two
//! conductor layers are drawn or filled on leaves the text ambiguous, and
//! it is refused. The first text of a name binds a port of
//! that name there, a square of `pin_patch_um` micrometres about the
//! point, which adds no metal. A one-DBU patch uses a quadrant that
//! lands on the region of the labelled metal and on no other. A later text of the same
//! name binds nothing more. A text over metal that a text
//! of another name already named is a short, refused where the text is.
//! A text over no metal of its layer is a warning and binds nothing.
//! The pins of the map are added as they stand: a stream has cell names
//! and no instance names, so a pin of an instance, the second terminal
//! of a net drawn from one port to an instance, is the caller's to
//! give. A text whose name a pin of the map already takes binds no
//! port, and is refused when that pin lands on another net. The nets no
//! text names are derived by the model.
//!
//! # Hierarchy
//!
//! The cell read is the one the map names, or, without one, the only
//! cell no other cell references; several such cells are refused by
//! name. Its tree is flattened into its frame, each reference where it
//! stands in the stream and the members of an array in the order of
//! its columns and rows. A reference to an unknown cell, a cell that
//! references itself through others, and a cell named twice are
//! refused. More than `expansion_limit` placed elements and instances
//! are refused, so that an array of thousands of members of thousands
//! is not built before anything else is checked.
//!
//! A placement reflects, turns by a multiple of 90 degrees and moves;
//! the placements along the tree compose into one, in integer
//! arithmetic. A magnification other than one, an angle that is not a
//! multiple of 90 degrees, and an absolute magnification or angle are
//! refused where they are drawn, so placed vertices stay on the database
//! grid. Rounding applies when constructing a `PATH` outline as described
//! below. A coordinate beyond the limit of the engines is refused as well.
//!
//! With a window, in micrometres rounded to the database unit, a cell
//! whose extent misses it is not entered, an element is kept whole when
//! its extent meets it, and a text or a pin of the map outside it binds
//! nothing. Nothing is cut at the edge of the window, so a net that
//! crosses it stays one.
//!
//! A `PATH` becomes one outline from its offset edges, joints and end
//! extensions, for centrelines of any slope. Its width must be even in
//! database units. A turn of more than 120 degrees is bevelled, a
//! sharper mitre being longer than twice the half width. A round end
//! (`PATHTYPE` 1) approximates a semicircle with half an octagon. Grid
//! rounding can move a chord inside the semicircle. A label over only
//! that excluded area gives [`Warning::LabelOffMetal`]. Oblique offsets
//! are rounded per component to the nearest database unit. Axis-aligned
//! and 45 degree edges keep their slopes through joints. At other slopes,
//! rounding each joint can change the direction of an edge.
//!
//! The reader rejects a path that doubles back. A segment that is oblique,
//! or joins an oblique one, must be long enough for the joints at its
//! ends. After dropping vertices that bound no area, the outline must form
//! a simple ring.
//! An oblique outline merges where its edges cross other shapes on the
//! grid, and takes the etch bias of its layer as any outline does, its
//! corners rounded to the grid ([`bias`](crate::bias)). A `BOX` is a
//! closed walk around the four corners of a rectangle. A `BOUNDARY` is read without its
//! closing point and without a vertex repeated next to itself, and is
//! to be a simple ring.
//!
//! # Faults
//!
//! A stream that is not a GDSII library, a record truncated, of a
//! length below its header or odd, of an unknown type or data type, a
//! record whose data is not of its type, a record out of place in the
//! grammar and a stream that ends before its `ENDLIB` are each a named
//! [`Error`], with the offset of the record. A record that is read past
//! is held to the data type and length of its record type. Nothing is dropped
//! without a name: what is not read into the model is an error or a
//! [`Warning`], and the warnings are returned with the layout.
//!
//! # The reader
//!
//! The records are read here, from the published specification of the
//! format. No sibling provides a reader `pex` could consume:
//! `klayout-tools` reads GDSII through the KLayout engine, a copyleft
//! program reached from Python, and publishes no crate; `deny.toml`
//! admits crates.io alone, under permissive licences. Of the crates.io
//! readers assessed on 2026-12-27, `gdsii` 0.3.0 (MIT) is a streaming
//! parser over `thiserror` and `zerocopy` that ends a stream at a
//! record type it does not know, which reads as an unexpected end
//! rather than the record it is, and `klayout-io` 0.0.1 is copyleft.
//! The framing is two bytes of length, a type and a data type, and the
//! five data types, which this module reads in a few hundred lines with
//! every fault named where it is; a dependency would not make that
//! simpler. The file-level interchange stands: a stream `klayout-tools`
//! writes is a stream this reads.
//!
//! # Example
//!
//! The committed fixture, two wires that cross on two layers placed
//! with a turn, read with its stackup and its layer map:
//!
//! ```
//! use pex::gds::{LayerMap, Library};
//! use pex::stackup::Stackup;
//!
//! let library = Library::from_bytes(include_bytes!("../tests/fixtures/wires.gds")).unwrap();
//! assert_eq!(library.dbu_um(), 0.001);
//! let stackup = Stackup::from_toml(include_str!("../tests/fixtures/wires-stackup.toml")).unwrap();
//! let map = LayerMap::from_json(include_str!("../tests/fixtures/wires-map.json")).unwrap();
//! let read = library.read(&stackup, &map).unwrap();
//! assert_eq!(read.warnings.len(), 1);
//! let nets = read.layout.resolve(&stackup).unwrap();
//! assert_eq!(
//!     nets.nets().iter().map(|net| net.name.as_str()).collect::<Vec<_>>(),
//!     ["AX0", "AY0", "P0", "Q0"]
//! );
//! assert_eq!(read.layout.cuts.len(), 4);
//! ```

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt;

use crate::layout::landing::Patch;
use crate::layout::{Cut, LayerRegions, Layout, Pin, PinKind, Shape};
use crate::resistance::{in_range, Point, RegionError, COORDINATE_LIMIT};
use crate::stackup::Stackup;

pub(crate) mod elements;
mod flatten;
mod map;
pub(crate) mod records;
mod stroke;

pub use map::{FillMap, LabelMap, ViaMap};

/// The limit of placed elements and instances when the map gives none.
const EXPANSION_LIMIT: usize = 1 << 20;
/// The side of the patch of a port in micrometres when the map gives none.
const PIN_PATCH_UM: f64 = 1.0;
/// Micrometres per metre.
const UM_PER_M: f64 = 1e6;

/// A GDSII library: its units and its cells, as the stream holds them.
#[derive(Debug)]
pub struct Library {
    dbu_um: f64,
    cells: Vec<elements::Cell>,
}

/// What [`Library::read`] returns: the layout, and the warnings of what
/// the stream draws that the model takes neither.
#[derive(Debug, Clone, PartialEq)]
pub struct Read {
    /// The layout in the frame of the cell read.
    pub layout: Layout,
    /// What was left out, each by name.
    pub warnings: Vec<Warning>,
}

/// What a stream draws that the model takes neither.
#[derive(Debug, Clone, PartialEq)]
pub enum Warning {
    /// Polygons and texts on a pair that is no conductor, via, fill or
    /// label layer of the stackup and the map.
    UnmappedLayer {
        /// The GDS layer.
        gds_layer: u32,
        /// The GDS datatype or texttype.
        gds_datatype: u32,
        /// The polygons, each a piece of a path included.
        polygons: usize,
        /// The texts.
        texts: usize,
    },
    /// `NODE` elements, which draw no geometry.
    Nodes {
        /// How many.
        count: usize,
    },
    /// A text of a label layer over no metal of its layer.
    LabelOffMetal {
        /// The text.
        text: String,
        /// The conductor layer it would have named.
        layer: String,
        /// The point of the text.
        at: Point,
    },
}

impl fmt::Display for Warning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnmappedLayer {
                gds_layer,
                gds_datatype,
                polygons,
                texts,
            } => write!(
                f,
                "GDS layer/datatype {gds_layer}/{gds_datatype} maps to no conductor, via or \
                 label layer: {polygons} polygons and {texts} texts are left out"
            ),
            Self::Nodes { count } => {
                write!(
                    f,
                    "{count} NODE elements, which draw no geometry, are left out"
                )
            }
            Self::LabelOffMetal { text, layer, at } => write!(
                f,
                "text `{text}` at ({}, {}) is over no metal of layer `{layer}`: it names no \
                 net and binds no port",
                at.x, at.y
            ),
        }
    }
}

/// Where an element was drawn: the cell and its position in it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Place {
    /// The name of the cell.
    pub cell: String,
    /// The element, from zero.
    pub element: usize,
}

impl fmt::Display for Place {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "element {} of cell `{}`", self.element, self.cell)
    }
}

/// Why a stream was not read into the model.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// The stream does not open with a `HEADER` record.
    NotGdsii {
        /// The offset it was read at.
        offset: usize,
    },
    /// A record needs `needed` bytes and `available` remain.
    Truncated {
        /// The offset of the record.
        offset: usize,
        /// The bytes it needs.
        needed: usize,
        /// The bytes that remain.
        available: usize,
    },
    /// A record is shorter than its header or of an odd length.
    BadLength {
        /// The offset of the record.
        offset: usize,
        /// The length it declares.
        length: usize,
    },
    /// A record of a type the format does not define.
    UnknownRecordType {
        /// The offset of the record.
        offset: usize,
        /// The type byte.
        record_type: u8,
    },
    /// A record of a data type the format does not define.
    UnknownDataType {
        /// The offset of the record.
        offset: usize,
        /// The data type byte.
        data_type: u8,
    },
    /// A record whose data is not of the type the grammar takes there.
    WrongDataType {
        /// The offset of the record.
        offset: usize,
        /// The record.
        record: &'static str,
        /// The data type it carries.
        data_type: &'static str,
    },
    /// A record whose data is not a whole number of its values, or not
    /// the count the grammar takes.
    BadBody {
        /// The offset of the record.
        offset: usize,
        /// The record.
        record: &'static str,
    },
    /// A record of another type where the grammar takes one.
    UnexpectedRecord {
        /// The offset of the record.
        offset: usize,
        /// The record found.
        found: &'static str,
        /// The record expected.
        expected: &'static str,
        /// Where in the grammar.
        context: &'static str,
    },
    /// The stream ended where a record was due.
    UnexpectedEnd {
        /// The record that was due.
        expected: &'static str,
    },
    /// A string that is not UTF-8 once its padding is stripped.
    InvalidString {
        /// The offset of the record.
        offset: usize,
    },
    /// The database unit in metres is not finite and positive.
    Units {
        /// The value read.
        db_in_meters: f64,
    },
    /// Two cells share a name.
    DuplicateCell {
        /// The name.
        name: String,
    },
    /// A reference, or the cell the map names, is no cell of the stream.
    UnknownCell {
        /// The name.
        name: String,
    },
    /// The stream holds no cell.
    NoCells,
    /// Every cell is referenced by another, so none is the top.
    NoTop,
    /// Several cells are referenced by none, and the map names none.
    AmbiguousTop {
        /// Their names, in the order of the stream.
        candidates: Vec<String>,
    },
    /// A cell is referenced in its own tree.
    CyclicHierarchy {
        /// The cell.
        cell: String,
    },
    /// A reference or a text with an absolute magnification or angle.
    AbsoluteTransform {
        /// Where it was drawn.
        place: Place,
    },
    /// A reference or a text with a magnification other than one.
    UnsupportedMagnification {
        /// Where it was drawn.
        place: Place,
        /// The magnification.
        magnification: f64,
    },
    /// A reference or a text turned by an angle that is no multiple of
    /// 90 degrees.
    UnsupportedAngle {
        /// Where it was drawn.
        place: Place,
        /// The angle in degrees.
        angle: f64,
    },
    /// An array with a count that is not positive.
    BadArray {
        /// Where it was drawn.
        place: Place,
    },
    /// An array whose spacing is not a whole number of database units.
    OffGridArray {
        /// Where it was drawn.
        place: Place,
    },
    /// More elements and instances were placed than the limit.
    ExpansionLimit {
        /// The limit.
        limit: usize,
    },
    /// A point beyond the limit of the engines, once placed.
    CoordinateOutOfRange {
        /// Where it was drawn.
        place: Place,
        /// The coordinate, in magnitude.
        value: i128,
    },
    /// A boundary or a box whose last point is not its first.
    OpenBoundary {
        /// Where it was drawn.
        place: Place,
        /// The points it holds.
        points: usize,
    },
    /// A boundary with fewer than three distinct points.
    DegenerateBoundary {
        /// Where it was drawn.
        place: Place,
        /// The points it holds.
        points: usize,
    },
    /// An element whose footprint is no simple ring, as the engines take one.
    InvalidPolygon {
        /// Where it was drawn.
        place: Place,
        /// What is wrong with the ring.
        source: RegionError,
    },
    /// A box whose points do not make a closed rectangle.
    SkewedBox {
        /// Where it was drawn.
        place: Place,
    },
    /// A path of no width.
    ZeroWidthPath {
        /// Where it was drawn.
        place: Place,
    },
    /// A path of a width odd in database units, whose outline leaves
    /// the grid.
    OddPathWidth {
        /// Where it was drawn.
        place: Place,
        /// The width in database units.
        width: i64,
    },
    /// A path of one point that is not extended.
    DegeneratePath {
        /// Where it was drawn.
        place: Place,
    },
    /// A path with a segment that doubles back on the one before it.
    ReversedPath {
        /// Where it was drawn.
        place: Place,
    },
    /// A polygon on a via layer that is not the square cut of the
    /// stackup, which is all the cut model holds.
    CutFootprint {
        /// Where it was drawn.
        place: Place,
        /// The side of the cut of its via layer, in micrometres.
        cut_width_um: f64,
    },
    /// A path with a segment, oblique or joined to an oblique one, too
    /// short for the joints at its ends: the offset edge would run
    /// backwards.
    CollapsedPath {
        /// Where it was drawn.
        place: Place,
    },
    /// A path drawn with a negative extension.
    NegativePathExtension {
        /// Where it was drawn.
        place: Place,
    },
    /// A path of a type the format does not define.
    UnknownPathType {
        /// Where it was drawn.
        place: Place,
        /// The type.
        pathtype: i64,
    },
    /// A text of a label layer over metal that a text of another name
    /// already named: a short.
    Short {
        /// The text.
        place: Place,
        /// The name the metal carries.
        first: String,
        /// The name of the text.
        second: String,
    },
    /// A cut whose centre is no database point: the extent of its
    /// polygon is odd in a coordinate.
    HalfUnitCut {
        /// Where it was drawn.
        place: Place,
    },
    /// Texts of a label layer name a GDS layer that two conductors are
    /// drawn on.
    AmbiguousLabelLayer {
        /// The GDS layer.
        gds_layer: u32,
    },
    /// A via of the layer map is no via layer of the stackup.
    UnknownVia {
        /// The index in the map.
        via: usize,
    },
    /// Two vias of the map share a pair.
    DuplicateViaLayer {
        /// The GDS layer.
        gds_layer: u32,
        /// The GDS datatype.
        gds_datatype: u32,
    },
    /// A via of the map shares a pair with a conductor of the stackup.
    ViaOverConductor {
        /// The GDS layer.
        gds_layer: u32,
        /// The GDS datatype.
        gds_datatype: u32,
        /// The conductor.
        conductor: String,
    },
    /// A fill layer of the map names no conductor layer of the stackup.
    UnknownFillLayer {
        /// The entry in the map.
        fill: usize,
        /// The conductor layer.
        layer: String,
    },
    /// Two fill layers of the map share a pair.
    DuplicateFillLayer {
        /// The GDS layer.
        gds_layer: u32,
        /// The GDS datatype.
        gds_datatype: u32,
    },
    /// A fill layer of the map shares a pair with a conductor of the
    /// stackup, which already takes the polygons there.
    FillOverConductor {
        /// The GDS layer.
        gds_layer: u32,
        /// The GDS datatype.
        gds_datatype: u32,
        /// The conductor.
        conductor: String,
    },
    /// A fill layer of the map shares a pair with a via of the map.
    FillOverVia {
        /// The GDS layer.
        gds_layer: u32,
        /// The GDS datatype.
        gds_datatype: u32,
    },
    /// Two label layers of the map share a pair.
    DuplicateLabelLayer {
        /// The GDS layer.
        gds_layer: u32,
        /// The GDS datatype.
        gds_datatype: u32,
    },
    /// The port patch side does not give a positive, representable grid size.
    InvalidPatch {
        /// The value.
        pin_patch_um: f64,
    },
    /// A text has the name of a pin of the map that lands on another net.
    PortConflict {
        /// Where the text was drawn.
        place: Place,
        /// The name of the text and of the pin.
        text: String,
    },
    /// The patch of a text port cannot land on its conductor within the grid.
    LabelPatchOffMetal {
        /// Where the text was drawn.
        place: Place,
        /// The name of the text.
        text: String,
    },
    /// The window is not finite, or empty.
    InvalidWindow {
        /// The values, in micrometres.
        window_um: [f64; 4],
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotGdsii { offset } => {
                write!(
                    f,
                    "the stream is no GDSII library: no HEADER record at byte {offset}"
                )
            }
            Self::Truncated {
                offset,
                needed,
                available,
            } => write!(
                f,
                "the record at byte {offset} needs {needed} bytes and {available} remain: the \
                 stream is truncated"
            ),
            Self::BadLength { offset, length } => write!(
                f,
                "the record at byte {offset} declares a length of {length} bytes, below its \
                 header or odd"
            ),
            Self::UnknownRecordType {
                offset,
                record_type,
            } => write!(
                f,
                "the record at byte {offset} is of unknown type 0x{record_type:02X}"
            ),
            Self::UnknownDataType { offset, data_type } => write!(
                f,
                "the record at byte {offset} is of unknown data type 0x{data_type:02X}"
            ),
            Self::WrongDataType {
                offset,
                record,
                data_type,
            } => write!(
                f,
                "the {record} record at byte {offset} holds {data_type}, which the format \
                 does not take there"
            ),
            Self::BadBody { offset, record } => write!(
                f,
                "the {record} record at byte {offset} holds a data the format does not take"
            ),
            Self::UnexpectedRecord {
                offset,
                found,
                expected,
                context,
            } => write!(
                f,
                "the {found} record at byte {offset} is out of place in {context}, where \
                 {expected} is due"
            ),
            Self::UnexpectedEnd { expected } => {
                write!(f, "the stream ends where {expected} is due")
            }
            Self::InvalidString { offset } => write!(
                f,
                "the string record at byte {offset} is not UTF-8 once its padding is stripped"
            ),
            Self::Units { db_in_meters } => write!(
                f,
                "the database unit of the stream, {db_in_meters} metres, is not finite and \
                 positive"
            ),
            Self::DuplicateCell { name } => write!(f, "two cells are named `{name}`"),
            Self::UnknownCell { name } => write!(f, "no cell of the stream is named `{name}`"),
            Self::NoCells => write!(f, "the stream holds no cell"),
            Self::NoTop => write!(
                f,
                "every cell of the stream is referenced by another: none is the top cell"
            ),
            Self::AmbiguousTop { candidates } => write!(
                f,
                "the cells {} are referenced by none: name the cell to read",
                candidates
                    .iter()
                    .map(|c| format!("`{c}`"))
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
            Self::CyclicHierarchy { cell } => {
                write!(f, "cell `{cell}` is referenced in its own tree")
            }
            Self::AbsoluteTransform { place } => write!(
                f,
                "{place} has an absolute magnification or angle, which places it in the frame \
                 of the top cell: not read"
            ),
            Self::PortConflict { place, text } => write!(
                f,
                "{place}, the text `{text}`, names other metal than the pin `{text}` of the map \
                 lands on"
            ),
            // A number an `f64` rounds to a supported one.
            Self::UnsupportedMagnification {
                place,
                magnification,
            } if *magnification == 1.0 => write!(
                f,
                "{place} is magnified by a factor next to 1: an outline off the database grid, \
                 not read"
            ),
            Self::UnsupportedAngle { place, angle } if *angle % 90.0 == 0.0 => write!(
                f,
                "{place} is turned by an angle next to {angle} degrees: an outline off the \
                 database grid, not read"
            ),
            Self::UnsupportedMagnification {
                place,
                magnification,
            } => write!(
                f,
                "{place} is magnified by {magnification}: an outline off the database grid, \
                 not read"
            ),
            Self::UnsupportedAngle { place, angle } => write!(
                f,
                "{place} is turned by {angle} degrees: an outline off the database grid, not \
                 read"
            ),
            Self::BadArray { place } => {
                write!(f, "{place} is an array with a count that is not positive")
            }
            Self::OffGridArray { place } => write!(
                f,
                "{place} is an array whose spacing is not a whole number of database units"
            ),
            Self::ExpansionLimit { limit } => write!(
                f,
                "more than {limit} elements and instances are placed: narrow the window or \
                 raise the limit"
            ),
            Self::CoordinateOutOfRange { place, value } => write!(
                f,
                "{place} reaches the coordinate {value}, beyond the +/-2^40 limit once placed"
            ),
            Self::OpenBoundary { place, points } => write!(
                f,
                "{place} is a boundary of {points} points whose last is not its first"
            ),
            Self::DegenerateBoundary { place, points } => write!(
                f,
                "{place} is a boundary of {points} points with fewer than three apart"
            ),
            Self::InvalidPolygon { place, source } => write!(
                f,
                "{place} is no simple ring: {}",
                crate::resistance::Error::from(*source)
            ),
            Self::SkewedBox { place } => {
                write!(
                    f,
                    "{place} is a box without five points tracing a closed rectangle"
                )
            }
            Self::ZeroWidthPath { place } => write!(f, "{place} is a path of no width"),
            Self::OddPathWidth { place, width } => write!(
                f,
                "{place} is a path of width {width} database units, odd: its outline leaves \
                 the grid"
            ),
            Self::DegeneratePath { place } => write!(f, "{place} is a path of one point"),
            Self::CollapsedPath { place } => write!(
                f,
                "{place} is a path with a segment too short for the joints at its ends"
            ),
            Self::ReversedPath { place } => {
                write!(f, "{place} is a path that doubles back on itself")
            }
            Self::CutFootprint {
                place,
                cut_width_um,
            } => write!(
                f,
                "{place} is on a via layer and is not the square cut of {cut_width_um} \
                 micrometres of the stackup"
            ),
            Self::NegativePathExtension { place } => {
                write!(f, "{place} is a path drawn with a negative extension")
            }
            Self::UnknownPathType { place, pathtype } => {
                write!(
                    f,
                    "{place} is a path of type {pathtype}, which the format does not define"
                )
            }
            Self::Short {
                place,
                first,
                second,
            } => write!(
                f,
                "{place}, the text `{second}`, lies on metal already named `{first}`: a short"
            ),
            Self::HalfUnitCut { place } => write!(
                f,
                "{place} is a cut whose centre is no database point: its extent is odd in a \
                 coordinate"
            ),
            Self::AmbiguousLabelLayer { gds_layer } => write!(
                f,
                "texts of a label layer on GDS layer {gds_layer} name two conductor layers"
            ),
            Self::UnknownVia { via } => {
                write!(
                    f,
                    "via {via} of the layer map is no via layer of the stackup"
                )
            }
            Self::DuplicateViaLayer {
                gds_layer,
                gds_datatype,
            } => write!(
                f,
                "two vias of the layer map share GDS layer/datatype {gds_layer}/{gds_datatype}"
            ),
            Self::ViaOverConductor {
                gds_layer,
                gds_datatype,
                conductor,
            } => write!(
                f,
                "a via of the layer map shares GDS layer/datatype {gds_layer}/{gds_datatype} \
                 with conductor `{conductor}`"
            ),
            Self::UnknownFillLayer { fill, layer } => write!(
                f,
                "fill layer {fill} of the layer map names conductor layer `{layer}`, which the \
                 stackup does not hold"
            ),
            Self::DuplicateFillLayer {
                gds_layer,
                gds_datatype,
            } => write!(
                f,
                "two fill layers of the map share GDS layer/datatype {gds_layer}/{gds_datatype}"
            ),
            Self::FillOverConductor {
                gds_layer,
                gds_datatype,
                conductor,
            } => write!(
                f,
                "a fill layer of the layer map shares GDS layer/datatype {gds_layer}/{gds_datatype} \
                 with conductor `{conductor}`"
            ),
            Self::FillOverVia {
                gds_layer,
                gds_datatype,
            } => write!(
                f,
                "a fill layer of the layer map shares GDS layer/datatype {gds_layer}/{gds_datatype} \
                 with a via of the map"
            ),
            Self::DuplicateLabelLayer {
                gds_layer,
                gds_datatype,
            } => write!(
                f,
                "two label layers of the map share GDS layer/datatype {gds_layer}/{gds_datatype}"
            ),
            Self::InvalidPatch { pin_patch_um } => write!(
                f,
                "the patch of a port, {pin_patch_um} micrometres, has no positive, representable grid width"
            ),
            Self::LabelPatchOffMetal { place, text } => write!(
                f,
                "{place}, the text `{text}`, has no port patch on its metal within the database grid"
            ),
            Self::InvalidWindow { window_um } => write!(
                f,
                "the window, {window_um:?} micrometres, is not finite, or empty"
            ),
        }
    }
}

impl std::error::Error for Error {}

/// What a GDSII stream needs beyond the stackup to be read into the
/// model: the vias and the label layers, the cell and the window, and
/// the pins the caller supplies. A JSON or a TOML document of the same
/// keys loads into it.
///
/// ```json
/// { "cell": "TOP", "window_um": [0.0, 0.0, 20.0, 20.0], "pin_patch_um": 1.0,
///   "vias": [ { "via": 0, "gds_layer": 67, "gds_datatype": 44 } ],
///   "labels": [ { "gds_layer": 68, "gds_datatype": 5, "direction": "inout" } ],
///   "fill": [ { "gds_layer": 68, "gds_datatype": 21, "layer": "M1" } ],
///   "pins": [ { "name": "A", "kind": "instance", "path": ["U1"], "direction": "input",
///               "layer": "M2", "min": [0, 0], "max": [1000, 1000] } ] }
/// ```
///
/// Every member is optional. A `pin` is as in the
/// [JSON form of the layout](crate::layout::Layout::from_json).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct LayerMap {
    /// The cell to read; without one, the only cell no other references.
    pub cell: Option<String>,
    /// The window `[x0, y0, x1, y1]` in micrometres, rounded to the
    /// database unit; without one, the whole cell.
    pub window_um: Option<[f64; 4]>,
    /// The side of the patch of a port a text binds, in micrometres;
    /// 1.0 when `None`.
    pub pin_patch_um: Option<f64>,
    /// The limit of placed elements and instances; 2^20 when `None`.
    pub expansion_limit: Option<usize>,
    /// The via layers, by the pair their cuts are drawn on.
    pub vias: Vec<ViaMap>,
    /// The label layers.
    pub labels: Vec<LabelMap>,
    /// The fill layers: the pairs whose polygons are floating shapes on
    /// the conductor layer each entry names.
    pub fill: Vec<FillMap>,
    /// The pins the caller supplies, added as they stand.
    pub pins: Vec<Pin>,
}

/// One text of a label layer, once placed.
struct Label {
    text: String,
    direction: crate::spef::Direction,
    layer: String,
    at: Point,
    place: Place,
}

impl Label {
    /// Binds a patch to the metal of the shapes `metal`, those that
    /// contain the label point; `regions` is what its layer merges to.
    fn port(
        self,
        patch_um: f64,
        dbu_um: f64,
        metal: &[usize],
        shapes: &[Shape],
        regions: &mut HashMap<String, Option<LayerRegions>>,
    ) -> Result<Pin, Error> {
        let side = (patch_um / dbu_um).round();
        if !(1.0..=(2 * COORDINATE_LIMIT) as f64).contains(&side) {
            return Err(Error::InvalidPatch {
                pin_patch_um: patch_um,
            });
        }
        let side = side as i64;
        let half = side / 2;
        // A larger patch contains the label in its interior. A one-DBU
        // square has the label at a corner and can face away from the metal.
        let offsets: &[(i64, i64)] = if side == 1 {
            &[(0, 0), (-1, 0), (0, -1), (-1, -1)]
        } else {
            &[(-half, -half)]
        };
        let regions = (side == 1).then(|| {
            regions
                .entry(self.layer.clone())
                .or_insert_with(|| LayerRegions::of(shapes, &self.layer))
        });
        for &(dx, dy) in offsets {
            let min = Point::new(self.at.x + dx, self.at.y + dy);
            let max = Point::new(min.x + side, min.y + side);
            if !in_range(min.x, min.y) || !in_range(max.x, max.y) {
                continue;
            }
            let patch = Patch::Rect { min, max };
            // Shapes that do not merge are refused when the layout is
            // resolved, so any patch serves.
            if regions
                .as_ref()
                .and_then(|regions| regions.as_ref())
                .is_none_or(|regions| regions.lands_only_on(&patch, metal))
            {
                return Ok(Pin {
                    name: self.text,
                    kind: PinKind::Port,
                    direction: self.direction,
                    layer: self.layer,
                    min,
                    max,
                });
            }
        }
        Err(Error::LabelPatchOffMetal {
            place: self.place,
            text: self.text,
        })
    }
}

impl Library {
    pub(crate) fn from_cells(dbu_um: f64, cells: Vec<elements::Cell>) -> Self {
        Self { dbu_um, cells }
    }

    /// Reads a GDSII stream from its bytes.
    ///
    /// # Errors
    ///
    /// An [`Error`] for a stream that is not a well-formed library, as
    /// [Faults](#faults) names them.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, Error> {
        let (db_in_meters, cells) = elements::parse(bytes)?;
        let dbu_um = db_in_meters * UM_PER_M;
        if !(dbu_um.is_finite() && dbu_um > 0.0) {
            return Err(Error::Units { db_in_meters });
        }
        Ok(Self { dbu_um, cells })
    }

    /// Length of one coordinate unit, in micrometres.
    pub fn dbu_um(&self) -> f64 {
        self.dbu_um
    }

    /// The names of the cells, in the order of the stream.
    pub fn cells(&self) -> impl Iterator<Item = &str> {
        self.cells.iter().map(|cell| cell.name.as_str())
    }

    /// The cell to read when the map names none: the only cell no
    /// other cell references.
    ///
    /// # Errors
    ///
    /// [`Error::NoCells`] for a stream without a cell,
    /// [`Error::NoTop`] when every cell is referenced, and
    /// [`Error::AmbiguousTop`] when several are not.
    pub fn top(&self) -> Result<&str, Error> {
        if self.cells.is_empty() {
            return Err(Error::NoCells);
        }
        let referenced: HashSet<&str> = self
            .cells
            .iter()
            .flat_map(|cell| cell.elements.iter())
            .filter_map(|element| match element {
                elements::Element::Reference { name, .. } => Some(name.as_str()),
                _ => None,
            })
            .collect();
        let candidates: Vec<&str> = self
            .cells
            .iter()
            .map(|cell| cell.name.as_str())
            .filter(|name| !referenced.contains(name))
            .collect();
        match candidates.as_slice() {
            [top] => Ok(top),
            [] => Err(Error::NoTop),
            _ => Err(Error::AmbiguousTop {
                candidates: candidates.iter().map(|c| (*c).to_owned()).collect(),
            }),
        }
    }

    /// Reads the cell of the map, or the top cell, into the layout
    /// model against `stackup`.
    ///
    /// # Errors
    ///
    /// An [`Error`] for an unknown cell, a map that names no via layer
    /// of the stackup or repeats a pair, a transform or a path the grid
    /// cannot hold, and every fault of the stream; the warnings of what
    /// is left out come back with the layout.
    pub fn read(&self, stackup: &Stackup, map: &LayerMap) -> Result<Read, Error> {
        let conductors: HashMap<(u32, u32), &str> = stackup
            .conductors
            .iter()
            .map(|layer| ((layer.gds_layer, layer.gds_datatype), layer.name.as_str()))
            .collect();
        let mut vias: HashMap<(u32, u32), usize> = HashMap::new();
        for entry in &map.vias {
            if entry.via >= stackup.vias.len() {
                return Err(Error::UnknownVia { via: entry.via });
            }
            let pair = (entry.gds_layer, entry.gds_datatype);
            if let Some(conductor) = conductors.get(&pair) {
                return Err(Error::ViaOverConductor {
                    gds_layer: pair.0,
                    gds_datatype: pair.1,
                    conductor: (*conductor).to_owned(),
                });
            }
            if vias.insert(pair, entry.via).is_some() {
                return Err(Error::DuplicateViaLayer {
                    gds_layer: pair.0,
                    gds_datatype: pair.1,
                });
            }
        }
        let mut fills: HashMap<(u32, u32), &str> = HashMap::new();
        for (index, entry) in map.fill.iter().enumerate() {
            let Some(layer) = stackup
                .conductors
                .iter()
                .find(|layer| layer.name == entry.layer)
            else {
                return Err(Error::UnknownFillLayer {
                    fill: index,
                    layer: entry.layer.clone(),
                });
            };
            let pair = (entry.gds_layer, entry.gds_datatype);
            if let Some(conductor) = conductors.get(&pair) {
                return Err(Error::FillOverConductor {
                    gds_layer: pair.0,
                    gds_datatype: pair.1,
                    conductor: (*conductor).to_owned(),
                });
            }
            if vias.contains_key(&pair) {
                return Err(Error::FillOverVia {
                    gds_layer: pair.0,
                    gds_datatype: pair.1,
                });
            }
            if fills.insert(pair, layer.name.as_str()).is_some() {
                return Err(Error::DuplicateFillLayer {
                    gds_layer: pair.0,
                    gds_datatype: pair.1,
                });
            }
        }
        let mut labels: HashMap<(u32, u32), crate::spef::Direction> = HashMap::new();
        for entry in &map.labels {
            let pair = (entry.gds_layer, entry.gds_datatype);
            if labels.insert(pair, entry.direction).is_some() {
                return Err(Error::DuplicateLabelLayer {
                    gds_layer: pair.0,
                    gds_datatype: pair.1,
                });
            }
        }
        // The conductor layers a text of GDS layer `l` can name: those
        // drawn or filled on `l`, whatever the datatype, each once.
        let mut text_layers: HashMap<u32, Vec<&str>> = HashMap::new();
        for (&(gds_layer, _), &name) in conductors.iter().chain(&fills) {
            let names = text_layers.entry(gds_layer).or_default();
            if !names.contains(&name) {
                names.push(name);
            }
        }
        let window = match map.window_um {
            None => None,
            Some(window) => {
                let [x0, y0, x1, y1] = window;
                let valid = window.iter().all(|v| v.is_finite()) && x0 < x1 && y0 < y1;
                if !valid {
                    return Err(Error::InvalidWindow { window_um: window });
                }
                let unit = |um: f64| i128::from((um / self.dbu_um).round() as i64);
                Some((unit(x0), unit(y0), unit(x1), unit(y1)))
            }
        };
        let top = match &map.cell {
            Some(name) => self
                .cells
                .iter()
                .position(|cell| &cell.name == name)
                .ok_or_else(|| Error::UnknownCell { name: name.clone() })?,
            None => {
                let top = self.top()?;
                self.cells
                    .iter()
                    .position(|cell| cell.name == top)
                    .expect("the top cell")
            }
        };
        let placed = flatten::flatten(
            &self.cells,
            top,
            window,
            map.expansion_limit.unwrap_or(EXPANSION_LIMIT),
        )?;

        let mut shapes = Vec::new();
        let mut cuts = Vec::new();
        let mut texts = Vec::new();
        let mut unmapped: BTreeMap<(u32, u32), (usize, usize)> = BTreeMap::new();
        let mut nodes = 0_usize;
        for placed in placed {
            match placed.kind {
                flatten::PlacedKind::Polygon {
                    layer,
                    datatype,
                    outline,
                    round,
                } => {
                    let pair = (layer, datatype);
                    if let Some(name) = conductors.get(&pair) {
                        shapes.push(Shape {
                            layer: (*name).to_owned(),
                            net: None,
                            floating: false,
                            outline,
                            holes: Vec::new(),
                        });
                    } else if let Some(layer) = fills.get(&pair) {
                        shapes.push(Shape {
                            layer: (*layer).to_owned(),
                            net: None,
                            floating: true,
                            outline,
                            holes: Vec::new(),
                        });
                    } else if let Some(&via) = vias.get(&pair) {
                        let (x0, y0, x1, y1) = extent(&outline);
                        if (x0 + x1) % 2 != 0 || (y0 + y1) % 2 != 0 {
                            return Err(Error::HalfUnitCut {
                                place: placed.place,
                            });
                        }
                        let width_um = stackup.vias[via].cut_width_um;
                        // The extent of a circle is its diameter both ways.
                        let fits = if round {
                            is_width(i128::from(x1) - i128::from(x0), width_um, self.dbu_um)
                        } else {
                            is_square(&outline, width_um, self.dbu_um)
                        };
                        if !fits {
                            return Err(Error::CutFootprint {
                                place: placed.place,
                                cut_width_um: width_um,
                            });
                        }
                        cuts.push(Cut {
                            via,
                            centre: Point::new((x0 + x1) / 2, (y0 + y1) / 2),
                        });
                    } else {
                        unmapped.entry(pair).or_default().0 += 1;
                    }
                }
                flatten::PlacedKind::Text {
                    layer,
                    texttype,
                    at,
                    text,
                } => {
                    let pair = (layer, texttype);
                    let named = labels.get(&pair).copied();
                    let under = text_layers.get(&layer).map(Vec::as_slice);
                    match (named, under) {
                        (Some(direction), Some([conductor])) => texts.push(Label {
                            text,
                            direction,
                            layer: (*conductor).to_owned(),
                            at,
                            place: placed.place,
                        }),
                        (Some(_), Some(_)) => {
                            return Err(Error::AmbiguousLabelLayer { gds_layer: layer });
                        }
                        _ => {
                            unmapped.entry(pair).or_default().1 += 1;
                        }
                    }
                }
                flatten::PlacedKind::Node => nodes += 1,
            }
        }

        // The pins of the caller are kept as they stand, those within
        // the window.
        let mut pins: Vec<Pin> = map
            .pins
            .iter()
            .filter(|pin| {
                flatten::Extent::of_corners(
                    pin.min.x.min(pin.max.x),
                    pin.min.y.min(pin.max.y),
                    pin.min.x.max(pin.max.x),
                    pin.min.y.max(pin.max.y),
                )
                .within(window)
            })
            .cloned()
            .collect();
        // By node name: a port and a pin of an instance of one name are
        // two terminals.
        let mut bound: HashSet<String> = pins.iter().map(Pin::node_name).collect();
        let mut warnings = Vec::new();
        let mut lost = Vec::new();
        // The texts whose name a pin of the map already takes.
        let given: HashSet<String> = bound.clone();
        let mut taken = Vec::new();
        let mut regions = HashMap::new();
        let patch_um = map.pin_patch_um.unwrap_or(PIN_PATCH_UM);
        for label in texts {
            let mut metal = Vec::new();
            for (index, shape) in shapes.iter_mut().enumerate() {
                if shape.layer != label.layer || !contains(&shape.outline, label.at) {
                    continue;
                }
                match &shape.net {
                    Some(name) if name != &label.text => {
                        return Err(Error::Short {
                            place: label.place,
                            first: name.clone(),
                            second: label.text,
                        });
                    }
                    Some(_) => {}
                    None => shape.net = Some(label.text.clone()),
                }
                metal.push(index);
            }
            if metal.is_empty() {
                lost.push(Warning::LabelOffMetal {
                    text: label.text,
                    layer: label.layer,
                    at: label.at,
                });
                continue;
            }
            if given.contains(&label.text) {
                taken.push((label.place, label.text));
            } else if bound.insert(label.text.clone()) {
                pins.push(label.port(patch_um, self.dbu_um, &metal, &shapes, &mut regions)?);
            }
        }
        for ((gds_layer, gds_datatype), (polygons, texts)) in unmapped {
            warnings.push(Warning::UnmappedLayer {
                gds_layer,
                gds_datatype,
                polygons,
                texts,
            });
        }
        if nodes > 0 {
            warnings.push(Warning::Nodes { count: nodes });
        }
        warnings.extend(lost);
        let layout = Layout {
            dbu_um: self.dbu_um,
            shapes,
            cuts,
            pins,
        };
        check_taken(&layout, stackup, taken)?;
        Ok(Read { layout, warnings })
    }
}

/// Checks that each text of `taken` names the net the pin of the map of
/// its name lands on: the pin stands for the text, so it must not move
/// the name to other metal. A layout that does not resolve is left to
/// [`Layout::resolve`] to report.
fn check_taken(
    layout: &Layout,
    stackup: &Stackup,
    taken: Vec<(Place, String)>,
) -> Result<(), Error> {
    if taken.is_empty() {
        return Ok(());
    }
    let Ok(nets) = layout.resolve(stackup) else {
        return Ok(());
    };
    let net_of: HashMap<String, &str> = nets
        .nets()
        .iter()
        .flat_map(|net| {
            net.regions
                .iter()
                .flat_map(|region| region.pins.iter())
                .map(move |pin| (pin.node_name(), net.name.as_str()))
        })
        .collect();
    for (place, text) in taken {
        if net_of.get(&text).is_some_and(|&net| net != text) {
            return Err(Error::PortConflict { place, text });
        }
    }
    Ok(())
}

/// The extent of a ring, `(x0, y0, x1, y1)`.
fn extent(outline: &[Point]) -> (i64, i64, i64, i64) {
    outline.iter().fold(
        (i64::MAX, i64::MAX, i64::MIN, i64::MIN),
        |(x0, y0, x1, y1), p| (x0.min(p.x), y0.min(p.y), x1.max(p.x), y1.max(p.y)),
    )
}

/// Whether the simple ring `outline` is a square of side `width_um`
/// micrometres on a database unit of `dbu_um` micrometres, its sides
/// parallel to the axes: it fills its extent, and the extent is that
/// square.
fn is_square(outline: &[Point], width_um: f64, dbu_um: f64) -> bool {
    let (x0, y0, x1, y1) = extent(outline);
    let (width, height) = (i128::from(x1 - x0), i128::from(y1 - y0));
    // Twice the area, by the shoelace from the lowest corner.
    let doubled: i128 = outline
        .iter()
        .zip(outline.iter().cycle().skip(1))
        .map(|(a, b)| {
            i128::from(a.x - x0) * i128::from(b.y - y0)
                - i128::from(b.x - x0) * i128::from(a.y - y0)
        })
        .sum();
    width == height && doubled.abs() == 2 * width * height && is_width(width, width_um, dbu_um)
}

/// Whether `units` database units of `dbu_um` micrometres are `width_um`.
fn is_width(units: i128, width_um: f64, dbu_um: f64) -> bool {
    // Keep the conversion tolerance below half a database unit so that
    // distinct integer widths cannot both match on a fine grid.
    let tolerance = (width_um * 1e-9).min(dbu_um * 0.25);
    (units as f64 * dbu_um - width_um).abs() <= tolerance
}

/// Whether `p` lies in the simple ring `outline`, its boundary included.
fn contains(outline: &[Point], p: Point) -> bool {
    let mut inside = false;
    let last = outline.len() - 1;
    for pair in 0..outline.len() {
        let (a, b) = (
            outline[pair],
            outline[if pair == last { 0 } else { pair + 1 }],
        );
        let cross = i128::from(b.x - a.x) * i128::from(p.y - a.y)
            - i128::from(b.y - a.y) * i128::from(p.x - a.x);
        if cross == 0
            && p.x >= a.x.min(b.x)
            && p.x <= a.x.max(b.x)
            && p.y >= a.y.min(b.y)
            && p.y <= a.y.max(b.y)
        {
            return true;
        }
        if (a.y > p.y) != (b.y > p.y) {
            let (num, den) = (
                i128::from(p.y - a.y) * i128::from(b.x - a.x),
                i128::from(b.y - a.y),
            );
            let rhs = den * i128::from(p.x - a.x);
            if (num > rhs) == (den > 0) {
                inside = !inside;
            }
        }
    }
    inside
}
