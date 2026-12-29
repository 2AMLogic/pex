//! A DEF 5.8 design with its LEF 5.8 library, read into the
//! [layout model](crate::layout) against a stackup.
//!
//! # The reader
//!
//! The files are parsed by `ariadne-pnr`, the place-and-route engine's
//! LEF/DEF reader, from its crates.io release: [`Library::parse`] reads
//! the technology LEF, [`Library::load_cells`] adds a cell LEF, and
//! [`Design::parse`] reads the DEF and checks it against the library,
//! every component model, layer and via declared, and the DEF and LEF
//! at one database scale. What this module adds is the geometry: the
//! routes, vias and pins of the DEF, and the pin `PORT` geometry of the
//! LEF macros, resolved into the shapes, cuts and pins of the model,
//! each LEF layer by the conductor of the stackup of that name.
//!
//! # Layers and vias
//!
//! A LEF layer takes the conductor layer of the stackup of the same
//! name, whatever its `gds_layer`: the stackup gives the layer its
//! height, thickness, sheet resistance and etch bias, and the LEF
//! `RESISTANCE`, `CAPACITANCE` and `THICKNESS` statements are read past
//! ([`Warning::Omitted`]). Geometry on a layer the stackup does not
//! have is [`Error::UnknownLayer`], naming where it is drawn.
//!
//! A via named in a route is a `VIAS` entry of the DEF or a `VIA` of
//! the LEF. Its shapes on its conductor layers are metal of the net, the
//! enclosures; each of its shapes on a cut layer is one cut, and must be
//! a square of the `cut_width_um` of the via layer of the stackup that
//! joins the via's conductor below that cut layer to the one above it
//! ([`Error::CutFootprint`], [`Error::UnknownVia`]). A via holds a cut
//! between each conductor of its shapes and the next in the stack
//! ([`Error::ViaWithoutCut`]). Each cut must overlap its placed via's
//! enclosure on both conductors ([`Error::ViaCutOffEnclosure`]). A generated via
//! (`VIARULE` in the DEF) is expanded into its array of cuts, `ROWCOL`
//! rows by columns of `CUTSIZE` at `CUTSPACING`, centred on `ORIGIN`,
//! and its two enclosure rectangles, `ENCLOSURE` beyond the array and
//! moved by `OFFSET`. A via's orientation turns its shapes about its
//! centre. A via that spans two cut layers is a cut of each via layer.
//!
//! # Wiring
//!
//! A wire of a `NETS` or `SPECIALNETS` route is the metal between two
//! consecutive points of a path: horizontal or vertical, of the layer's
//! `WIDTH`, or under `TAPERRULE` or the net's `+ NONDEFAULTRULE`, of that
//! rule's `WIDTH` for the layer. A special wire states its width. A wire
//! reaches past each end by its point's extension when the point states
//! one, else by half its width, or by the rule's `WIREEXTENSION`; a
//! special wire by nothing, and a square fills each of its bends; a bend
//! with an arm shorter than half the width is [`Error::Unsupported`]. The
//! extension at a point with a via belongs to the wire arriving there;
//! the wire leaving is on the via's other layer. A `RECT` patch is metal
//! about its point, on the layer after the point's vias. The width must
//! be even in database units ([`Error::OddWireWidth`]): half of an odd
//! width is no database point.
//!
//! # Pins
//!
//! A `PINS` entry is a port of the design: every `RECT` and `POLYGON` of
//! its ports is metal of its net, turned by the port's orientation and
//! moved to its location, and the first rectangle is the terminal
//! ([`PinKind::Port`]); a pin without a rectangle is
//! [`Error::PinWithoutRectangle`]. A pin that states no `DIRECTION` is
//! `inout`.
//!
//! A `( compName pinName )` connection, or `( * pinName )` for every
//! component whose cell has the pin and no net names outright, is a pin
//! of an instance: the `PORT`
//! geometry of the cell's pin in the LEF, placed as the component is,
//! turned and mirrored by its orientation about the cell's lower-left
//! corner, `ORIGIN` added, then moved to the component's location; the
//! first rectangle is the terminal, named `compName:pinName` as a SPEF
//! file writes it. A connection that names no placed component pin is
//! [`Error::UnknownPin`], as is a `*` pin that no component's cell has; a
//! `( PIN name )` on another net than `PINS` gives it is
//! [`Error::PinNetMismatch`]. The pins of a component that no net connects
//! add no metal.
//!
//! Nothing else is read: `BLOCKAGES`, `OBS`, rows, tracks, sites and
//! regions are not metal. Masks on a via, the `SPACING` and
//! `DESIGNRULEWIDTH` of a pin shape and a wire's `USE` change no
//! geometry.
//!
//! # Names
//!
//! A `\\` in a DEF name escapes the character after it, and is not part
//! of the name of a net, a port or an instance in the layout. The
//! `DIVIDERCHAR` separates the levels of an instance path only where it
//! is not escaped. A net or port name with an unescaped divider is a
//! hierarchical name, which the model, holding one level for a net,
//! cannot represent: it is [`Error::HierarchicalName`]. The bus
//! delimiters are those a SPEF file declares here, `BUSBITCHARS "[]"`,
//! the default; others are [`Error::BusBitChars`]. Connections compare
//! the decoded names of pins, instances and nets. Two declarations
//! that differ only in their escapes are [`Error::AmbiguousName`].
//! Errors and warnings name things as the DEF spells them.
//!
//! # Faults
//!
//! A file that is not well-formed, a construct the reader refuses and a
//! design that does not match its library are the diagnostic of
//! `ariadne-pnr` with its byte span ([`Error::Lef`], [`Error::Def`]).
//! A construct outside the subset above, a non-manhattan wire, a polygon
//! cut, a cut pattern, is [`Error::Unsupported`], naming where it is.
//! An unresolved layer, via or pin reference, and geometry the model
//! cannot hold, an odd width, a cut of another size or off its centre, a
//! coordinate beyond `2^40`, is an [`Error`] naming the construct and
//! where it occurs. What is left out without being a fault is a
//! [`Warning`], returned with the layout.
//!
//! # Example
//!
//! The committed fixture, four signal nets and a supply on two layers
//! between three placements of a cell, read with its library and stackup:
//!
//! ```
//! use pex::def::{Design, Library};
//! use pex::stackup::Stackup;
//!
//! let mut library = Library::parse(include_str!("../tests/fixtures/routed.lef")).unwrap();
//! library.load_cells(include_str!("../tests/fixtures/routed-cells.lef")).unwrap();
//! let design = Design::parse(include_str!("../tests/fixtures/routed.def"), &library).unwrap();
//! assert_eq!(design.name(), "routed");
//! let stackup = Stackup::from_toml(include_str!("../tests/fixtures/routed-stackup.toml")).unwrap();
//! let read = design.read(&stackup).unwrap();
//! assert_eq!(read.layout.dbu_um, 0.001);
//! // The pin `A` of the cell, lower left in its LEF, lies where each
//! // placement puts it: turned with `W`, mirrored with `FS`.
//! let pin = |component: &str| {
//!     read.layout
//!         .pins
//!         .iter()
//!         .find(|pin| pin.node_name() == format!("{component}:A"))
//!         .unwrap()
//!         .clone()
//! };
//! assert_eq!((pin("U1").min.x, pin("U1").min.y), (100, 300));
//! assert_eq!((pin("U2").min.x, pin("U2").min.y), (3500, 100));
//! assert_eq!((pin("U3").min.x, pin("U3").min.y), (6100, 500));
//! let nets = read.layout.resolve(&stackup).unwrap();
//! assert_eq!(
//!     nets.nets().iter().map(|net| net.name.as_str()).collect::<Vec<_>>(),
//!     ["in", "mid", "out", "out3", "vdd"]
//! );
//! assert_eq!(read.layout.cuts.len(), 11);
//! assert_eq!(read.warnings.len(), 1);
//! ```

use std::collections::HashMap;
use std::fmt;

use ariadne_pnr::def::{self, Net};
use ariadne_pnr::diagnostic::Diagnostic;
use ariadne_pnr::lef::{self, Omissions};

use crate::layout::{Cut, Layout, Pin, Shape};
use crate::resistance::{self, Point, RegionError, COORDINATE_LIMIT};
use crate::stackup::{Stackup, ViaLayer};

mod names;
mod pins;
mod vias;
mod wires;

pub use ariadne_pnr::lef::OmissionInput;

/// A LEF 5.8 library: the technology file and every cell file loaded
/// into it, as `ariadne-pnr` reads them.
#[derive(Debug, Clone)]
pub struct Library {
    technology: lef::Technology,
}

/// A DEF 5.8 design checked against a [`Library`], which it keeps: the
/// design is read with the library it was checked against and no other.
#[derive(Debug, Clone)]
pub struct Design {
    design: def::Design,
    technology: lef::Technology,
}

/// What [`Design::read`] returns: the layout, and the warnings of what
/// was left out.
#[derive(Debug, Clone, PartialEq)]
pub struct Read {
    /// The layout in the frame of the design, in DEF database units.
    pub layout: Layout,
    /// What was left out, each by name.
    pub warnings: Vec<Warning>,
}

/// What the design holds that the model takes neither.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Warning {
    /// LEF statements the reader consumed without modelling them, by
    /// keyword in order of first use: the electrical values come from
    /// the stackup.
    Omitted {
        /// How many statements.
        statements: usize,
        /// The keywords, each once.
        keywords: Vec<&'static str>,
    },
    /// A top-level pin with no shape, so no metal and no terminal.
    PortWithoutGeometry {
        /// The pin.
        pin: String,
        /// Its net.
        net: String,
    },
    /// A `( PIN name )` connection of a net that names no pin of `PINS`.
    NoPort {
        /// The net.
        net: String,
        /// The name it connects.
        pin: String,
    },
}

impl fmt::Display for Warning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Omitted {
                statements,
                keywords,
            } => write!(
                f,
                "{statements} LEF statements are not modelled, none of them a shape: {}; the \
                 electrical values come from the stackup",
                keywords
                    .iter()
                    .map(|k| format!("`{k}`"))
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
            Self::PortWithoutGeometry { pin, net } => {
                write!(
                    f,
                    "pin `{pin}` of net `{net}` has no shape: it adds no metal"
                )
            }
            Self::NoPort { net, pin } => {
                write!(
                    f,
                    "net `{net}` connects pin `{pin}`, which `PINS` does not define"
                )
            }
        }
    }
}

/// Where in the design a construct is.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Place {
    /// A wire of the net on the layer, at a route point.
    Wire {
        /// The net.
        net: String,
        /// The layer.
        layer: String,
        /// The point.
        at: (i64, i64),
    },
    /// A via of the net at the point.
    Via {
        /// The net.
        net: String,
        /// The via.
        via: String,
        /// The point.
        at: (i64, i64),
    },
    /// A shape of the top-level pin on the layer.
    Port {
        /// The pin.
        pin: String,
        /// The layer.
        layer: String,
    },
    /// A shape of the pin of the component on the layer.
    Pin {
        /// The component and the pin, `compName:pinName`.
        pin: String,
        /// The layer.
        layer: String,
    },
}

impl fmt::Display for Place {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Wire { net, layer, at } => {
                write!(
                    f,
                    "the wire of net `{net}` on `{layer}` at ({}, {})",
                    at.0, at.1
                )
            }
            Self::Via { net, via, at } => {
                write!(f, "via `{via}` of net `{net}` at ({}, {})", at.0, at.1)
            }
            Self::Port { pin, layer } => write!(f, "a shape of pin `{pin}` on `{layer}`"),
            Self::Pin { pin, layer } => write!(f, "a shape of `{pin}` on `{layer}`"),
        }
    }
}

/// Why a design was not read into the model.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// The LEF library is not well-formed.
    Lef(Diagnostic),
    /// The DEF design is not well-formed, or does not match its library.
    Def(Diagnostic),
    /// The DEF states no `UNITS DISTANCE MICRONS`.
    NoUnits,
    /// Geometry on a layer that is no conductor of the stackup.
    UnknownLayer {
        /// The LEF layer.
        layer: String,
        /// Where it is drawn.
        at: Place,
    },
    /// A via whose cut layer has no via layer of the stackup between
    /// the conductors of the via about it.
    UnknownVia {
        /// The conductor below.
        lower: String,
        /// The conductor above.
        upper: String,
        /// Where it is placed.
        at: Place,
    },
    /// A via whose cut layer has two or more via layers of the stackup
    /// between the conductors of the via about it.
    AmbiguousVia {
        /// The via layers of the stackup, `lower-upper` each.
        candidates: Box<[String]>,
        /// Where it is placed.
        at: Place,
    },
    /// A generated via whose `LAYERS` name a layer that cannot take its
    /// place in the stack.
    ViaLayerRole {
        /// The LEF layer.
        layer: String,
        /// The place it is named for.
        role: &'static str,
        /// Where the via is placed.
        at: Place,
    },
    /// A net or port name of more than one hierarchical level.
    HierarchicalName {
        /// The name, as the DEF spells it.
        name: String,
        /// The `DIVIDERCHAR` of the design.
        divider: char,
    },
    /// `BUSBITCHARS` other than `[]`.
    BusBitChars {
        /// The left delimiter.
        open: char,
        /// The right delimiter.
        close: char,
    },
    /// A via with no cut between two of its conductors that are next to
    /// each other in the stack, so nothing joins them there.
    ViaWithoutCut {
        /// The conductor below.
        lower: String,
        /// The conductor above.
        upper: String,
        /// Where it is placed.
        at: Place,
    },
    /// An invalid metal enclosure of a via.
    InvalidViaEnclosure {
        /// The conductor of the enclosure.
        layer: String,
        /// The fault in its outline.
        source: Box<RegionError>,
        /// Where the via is placed.
        at: Place,
    },
    /// A cut that does not land on its via's metal on one conductor.
    ViaCutOffEnclosure {
        /// The conductor whose enclosure the cut misses.
        layer: String,
        /// The cut centre in database units.
        centre: Point,
        /// Where the via is placed.
        at: Place,
    },
    /// Two declarations of a name that differ only in their escapes.
    AmbiguousName {
        /// One name, as the DEF spells it.
        first: String,
        /// The other.
        second: String,
    },
    /// A wire under a nondefault rule the DEF does not define.
    UnknownRule {
        /// The rule.
        rule: String,
        /// The net.
        net: String,
        /// The layer of the wire.
        layer: String,
    },
    /// A connection that names no placed pin of a component.
    UnknownPin {
        /// The component.
        component: String,
        /// The pin.
        pin: String,
        /// The net that connects it.
        net: String,
        /// What is missing.
        why: &'static str,
    },
    /// A net connects a pin of `PINS` that is declared on another net.
    PinNetMismatch {
        /// The pin.
        pin: String,
        /// The net `PINS` gives it.
        declared: String,
        /// The net that connects it.
        net: String,
    },
    /// A construct outside the subset read.
    Unsupported {
        /// The construct.
        what: &'static str,
        /// Where it is.
        at: Place,
    },
    /// A wire whose width is odd in database units: half of it is no
    /// database point.
    OddWireWidth {
        /// The net.
        net: String,
        /// The layer.
        layer: String,
        /// The width in database units.
        width: i64,
    },
    /// A wire whose width is not positive.
    NonPositiveWireWidth {
        /// The net.
        net: String,
        /// The layer.
        layer: String,
        /// The width in database units.
        width: i64,
    },
    /// A cut that is not the square of its via layer's cut width.
    CutFootprint {
        /// The via layer of the stackup, `lower-upper`.
        via: String,
        /// Its `cut_width_um`.
        cut_width_um: f64,
        /// The cut found, width and height in database units.
        found: (i64, i64),
        /// Where it is placed.
        at: Place,
    },
    /// A cut whose centre is no database point.
    HalfUnitCut {
        /// Where it is placed.
        at: Place,
    },
    /// A coordinate beyond the `2^40` limit.
    Coordinate {
        /// Its magnitude.
        value: i128,
        /// Where it is.
        at: Place,
    },
    /// A pin with no rectangle for its terminal.
    PinWithoutRectangle {
        /// The pin, `compName:pinName` for a pin of an instance.
        pin: String,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Lef(diagnostic) => write!(f, "the LEF library cannot be read: {diagnostic}"),
            Self::Def(diagnostic) => write!(f, "the DEF design cannot be read: {diagnostic}"),
            Self::NoUnits => write!(
                f,
                "the DEF design states no UNITS DISTANCE MICRONS: its coordinates have no length"
            ),
            Self::UnknownLayer { layer, at } => {
                write!(f, "{at} is on `{layer}`, no conductor layer of the stackup")
            }
            Self::UnknownVia { lower, upper, at } => write!(
                f,
                "{at} joins `{lower}` and `{upper}`, which is no via layer of the stackup"
            ),
            Self::AmbiguousVia { candidates, at } => write!(
                f,
                "{at} joins two conductors with {} via layers of the stackup between them, {}: \
                 the stackup is to hold one",
                candidates.len(),
                candidates
                    .iter()
                    .map(|c| format!("`{c}`"))
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
            Self::ViaLayerRole { layer, role, at } => write!(
                f,
                "{at} is generated with `{layer}` as its {role}, which that LEF layer cannot be: \
                 `LAYERS` names a conductor, a cut layer above it and a conductor above that"
            ),
            Self::AmbiguousName { first, second } => write!(
                f,
                "names `{first}` and `{second}` differ only in their escapes: \
                 the model cannot tell them apart"
            ),
            Self::HierarchicalName { name, divider } => write!(
                f,
                "net or port name `{name}` is hierarchical at the divider `{divider}`: the model \
                 holds one level for a net"
            ),
            Self::BusBitChars { open, close } => write!(
                f,
                "the DEF design states BUSBITCHARS \"{open}{close}\": only \"[]\" is read"
            ),
            Self::ViaWithoutCut { lower, upper, at } => {
                write!(f, "{at} has no cut joining `{lower}` and `{upper}`")
            }
            Self::InvalidViaEnclosure { layer, source, at } => write!(
                f,
                "{at} has an invalid enclosure on `{layer}`: {}",
                resistance::Error::from(**source)
            ),
            Self::ViaCutOffEnclosure { layer, centre, at } => write!(
                f,
                "{at} has a cut centred at ({}, {}) that does not overlap its enclosure on `{layer}`",
                centre.x, centre.y,
            ),
            Self::UnknownRule { rule, net, layer } => write!(
                f,
                "net `{net}` routes on `{layer}` under nondefault rule `{rule}`, which the DEF \
                 does not define"
            ),
            Self::UnknownPin {
                component,
                pin,
                net,
                why,
            } => write!(
                f,
                "net `{net}` connects pin `{pin}` of component `{component}`, but {why}"
            ),
            Self::PinNetMismatch { pin, declared, net } => write!(
                f,
                "net `{net}` connects pin `{pin}`, which `PINS` puts on net `{declared}`"
            ),
            Self::Unsupported { what, at } => write!(f, "{at} is {what}, outside the subset read"),
            Self::OddWireWidth { net, layer, width } => write!(
                f,
                "net `{net}` routes on `{layer}` at a width of {width} database units, odd: \
                 half of it is no database point"
            ),
            Self::NonPositiveWireWidth { net, layer, width } => write!(
                f,
                "net `{net}` routes on `{layer}` at a width of {width} database units"
            ),
            Self::CutFootprint {
                via,
                cut_width_um,
                found,
                at,
            } => write!(
                f,
                "{at} has a cut of {} by {} database units, not the square of {cut_width_um} \
                 micrometres of via layer `{via}`",
                found.0, found.1
            ),
            Self::HalfUnitCut { at } => {
                write!(f, "{at} has a cut whose centre is no database point")
            }
            Self::Coordinate { value, at } => write!(
                f,
                "{at} has a coordinate of magnitude {value}, beyond the 2^40 limit"
            ),
            Self::PinWithoutRectangle { pin } => write!(
                f,
                "pin `{pin}` has no rectangle for its terminal: a polygon is metal alone"
            ),
        }
    }
}

impl std::error::Error for Error {}

impl Library {
    /// Reads a technology LEF 5.8 file.
    ///
    /// # Errors
    ///
    /// [`Error::Lef`] with the diagnostic of `ariadne-pnr` for a file
    /// that is not a well-formed library.
    pub fn parse(source: &str) -> Result<Self, Error> {
        lef::parse(source)
            .map(|technology| Self { technology })
            .map_err(Error::Lef)
    }

    /// Adds the macros of a cell LEF 5.8 file to the library.
    ///
    /// # Errors
    ///
    /// [`Error::Lef`] with the diagnostic of `ariadne-pnr`; the library
    /// is then unchanged.
    pub fn load_cells(&mut self, source: &str) -> Result<Omissions, Error> {
        lef::load_cells(source, &mut self.technology).map_err(Error::Lef)
    }

    /// Database units per micron of the library.
    pub fn dbu_per_micron(&self) -> i64 {
        self.technology.scale.dbu_per_micron()
    }

    /// The names of the macros, in declaration order.
    pub fn macros(&self) -> impl Iterator<Item = &str> {
        self.technology
            .macros
            .iter()
            .map(|macro_| macro_.name.as_str())
    }

    /// The LEF statements the reader consumed without modelling them.
    pub fn omitted(&self) -> &Omissions {
        &self.technology.omitted
    }
}

impl Design {
    /// Reads a DEF 5.8 design and checks it against `library`: the
    /// database scales agree, and every component model, layer, via and
    /// via rule the DEF names is declared.
    ///
    /// # Errors
    ///
    /// [`Error::Def`] with the diagnostic of `ariadne-pnr`, at the DEF
    /// token at fault.
    pub fn parse(source: &str, library: &Library) -> Result<Self, Error> {
        def::validate(source, &library.technology)
            .map(|design| Self {
                design,
                technology: library.technology.clone(),
            })
            .map_err(Error::Def)
    }

    /// The name of the design, its `DESIGN` statement.
    pub fn name(&self) -> &str {
        &self.design.name
    }

    /// Database units per micron of the design, `None` when it states
    /// no `UNITS`.
    pub fn dbu_per_micron(&self) -> Option<i64> {
        self.design.scale.map(|scale| scale.dbu_per_micron())
    }

    /// Reads the routes, vias and pins of the design into the layout
    /// model against `stackup`, with the library it was parsed with.
    ///
    /// # Errors
    ///
    /// An [`Error`] for an unresolved layer, via, rule or pin, for a
    /// construct outside the subset, and for geometry the grid cannot
    /// hold; the warnings of what is left out come back with the layout.
    pub fn read(&self, stackup: &Stackup) -> Result<Read, Error> {
        // The scales agree: [`Design::parse`] checked them.
        let scale = self.design.scale.ok_or(Error::NoUnits)?;
        let (open, close) = self.design.busbit_chars;
        if (open, close) != ('[', ']') {
            return Err(Error::BusBitChars { open, close });
        }
        let conductors: HashMap<&str, usize> = stackup
            .conductors
            .iter()
            .enumerate()
            .map(|(index, layer)| (layer.name.as_str(), index))
            .collect();
        let mut reader = Reader {
            technology: &self.technology,
            design: &self.design,
            stackup,
            dbu_um: 1.0 / scale.dbu_per_micron() as f64,
            conductors,
            shapes: Vec::new(),
            cuts: Vec::new(),
            pins: Vec::new(),
            warnings: Vec::new(),
        };
        for (net, special) in self.records() {
            wires::route(&mut reader, net, special)?;
        }
        let ports = pins::ports(&mut reader)?;
        pins::connections(&mut reader, &ports)?;
        names::decode_nets(&mut reader)?;
        let omitted = &reader.technology.omitted;
        if omitted.statements() > 0 {
            let mut keywords: Vec<&'static str> = Vec::new();
            for kind in omitted.kinds() {
                if !keywords.contains(&kind.keyword) {
                    keywords.push(kind.keyword);
                }
            }
            reader.warnings.push(Warning::Omitted {
                statements: omitted.statements(),
                keywords,
            });
        }
        Ok(Read {
            layout: Layout {
                dbu_um: reader.dbu_um,
                shapes: reader.shapes,
                cuts: reader.cuts,
                pins: reader.pins,
            },
            warnings: reader.warnings,
        })
    }

    /// The net records of the design with their section: `NETS` then
    /// `SPECIALNETS`.
    fn records(&self) -> impl Iterator<Item = (&Net, bool)> {
        self.design
            .nets
            .iter()
            .map(|net| (net, false))
            .chain(self.design.special_nets.iter().map(|net| (net, true)))
    }
}

/// An axis-aligned rectangle by its corners, in database units of any
/// width.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Rect {
    min: (i128, i128),
    max: (i128, i128),
}

impl Rect {
    /// The rectangle of the two corners, in either order.
    pub(crate) fn new(a: (i128, i128), b: (i128, i128)) -> Self {
        Self {
            min: (a.0.min(b.0), a.1.min(b.1)),
            max: (a.0.max(b.0), a.1.max(b.1)),
        }
    }

    /// Whether the rectangle covers database points.
    pub(crate) fn is_empty(&self) -> bool {
        self.min.0 >= self.max.0 || self.min.1 >= self.max.1
    }

    /// The corners as database points, checked against the limit.
    pub(crate) fn corners(&self, at: &Place) -> Result<(Point, Point), Error> {
        Ok((checked(self.min, at)?, checked(self.max, at)?))
    }
}

/// The database point of `(x, y)`, within the engines' limit.
pub(crate) fn checked((x, y): (i128, i128), at: &Place) -> Result<Point, Error> {
    let value = x.abs().max(y.abs());
    let fits = value <= i128::from(COORDINATE_LIMIT);
    if !fits {
        return Err(Error::Coordinate {
            value,
            at: at.clone(),
        });
    }
    Ok(Point::new(x as i64, y as i64))
}

/// The sources, the stackup and the model as it fills, shared by the
/// sub-readers.
struct Reader<'a> {
    technology: &'a lef::Technology,
    design: &'a def::Design,
    stackup: &'a Stackup,
    dbu_um: f64,
    /// The conductor of the stackup of each layer name.
    conductors: HashMap<&'a str, usize>,
    shapes: Vec<Shape>,
    cuts: Vec<Cut>,
    pins: Vec<Pin>,
    warnings: Vec<Warning>,
}

impl Reader<'_> {
    /// Adds the rectangle as metal of `net` on `layer`, a conductor of
    /// the stackup; an empty rectangle adds nothing.
    fn rect(&mut self, layer: &str, net: &str, rect: Rect, at: &Place) -> Result<(), Error> {
        if rect.is_empty() {
            return Ok(());
        }
        let (min, max) = rect.corners(at)?;
        let conductor = self.conductor(layer, at)?;
        self.shapes.push(Shape {
            layer: conductor.to_owned(),
            net: Some(net.to_owned()),
            floating: false,
            outline: vec![
                Point::new(min.x, min.y),
                Point::new(max.x, min.y),
                Point::new(max.x, max.y),
                Point::new(min.x, max.y),
            ],
            holes: Vec::new(),
        });
        Ok(())
    }

    /// Adds the ring as metal of `net` on `layer`: a repeated vertex
    /// and a closing one are dropped, and the model checks the rest.
    fn polygon(
        &mut self,
        layer: &str,
        net: &str,
        points: &[(i128, i128)],
        at: &Place,
    ) -> Result<(), Error> {
        let conductor = self.conductor(layer, at)?;
        let mut outline: Vec<Point> = Vec::with_capacity(points.len());
        for &point in points {
            let point = checked(point, at)?;
            if outline.last() != Some(&point) {
                outline.push(point);
            }
        }
        if outline.len() > 1 && outline[0] == outline[outline.len() - 1] {
            outline.pop();
        }
        if outline.len() < 3 {
            return Ok(());
        }
        self.shapes.push(Shape {
            layer: conductor.to_owned(),
            net: Some(net.to_owned()),
            floating: false,
            outline,
            holes: Vec::new(),
        });
        Ok(())
    }

    /// The name of the conductor of the stackup of `layer`.
    fn conductor<'a>(&'a self, layer: &str, at: &Place) -> Result<&'a str, Error> {
        self.conductors
            .get_key_value(layer)
            .map(|(name, _)| *name)
            .ok_or_else(|| Error::UnknownLayer {
                layer: layer.to_owned(),
                at: at.clone(),
            })
    }

    /// The LEF layer of the name.
    fn lef_layer(&self, layer: &str) -> Option<&lef::Layer> {
        self.technology
            .layers
            .iter()
            .find(|candidate| candidate.name == layer)
    }

    /// The via layer of the stackup that joins `lower` and `upper`, with
    /// its index in the stackup.
    fn via_layer(&self, lower: &str, upper: &str, at: &Place) -> Result<(usize, &ViaLayer), Error> {
        let mut found = self.stackup.vias.iter().enumerate().filter(|(_, via)| {
            (via.lower == lower && via.upper == upper) || (via.lower == upper && via.upper == lower)
        });
        let Some((index, first)) = found.next() else {
            return Err(Error::UnknownVia {
                lower: lower.to_owned(),
                upper: upper.to_owned(),
                at: at.clone(),
            });
        };
        let candidates: Vec<String> = std::iter::once(first)
            .chain(found.map(|(_, via)| via))
            .map(ViaLayer::name)
            .collect();
        if let [_, _, ..] = candidates.as_slice() {
            return Err(Error::AmbiguousVia {
                candidates: candidates.into_boxed_slice(),
                at: at.clone(),
            });
        }
        Ok((index, first))
    }
}
