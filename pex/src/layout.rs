//! A layout drawn against a stackup, merged into nets: the shapes of each
//! layer that touch or overlap into one polygon with holes, the shapes of
//! a net across layers joined by its via cuts, and the pins that name its
//! terminals. The result feeds [`capacitance::mesh`] and the resistance
//! extraction of [`resistance::extract_multilayer`] as they stand; nothing
//! here reads a file, runs a command line or writes a netlist.
//!
//! # Model
//!
//! A [`Layout`] is drawn in integer database units of `dbu_um`
//! micrometres, against the [`Stackup`] named to [`Layout::resolve`]. A
//! [`Shape`] is one polygon with holes on a conductor layer, carrying the
//! name of its net or none. A [`Cut`] is one square of a via layer about a
//! database point. A [`Pin`] names a terminal and gives the rectangle of
//! its patch on a conductor layer; the patch adds no metal and is the
//! rectangle terminal [`resistance`] holds at one potential.
//!
//! # Merge
//!
//! On each layer the shapes of one connected group merge into one
//! [`Region`], an outline with holes, whatever their input order: an
//! outline that runs counter-clockwise, holes that run clockwise, each
//! ring started at its lowest vertex, the leftmost of those, the holes
//! sorted from there and the regions of a layer by their outlines. Rings
//! of any slope merge, as the engines take edges of any slope, on one
//! condition: where two edges cross, at a corner of the other or through
//! its interior, the crossing is a database point, or the merge is an
//! [`Error::OffGridCrossing`]. Nothing is snapped, moved or dropped.
//!
//! The merge is exact, in integer and rational arithmetic, by vertical
//! slabs between the consecutive x coordinates of vertices and crossings
//! [^1]. Inside a slab no edge ends and no two meet, so the rings cross a
//! vertical line in the slab at heights that keep their order across the
//! slab, and the crossings pair from the bottom into bands. The shapes
//! covering a band are counted walking up the line: an edge drawn
//! eastward enters the metal of a counter-clockwise outline and leaves a
//! clockwise hole, one drawn westward the other way round. A piece of an
//! edge is on the boundary of the union where no shape covers the band on
//! its right, and the boundary pieces close into rings, one outline with
//! holes per group of shapes. A vertex the boundary passes twice is a
//! [`Error::PinchPoint`].
//!
//! [^1]: The slab decomposition of a simple polygon: de Berg, Cheong, van
//!     Kreveld and Overmars, *Computational Geometry: Algorithms and
//!     Applications*, 3rd ed., Springer 2008, chapter 3.
//!
//! # Connectivity
//!
//! Two shapes connect where they overlap in area or share an edge of
//! positive length, on one layer. A cut connects the region it lands on
//! below with the one it lands on above, a landing being positive-area
//! metal under its square footprint. Two shapes that meet at a corner
//! alone do not connect and are refused: as one net their union pinches
//! at that point, [`Error::PinchPoint`]; as two nets they are an
//! [`Error::CornerContact`], since the engines take no two shapes that
//! touch. Layers that cross without a cut stay apart.
//!
//! The connected groups of one layer, joined through cuts across layers,
//! are nets. A net takes the name its shapes carry. A group with no named
//! shape is `net0`, `net1`, ... in the order of its first region, by
//! layer name then outline, and a given name that would repeat another is
//! an [`Error::DuplicateNet`]. Two names on one net are a short, an
//! [`Error::Short`]. A net whose regions no chain of cuts joins is kept
//! as one net, at one potential for the capacitance solve; resistance
//! extraction refuses it with [`resistance::Error::UnjoinedLayer`].
//!
//! # Pins and landings
//!
//! A pin's patch lies on exactly one region of its layer in positive
//! area, an [`Error::PinOffMetal`] or an [`Error::AmbiguousPin`]
//! otherwise, and its name is unique and not blank. A cut lands on
//! exactly one region on each of its two layers, an
//! [`Error::MissingLanding`] or an [`Error::AmbiguousLanding`]
//! otherwise.
//!
//! # Etch bias
//!
//! The regions of a net are as drawn. [`Nets::shapes`] gives the drawn
//! geometry, which [`capacitance::mesh`] moves by the etch bias of each
//! layer itself, so no bias is applied twice; [`Nets::conductors`] gives
//! the sheets of a net as drawn or, etched, as [`Conductor::biased`]
//! leaves them, for resistance extraction.
//!
//! # Example
//!
//! Two abutting rectangles on `M1` merge into one L, a rectangle on `M2`
//! joins it through a cut, and two pins name the terminals of the net.
//!
//! ```
//! use pex::layout::{Cut, Layout, Pin, Shape};
//! use pex::resistance::Point;
//! use pex::stackup::{ConductorLayer, Stackup, ViaLayer};
//!
//! let conductor = |name: &str, gds_layer: u32, z_bottom_um: f64, sheet: f64| ConductorLayer {
//!     name: name.into(),
//!     gds_layer,
//!     gds_datatype: 20,
//!     z_bottom_um,
//!     thickness_um: 0.2,
//!     sheet_resistance_ohm_per_sq: sheet,
//!     etch_bias_um: 0.0,
//! };
//! let stackup = Stackup {
//!     dielectrics: vec![],
//!     conductors: vec![conductor("M1", 68, 0.0, 0.1), conductor("M2", 69, 0.6, 0.05)],
//!     vias: vec![ViaLayer {
//!         lower: "M1".into(),
//!         upper: "M2".into(),
//!         resistance_per_cut_ohm: 2.0,
//!         cut_width_um: 0.2,
//!     }],
//! };
//! let rect = |x0, y0, x1, y1| {
//!     vec![
//!         Point::new(x0, y0),
//!         Point::new(x1, y0),
//!         Point::new(x1, y1),
//!         Point::new(x0, y1),
//!     ]
//! };
//! let layout = Layout {
//!     dbu_um: 0.001,
//!     shapes: vec![
//!         Shape { layer: "M1".into(), net: None, outline: rect(0, 0, 1000, 500), holes: vec![] },
//!         Shape { layer: "M1".into(), net: None, outline: rect(0, 500, 500, 1000), holes: vec![] },
//!         Shape { layer: "M2".into(), net: None, outline: rect(200, 200, 800, 800), holes: vec![] },
//!     ],
//!     cuts: vec![Cut { via: 0, centre: Point::new(500, 250) }],
//!     pins: vec![
//!         Pin {
//!             name: "in".into(),
//!             layer: "M1".into(),
//!             min: Point::new(100, 200),
//!             max: Point::new(200, 300),
//!         },
//!         Pin {
//!             name: "out".into(),
//!             layer: "M2".into(),
//!             min: Point::new(600, 300),
//!             max: Point::new(700, 400),
//!         },
//!     ],
//! };
//!
//! let nets = layout.resolve(&stackup).unwrap();
//! assert_eq!(nets.nets().len(), 1);
//! let net = &nets.nets()[0];
//! assert_eq!(net.name, "net0");
//! // The L, counter-clockwise from its lowest vertex.
//! assert_eq!(
//!     net.regions[0].region.outline,
//!     vec![
//!         Point::new(0, 0),
//!         Point::new(1000, 0),
//!         Point::new(1000, 500),
//!         Point::new(500, 500),
//!         Point::new(500, 1000),
//!         Point::new(0, 1000),
//!     ]
//! );
//! assert_eq!(net.regions.len(), 2);
//! assert_eq!(net.cuts.len(), 1);
//!
//! // The drawn geometry for `capacitance::mesh`: one equipotential.
//! let shapes = nets.shapes();
//! assert_eq!(shapes.iter().map(|s| s.conductor.as_str()).collect::<Vec<_>>(), ["net0", "net0"]);
//!
//! // The sheets and cuts for `resistance::extract_multilayer`, as drawn.
//! let resistance = nets.conductors(0, false).unwrap();
//! assert_eq!(resistance.layers[0].0, "M1");
//! assert_eq!(resistance.layers[0].1.terminals[0].name, "in");
//! assert_eq!(resistance.cuts.len(), 1);
//! ```

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt;

use crate::capacitance::{self, SurfaceConvention};
use crate::resistance::{
    self, in_range, validate_region, Conductor, Point, RegionError, Segment, Terminal, ViaCut,
};
use crate::stackup::{ConductorLayer, Stackup};

pub use crate::bias::Region;

mod landing;
mod merge;

use landing::Patch;

/// A polygon with holes drawn on a conductor layer.
#[derive(Debug, Clone, PartialEq)]
pub struct Shape {
    /// Name of a conductor layer of the stackup.
    pub layer: String,
    /// Name of the net the shape belongs to; `None` derives the net from
    /// connectivity.
    pub net: Option<String>,
    /// Closed simple ring of integer vertices, either orientation.
    pub outline: Vec<Point>,
    /// Simple rings strictly inside the outline, apart from each other
    /// and from it.
    pub holes: Vec<Vec<Point>>,
}

/// One square cut of a via layer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Cut {
    /// Index of the via layer in [`Stackup::vias`].
    pub via: usize,
    /// Centre of the cut, on a database point.
    pub centre: Point,
}

/// A named terminal: a patch that adds no metal, held at one potential.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pin {
    /// Name of the terminal, unique in the layout and not blank.
    pub name: String,
    /// Name of a conductor layer of the stackup.
    pub layer: String,
    /// A corner of the patch.
    pub min: Point,
    /// The opposite corner of the patch.
    pub max: Point,
}

/// A layout drawn against a stackup, in integer database units.
#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    /// Length of one coordinate unit, in micrometres.
    pub dbu_um: f64,
    /// The shapes, in any order.
    pub shapes: Vec<Shape>,
    /// The via cuts, in any order.
    pub cuts: Vec<Cut>,
    /// The pins, in any order.
    pub pins: Vec<Pin>,
}

/// A merged region of a net on one layer, as drawn.
#[derive(Debug, Clone, PartialEq)]
pub struct NetRegion {
    /// Name of the conductor layer.
    pub layer: String,
    /// The outline with its holes: counter-clockwise outline, clockwise
    /// holes, each ring started at its lowest vertex, the holes sorted
    /// from there.
    pub region: Region,
    /// The pins on the region, by name.
    pub pins: Vec<NetPin>,
}

/// A pin on a region of a net.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NetPin {
    /// Name of the terminal.
    pub name: String,
    /// The lower-left corner of the patch.
    pub min: Point,
    /// The upper-right corner of the patch.
    pub max: Point,
}

/// A via cut landing on a net.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NetCut {
    /// Index of the via layer in [`Stackup::vias`].
    pub via: usize,
    /// Centre of the cut.
    pub centre: Point,
    /// Index into [`Net::regions`] of the region the cut lands on below.
    pub lower: usize,
    /// Index into [`Net::regions`] of the region it lands on above.
    pub upper: usize,
}

/// One net: the regions its shapes merged into and the cuts that join them.
#[derive(Debug, Clone, PartialEq)]
pub struct Net {
    /// Name of the net, given or derived.
    pub name: String,
    /// By layer name, then outline.
    pub regions: Vec<NetRegion>,
    /// By via layer, then centre.
    pub cuts: Vec<NetCut>,
}

impl Net {
    /// The pins of the net, by name.
    pub fn pins(&self) -> impl Iterator<Item = &NetPin> {
        self.regions.iter().flat_map(|region| region.pins.iter())
    }
}

/// A layout resolved against a stackup: its nets, by name.
#[derive(Debug, Clone, PartialEq)]
pub struct Nets<'a> {
    stackup: &'a Stackup,
    dbu_um: f64,
    nets: Vec<Net>,
}

/// The sheets and cuts of one net, for [`resistance::extract_multilayer`]:
/// `layers` as `(&str, &Conductor)` pairs and `cuts` as they stand.
#[derive(Debug, Clone)]
pub struct Resistance<'a> {
    /// One connected conductor per region, by layer name then outline.
    pub layers: Vec<(String, Conductor)>,
    /// The cuts of the net.
    pub cuts: Vec<ViaCut<'a>>,
}

/// Why a layout was not resolved.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `dbu_um` is not finite and strictly positive.
    InvalidDatabaseUnit(f64),
    /// The shape names no conductor layer of the stackup.
    UnknownShapeLayer { shape: usize, layer: String },
    /// The pin names no conductor layer of the stackup.
    UnknownPinLayer { pin: usize, layer: String },
    /// The cut names no via layer of the stackup, by index.
    UnknownVia { cut: usize },
    /// The via layer of the cut has a width, a resistance or a layer pair
    /// the engines refuse, as [`resistance::Error::InvalidViaCut`] says.
    InvalidViaCut { cut: usize },
    /// The shape names a net of whitespace only.
    BlankNet { shape: usize },
    /// The pin's name is whitespace only.
    BlankPin(usize),
    /// The pin repeats the name of an earlier one.
    DuplicatePin(usize),
    /// A corner of the pin's patch is beyond the `2^40` limit.
    PinCoordinate { pin: usize, value: i64 },
    /// The centre of the cut is beyond the `2^40` limit.
    CutCoordinate { cut: usize, value: i64 },
    /// A ring of the shape is not one [`resistance`] takes: not simple,
    /// degenerate, or with a coordinate beyond the limit.
    InvalidRing {
        layer: String,
        shape: usize,
        hole: Option<usize>,
        source: RegionError,
    },
    /// Edges of the two shapes on the layer cross off the database grid:
    /// the union would have a vertex that is no database point.
    OffGridCrossing {
        layer: String,
        first: usize,
        second: usize,
    },
    /// The boundary of the union of a net's shapes on the layer passes the
    /// point twice: two parts of it meet at the point alone, which no
    /// engine takes as one outline with holes.
    PinchPoint { layer: String, at: Point },
    /// The two shapes on the layer meet at a corner alone: not connected,
    /// and refused, since the engines take no two shapes that touch.
    CornerContact {
        layer: String,
        first: usize,
        second: usize,
        at: Point,
    },
    /// A merged region is not one the engines take, which the merge rules
    /// out.
    InvalidRegion { layer: String, source: RegionError },
    /// No region of the cut's via layer lies under its footprint.
    MissingLanding { cut: usize, layer: String },
    /// More than one region of the layer lies under the cut's footprint.
    AmbiguousLanding { cut: usize, layer: String },
    /// The pin's patch lies on no metal of its layer in positive area.
    PinOffMetal { pin: usize },
    /// The pin's patch lies on more than one region of its layer.
    AmbiguousPin { pin: usize },
    /// A derived net name repeats a given one.
    DuplicateNet(String),
    /// Two shapes of different given names connect.
    Short { first: String, second: String },
    /// The etch bias could not be applied to a sheet, as
    /// [`Conductor::biased`] reports it.
    Resistance(resistance::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDatabaseUnit(dbu) => {
                write!(f, "database unit must be finite and positive, got {dbu}")
            }
            Self::UnknownShapeLayer { shape, layer } => {
                write!(f, "shape {shape} names unknown conductor layer `{layer}`")
            }
            Self::UnknownPinLayer { pin, layer } => {
                write!(f, "pin {pin} names unknown conductor layer `{layer}`")
            }
            Self::UnknownVia { cut } => {
                write!(f, "cut {cut} names no via layer of the stackup")
            }
            Self::InvalidViaCut { cut } => write!(
                f,
                "cut {cut} has an invalid width, resistance or layer pair"
            ),
            Self::BlankNet { shape } => write!(f, "shape {shape} names a blank net"),
            Self::BlankPin(pin) => write!(f, "pin {pin} has a blank name"),
            Self::DuplicatePin(pin) => write!(f, "pin {pin} repeats an earlier name"),
            Self::PinCoordinate { pin, value } => write!(
                f,
                "coordinate {value} of pin {pin} exceeds the +/-2^40 limit"
            ),
            Self::CutCoordinate { cut, value } => write!(
                f,
                "coordinate {value} of cut {cut} exceeds the +/-2^40 limit"
            ),
            Self::InvalidRing {
                layer,
                shape,
                hole,
                source,
            } => write!(
                f,
                "{} of shape {shape} on layer `{layer}` is invalid: {}",
                hole.map(|h| format!("hole {h}"))
                    .unwrap_or_else(|| "outline".into()),
                resistance::Error::from(*source)
            ),
            Self::OffGridCrossing {
                layer,
                first,
                second,
            } => write!(
                f,
                "edges of shapes {first} and {second} on layer `{layer}` cross off the database \
                 grid"
            ),
            Self::PinchPoint { layer, at } => write!(
                f,
                "the union of a net's shapes on layer `{layer}` pinches at ({}, {})",
                at.x, at.y
            ),
            Self::CornerContact {
                layer,
                first,
                second,
                at,
            } => write!(
                f,
                "shapes {first} and {second} on layer `{layer}` meet at the corner ({}, {}) \
                 alone",
                at.x, at.y
            ),
            Self::InvalidRegion { layer, source } => {
                write!(
                    f,
                    "merged region on layer `{layer}` is invalid: {}",
                    resistance::Error::from(*source)
                )
            }
            Self::MissingLanding { cut, layer } => {
                write!(f, "cut {cut} has no landing on layer `{layer}`")
            }
            Self::AmbiguousLanding { cut, layer } => write!(
                f,
                "cut {cut} lands on more than one region of layer `{layer}`"
            ),
            Self::PinOffMetal { pin } => write!(f, "pin {pin} lies on no metal of its layer"),
            Self::AmbiguousPin { pin } => {
                write!(f, "pin {pin} lies on more than one region of its layer")
            }
            Self::DuplicateNet(name) => write!(f, "net name `{name}` is not unique"),
            Self::Short { first, second } => {
                write!(f, "nets `{first}` and `{second}` are connected: a short")
            }
            Self::Resistance(source) => write!(f, "{source}"),
        }
    }
}

impl std::error::Error for Error {}

/// A merged region with its validated rings, for the landing tests and
/// the contact between regions.
struct MergedRegion {
    layer: String,
    region: Region,
    /// The shapes of the region, ascending.
    shapes: Vec<usize>,
    outline: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
}

impl MergedRegion {
    fn new(layer: &str, region: Region, shapes: Vec<usize>) -> Result<Self, Error> {
        let (outline, holes) =
            validate_region(&region.outline, &region.holes).map_err(|source| {
                Error::InvalidRegion {
                    layer: layer.to_owned(),
                    source,
                }
            })?;
        Ok(Self {
            layer: layer.to_owned(),
            region,
            shapes,
            outline,
            holes,
        })
    }

    fn rings(&self) -> impl Iterator<Item = Segment> + '_ {
        self.outline
            .iter()
            .chain(self.holes.iter().flatten())
            .copied()
    }

    /// The point at which the region meets `other`, if they meet at all.
    fn meets(&self, other: &Self) -> Option<Point> {
        for a in self.rings() {
            for b in other.rings() {
                if !a.meets(b) {
                    continue;
                }
                for p in [a.a, a.b] {
                    if on_segment(p, b) {
                        return Some(p);
                    }
                }
                for p in [b.a, b.b] {
                    if on_segment(p, a) {
                        return Some(p);
                    }
                }
            }
        }
        None
    }
}

/// Whether `p` lies on the segment `s`, its endpoints included.
fn on_segment(p: Point, s: Segment) -> bool {
    let cross = i128::from(s.b.x - s.a.x) * i128::from(p.y - s.a.y)
        - i128::from(s.b.y - s.a.y) * i128::from(p.x - s.a.x);
    cross == 0
        && p.x >= s.a.x.min(s.b.x)
        && p.x <= s.a.x.max(s.b.x)
        && p.y >= s.a.y.min(s.b.y)
        && p.y <= s.a.y.max(s.b.y)
}

/// Connected groups of regions, by index.
struct Groups(Vec<usize>);

impl Groups {
    fn with_count(count: usize) -> Self {
        Self((0..count).collect())
    }

    fn root(&mut self, mut node: usize) -> usize {
        while self.0[node] != node {
            self.0[node] = self.0[self.0[node]];
            node = self.0[node];
        }
        node
    }

    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.root(a), self.root(b));
        if a != b {
            self.0[a.max(b)] = a.min(b);
        }
    }
}

impl Layout {
    /// Resolves the layout against `stackup`: merges the shapes of each
    /// layer into regions, joins them into nets through cuts and binds the
    /// pins to their regions. The nets are sorted by name, and the result
    /// is the same whatever the order of the shapes, cuts and pins.
    ///
    /// # Errors
    ///
    /// Every fault is an [`Error`], and nothing is returned for a layout
    /// with one: a shape, pin or cut naming no layer, an invalid ring, a
    /// crossing off the database grid, a pinch point, a corner contact, a
    /// short, a pin off metal, a cut without a landing, a duplicate name.
    pub fn resolve<'a>(&self, stackup: &'a Stackup) -> Result<Nets<'a>, Error> {
        if !(self.dbu_um.is_finite() && self.dbu_um > 0.0) {
            return Err(Error::InvalidDatabaseUnit(self.dbu_um));
        }
        let layers: HashMap<&str, &ConductorLayer> = stackup
            .conductors
            .iter()
            .map(|layer| (layer.name.as_str(), layer))
            .collect();
        let mut by_layer: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
        for (index, shape) in self.shapes.iter().enumerate() {
            let layer =
                layers
                    .get(shape.layer.as_str())
                    .ok_or_else(|| Error::UnknownShapeLayer {
                        shape: index,
                        layer: shape.layer.clone(),
                    })?;
            if shape.net.as_ref().is_some_and(|net| net.trim().is_empty()) {
                return Err(Error::BlankNet { shape: index });
            }
            by_layer.entry(layer.name.as_str()).or_default().push(index);
        }

        // The regions of every layer, by layer name then outline, the
        // region of each shape, and the regions that meet at a point.
        let mut regions: Vec<MergedRegion> = Vec::new();
        let mut region_of: Vec<Option<usize>> = vec![None; self.shapes.len()];
        let mut contacts: Vec<(usize, usize, Point)> = Vec::new();
        for (name, shapes) in &by_layer {
            let rings: Vec<merge::Ring<'_>> = shapes
                .iter()
                .flat_map(|&index| {
                    let shape = &self.shapes[index];
                    let outline = merge::Ring {
                        shape: index,
                        hole: None,
                        points: &shape.outline,
                    };
                    let holes =
                        shape
                            .holes
                            .iter()
                            .enumerate()
                            .map(move |(h, points)| merge::Ring {
                                shape: index,
                                hole: Some(h),
                                points,
                            });
                    std::iter::once(outline).chain(holes)
                })
                .collect();
            let merged = merge::merge(&rings, name)?;
            let first = regions.len();
            for (region, members) in merged.regions.iter().zip(&merged.shapes_of) {
                for &shape in members {
                    region_of[shape] = Some(regions.len());
                }
                regions.push(MergedRegion::new(name, region.clone(), members.clone())?);
            }
            for a in first..regions.len() {
                for b in a + 1..regions.len() {
                    if let Some(at) = regions[a].meets(&regions[b]) {
                        contacts.push((a, b, at));
                    }
                }
            }
        }
        for (shape, region) in region_of.iter().enumerate() {
            debug_assert!(region.is_some(), "every shape lies on a region: {shape}");
        }

        // Each pin on one region of its layer.
        let mut pins_of: Vec<Vec<usize>> = vec![Vec::new(); regions.len()];
        let mut names: HashSet<&str> = HashSet::new();
        for (index, pin) in self.pins.iter().enumerate() {
            if pin.name.trim().is_empty() {
                return Err(Error::BlankPin(index));
            }
            if !names.insert(pin.name.as_str()) {
                return Err(Error::DuplicatePin(index));
            }
            if !layers.contains_key(pin.layer.as_str()) {
                return Err(Error::UnknownPinLayer {
                    pin: index,
                    layer: pin.layer.clone(),
                });
            }
            for p in [pin.min, pin.max] {
                if !in_range(p.x, p.y) {
                    return Err(Error::PinCoordinate {
                        pin: index,
                        value: p.x.wrapping_abs().max(p.y.wrapping_abs()),
                    });
                }
            }
            let patch = Patch::Rect {
                min: Point::new(pin.min.x.min(pin.max.x), pin.min.y.min(pin.max.y)),
                max: Point::new(pin.min.x.max(pin.max.x), pin.min.y.max(pin.max.y)),
            };
            let on: Vec<usize> = regions
                .iter()
                .enumerate()
                .filter(|(_, region)| region.layer == pin.layer && region.lands(&patch))
                .map(|(r, _)| r)
                .collect();
            match on.as_slice() {
                [] => return Err(Error::PinOffMetal { pin: index }),
                [one] => pins_of[*one].push(index),
                _ => return Err(Error::AmbiguousPin { pin: index }),
            }
        }

        // Each cut on one region below and one above, joining them.
        let mut groups = Groups::with_count(regions.len());
        let mut cuts: Vec<(usize, usize, usize)> = Vec::new();
        for (index, cut) in self.cuts.iter().enumerate() {
            let via = stackup
                .vias
                .get(cut.via)
                .ok_or(Error::UnknownVia { cut: index })?;
            let conductance = via.resistance_per_cut_ohm.recip();
            let valid = conductance > 0.0
                && conductance.is_finite()
                && via.cut_width_um > 0.0
                && via.cut_width_um.is_finite()
                && via.lower != via.upper;
            if !valid {
                return Err(Error::InvalidViaCut { cut: index });
            }
            if !in_range(cut.centre.x, cut.centre.y) {
                return Err(Error::CutCoordinate {
                    cut: index,
                    value: cut.centre.x.wrapping_abs().max(cut.centre.y.wrapping_abs()),
                });
            }
            let patch = Patch::Cut {
                centre: cut.centre,
                width_um: via.cut_width_um,
                dbu_um: self.dbu_um,
            };
            let landing = |layer: &str| -> Result<usize, Error> {
                let on: Vec<usize> = regions
                    .iter()
                    .enumerate()
                    .filter(|(_, region)| region.layer == layer && region.lands(&patch))
                    .map(|(r, _)| r)
                    .collect();
                match on.as_slice() {
                    [] => Err(Error::MissingLanding {
                        cut: index,
                        layer: layer.to_owned(),
                    }),
                    [one] => Ok(*one),
                    _ => Err(Error::AmbiguousLanding {
                        cut: index,
                        layer: layer.to_owned(),
                    }),
                }
            };
            let (lower, upper) = (landing(&via.lower)?, landing(&via.upper)?);
            groups.join(lower, upper);
            cuts.push((index, lower, upper));
        }

        // The name of each group of regions: the one its shapes carry,
        // or a derived one, in the order of the first region of a group.
        let mut given: BTreeMap<usize, BTreeSet<String>> = BTreeMap::new();
        let named: Vec<(usize, String)> = self
            .shapes
            .iter()
            .enumerate()
            .filter_map(|(index, shape)| shape.net.clone().map(|name| (index, name)))
            .collect();
        for (shape, name) in named {
            let region = region_of[shape].expect("every shape lies on a region");
            given.entry(groups.root(region)).or_default().insert(name);
        }
        for names in given.values() {
            if names.len() > 1 {
                let mut names = names.iter().cloned();
                return Err(Error::Short {
                    first: names.next().unwrap_or_default(),
                    second: names.next().unwrap_or_default(),
                });
            }
        }
        let mut taken: HashSet<String> = given.values().flatten().cloned().collect();
        let mut name_of: HashMap<usize, String> = HashMap::new();
        let mut derived = 0;
        for region in 0..regions.len() {
            let root = groups.root(region);
            if name_of.contains_key(&root) {
                continue;
            }
            let name = match given.get(&root).and_then(|names| names.iter().next()) {
                Some(name) => name.clone(),
                None => {
                    let name = loop {
                        let candidate = format!("net{derived}");
                        derived += 1;
                        if taken.insert(candidate.clone()) {
                            break candidate;
                        }
                        // A derived name is free unless a given one took it.
                        if given.values().flatten().any(|n| n == &candidate) {
                            return Err(Error::DuplicateNet(candidate));
                        }
                    };
                    name
                }
            };
            name_of.insert(root, name);
        }
        // Two regions that meet at a point alone: one net, a pinch; two
        // nets, a corner contact.
        if let Some(&(a, b, at)) = contacts.first() {
            let layer = regions[a].layer.clone();
            if name_of[&groups.root(a)] == name_of[&groups.root(b)] {
                return Err(Error::PinchPoint { layer, at });
            }
            let (first, second) = (regions[a].shapes[0], regions[b].shapes[0]);
            return Err(Error::CornerContact {
                layer,
                first: first.min(second),
                second: first.max(second),
                at,
            });
        }

        let mut nets: BTreeMap<String, Net> = BTreeMap::new();
        let mut position: Vec<usize> = vec![0; regions.len()];
        for (region, merged) in regions.iter().enumerate() {
            let name = name_of[&groups.root(region)].clone();
            let net = nets.entry(name.clone()).or_insert_with(|| Net {
                name,
                regions: Vec::new(),
                cuts: Vec::new(),
            });
            position[region] = net.regions.len();
            let mut pins: Vec<NetPin> = pins_of[region]
                .iter()
                .map(|&p| {
                    let pin = &self.pins[p];
                    NetPin {
                        name: pin.name.clone(),
                        min: Point::new(pin.min.x.min(pin.max.x), pin.min.y.min(pin.max.y)),
                        max: Point::new(pin.min.x.max(pin.max.x), pin.min.y.max(pin.max.y)),
                    }
                })
                .collect();
            pins.sort_by(|a, b| a.name.cmp(&b.name));
            net.regions.push(NetRegion {
                layer: merged.layer.clone(),
                region: merged.region.clone(),
                pins,
            });
        }
        let mut joined: Vec<(String, NetCut)> = cuts
            .iter()
            .map(|&(index, lower, upper)| {
                let cut = &self.cuts[index];
                (
                    name_of[&groups.root(lower)].clone(),
                    NetCut {
                        via: cut.via,
                        centre: cut.centre,
                        lower: position[lower],
                        upper: position[upper],
                    },
                )
            })
            .collect();
        joined.sort_by(|a, b| {
            a.0.cmp(&b.0)
                .then(a.1.via.cmp(&b.1.via))
                .then(a.1.centre.x.cmp(&b.1.centre.x))
                .then(a.1.centre.y.cmp(&b.1.centre.y))
        });
        for (name, cut) in joined {
            nets.get_mut(&name).expect("a named net").cuts.push(cut);
        }
        Ok(Nets {
            stackup,
            dbu_um: self.dbu_um,
            nets: nets.into_values().collect(),
        })
    }
}

impl MergedRegion {
    /// Whether the patch lies on the region in positive area.
    fn lands(&self, patch: &Patch) -> bool {
        patch.overlaps(&self.outline, &self.holes)
    }
}

impl<'a> Nets<'a> {
    /// Length of one coordinate unit, in micrometres.
    pub fn dbu_um(&self) -> f64 {
        self.dbu_um
    }

    /// The nets, by name.
    pub fn nets(&self) -> &[Net] {
        &self.nets
    }

    /// The net of the name, if any.
    pub fn net(&self, name: &str) -> Option<&Net> {
        self.nets.iter().find(|net| net.name == name)
    }

    /// Every region as drawn, for [`capacitance::mesh`]: one
    /// [`capacitance::Shape`] per region, its conductor the name of its
    /// net, net by net in the order of [`Nets::nets`] and region by region
    /// within a net. [`capacitance::mesh`] applies the etch bias of each
    /// layer itself.
    pub fn shapes(&self) -> Vec<capacitance::Shape> {
        self.nets
            .iter()
            .flat_map(|net| {
                net.regions.iter().map(move |region| capacitance::Shape {
                    layer: region.layer.clone(),
                    conductor: net.name.clone(),
                    outline: region.region.outline.clone(),
                    holes: region.region.holes.clone(),
                })
            })
            .collect()
    }

    /// The geometry of the whole layout for [`capacitance::mesh`], against
    /// the stackup it was resolved with.
    pub fn geometry(&self, surface: SurfaceConvention) -> capacitance::Geometry<'a> {
        capacitance::Geometry {
            stackup: self.stackup,
            dbu_um: self.dbu_um,
            surface,
            shapes: self.shapes(),
        }
    }

    /// The sheets and cuts of the net at `net`, for
    /// [`resistance::extract_multilayer`]: one [`Conductor`] per region,
    /// its sheet resistance and the pins of the region as rectangle
    /// terminals, and one [`ViaCut`] per cut. As drawn, or with `etched`
    /// as [`Conductor::biased`] leaves each sheet under the etch bias of
    /// its layer.
    ///
    /// # Panics
    ///
    /// Panics if `net` is not an index into [`Nets::nets`].
    ///
    /// # Errors
    ///
    /// [`Error::Resistance`] for an etch bias that cannot be applied.
    pub fn conductors(&self, net: usize, etched: bool) -> Result<Resistance<'a>, Error> {
        let net = &self.nets[net];
        let mut layers = Vec::with_capacity(net.regions.len());
        for region in &net.regions {
            let layer = self
                .stackup
                .conductors
                .iter()
                .find(|layer| layer.name == region.layer)
                .expect("a layer of the stackup the layout was resolved with");
            let conductor = Conductor {
                sheet_resistance: layer.sheet_resistance_ohm_per_sq,
                outline: region.region.outline.clone(),
                holes: region.region.holes.clone(),
                terminals: region
                    .pins
                    .iter()
                    .map(|pin| Terminal::rect(pin.name.clone(), pin.min, pin.max))
                    .collect(),
            };
            let conductor = if etched {
                conductor
                    .biased(layer.etch_bias_um, self.dbu_um)
                    .map_err(Error::Resistance)?
            } else {
                conductor
            };
            layers.push((region.layer.clone(), conductor));
        }
        let cuts = net
            .cuts
            .iter()
            .map(|cut| ViaCut {
                layer: &self.stackup.vias[cut.via],
                centre: cut.centre,
            })
            .collect();
        Ok(Resistance { layers, cuts })
    }
}
