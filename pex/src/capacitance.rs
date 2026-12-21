//! Surface panels of multilayer conductors: the geometry input of the
//! capacitance solver.
//!
//! # Input
//!
//! A [`Geometry`] names a [`Stackup`], the length `dbu_um` of one integer
//! coordinate unit, a [`SurfaceConvention`] and the [`Shape`]s drawn on the
//! stackup's conductor layers. A shape is one outline-with-holes region of
//! integer vertices and edges of any slope, exactly as `pex::resistance`
//! accepts, placed on a named layer that fixes its height and tagged with
//! the ID of its electrical conductor. Shapes that share an ID are one
//! equipotential whatever layer they lie on. [`mesh`] cuts every shape
//! into panels and returns them in a deterministic order, each with its
//! conductor. It validates geometry alone; no field is solved here.
//!
//! # Units
//!
//! Coordinates are integers in database units and `dbu_um` is the length
//! of one unit in micrometres, 0.001 for a 1 nm database unit. Heights
//! come from the stackup, also in micrometres. Panels are returned in SI:
//! a vertex is `x · dbu_um · 1e-6` metres and an area `A · dbu_um² ·
//! 1e-12` square metres, so a 10 000 by 5 000 unit rectangle at `dbu_um`
//! 0.001 covers 50 µm² = 5e-11 m² whatever unit it was drawn in.
//!
//! # Surface convention
//!
//! [`SurfaceConvention::ThinSheet`] gives each shape one sheet of
//! [`Surface::Midplane`] panels at its mid-height `z_bottom_um +
//! thickness_um / 2`, normal `+z` by convention, for a conductor thin
//! against the distances to its neighbours.
//! [`SurfaceConvention::FiniteThickness`] gives it a [`Surface::Top`]
//! face at `z_bottom_um + thickness_um` with normal `+z`, a
//! [`Surface::Bottom`] face at `z_bottom_um` with normal `-z`, and
//! [`Surface::Sidewall`] panels along every edge of the outline and of
//! every hole, from the bottom face to the top, with the normal pointing
//! away from the metal: outward along the outline and into each hole.
//! Slots are cut out of every face; a shape inside another's slot is a
//! separate island.
//!
//! # Panels
//!
//! The footprint of a shape is cut by vertical lines through every vertex
//! into slabs, each a stack of trapezoids between an upper and a lower
//! edge, the slab decomposition of a simple polygon (de Berg, Cheong, van
//! Kreveld and Overmars, *Computational Geometry: Algorithms and
//! Applications*, 3rd ed., Springer 2008, chapter 3). Within a slab no
//! edge ends or meets another, so the trapezoids tile the footprint
//! exactly, holes included, whatever the slopes. [`MeshControl::max_edge_um`]
//! then cuts each trapezoid into columns and each column into rows, so
//! that no panel is wider than that on either axis of the drawing and no
//! wall panel is longer or taller, give or take a relative 1e-9 that keeps
//! a rounded ratio from adding a cut; the largest edge may be infinite,
//! which leaves one panel per trapezoid. A panel is a convex triangle or
//! quadrilateral whose vertices run counter-clockwise seen from outside
//! the metal, so the right-hand rule gives its normal; a fan from the
//! first vertex triangulates it. Its `area` and `centroid` are its area
//! and area centroid, and its `conductor` indexes
//! [`PanelMesh::conductors`].
//!
//! # Contacts
//!
//! A conductor's panels are its equipotential contact with the field: the
//! solver holds every panel of one [`Panel::conductor`] at one potential
//! and maps its charges back through that index, whatever layers the
//! conductor's shapes lie on. Via cuts between layers are not drawn here;
//! shapes of one conductor on layers apart in height are joined by their
//! ID alone.
//!
//! # Order
//!
//! Conductors are numbered in order of first appearance among the shapes.
//! Panels follow the shapes in input order. Within a shape come the top
//! face, or the mid-plane sheet, then the bottom face, then the walls of
//! the outline's edges, then those of each hole's edges. A face runs over
//! the slabs from left to right, over the bands of a slab from bottom to
//! top, over the columns of a band from left to right and over the rows
//! of a column from bottom to top. A wall follows the edges of its ring
//! from the ring's lowest vertex, the leftmost of those, bottom to top
//! along each edge. Rings are oriented and turned to that vertex on
//! input, so a shape meshes exactly the same whatever orientation and
//! first vertex its rings were drawn with.
//!
//! # Overlap policy
//!
//! Two shapes whose layers overlap in height, touching included, may not
//! meet in the drawing, whether they overlap or only touch along an edge
//! or at a corner: shapes of different conductors would be shorted, an
//! [`Error::IncompatibleOverlap`]; shapes of one conductor would count
//! one surface twice, an [`Error::CoincidentConductor`], so the caller
//! merges them into one polygon first. Shapes on layers apart in height
//! overlap freely, which is the point of a capacitor. The check is exact
//! and runs before any panel is cut, so no refinement changes its answer.
//!
//! # Arithmetic
//!
//! Slab boundaries are vertex coordinates, so every edge height on one is
//! a rational number. The mesh keeps those heights and the comparisons
//! that pair edges into bands exact in 128-bit integers, the same
//! predicates as `pex::resistance`, and rounds each panel vertex once.
//! The exact area of a footprint is the sum of its panel areas up to that
//! rounding; `pex/tests/capacitance.rs` checks it within 1e-9 of the
//! analytic area at several refinements. A panel whose positive area
//! vanishes in `f64` is an [`Error::GeometryOverflow`], never a rounded
//! or zero-area panel.
//!
//! # Example
//!
//! ```
//! use pex::capacitance::{mesh, Geometry, MeshControl, Shape, Surface, SurfaceConvention};
//! use pex::resistance::Point;
//! use pex::stackup::Stackup;
//!
//! let stackup = Stackup::from_toml(r#"
//! [[dielectrics]]
//! z_bottom_um = 0.0
//! thickness_um = 0.5
//! epsilon_r = 4.0
//!
//! [[conductors]]
//! name = "M1"
//! gds_layer = 68
//! gds_datatype = 20
//! z_bottom_um = 0.5
//! thickness_um = 0.3
//! sheet_resistance_ohm_per_sq = 0.1
//! etch_bias_um = 0.0
//!
//! [[conductors]]
//! name = "M2"
//! gds_layer = 69
//! gds_datatype = 20
//! z_bottom_um = 1.1
//! thickness_um = 0.4
//! sheet_resistance_ohm_per_sq = 0.05
//! etch_bias_um = 0.0
//!
//! [[vias]]
//! lower = "M1"
//! upper = "M2"
//! resistance_per_cut_ohm = 5.0
//! cut_width_um = 0.2
//! "#).unwrap();
//!
//! // Two 10 µm squares in a 1 nm database unit, one per layer, drawn on
//! // top of each other: a parallel-plate capacitor.
//! let square = || {
//!     vec![
//!         Point::new(0, 0),
//!         Point::new(10_000, 0),
//!         Point::new(10_000, 10_000),
//!         Point::new(0, 10_000),
//!     ]
//! };
//! let geometry = Geometry {
//!     stackup: &stackup,
//!     dbu_um: 0.001,
//!     surface: SurfaceConvention::FiniteThickness,
//!     shapes: vec![
//!         Shape { layer: "M1".into(), conductor: "bottom".into(), outline: square(), holes: Vec::new() },
//!         Shape { layer: "M2".into(), conductor: "top".into(), outline: square(), holes: Vec::new() },
//!     ],
//! };
//! let panels = mesh(&geometry, &MeshControl { max_edge_um: 5.0 }).unwrap();
//! assert_eq!(panels.conductors, ["bottom", "top"]);
//! // Each plate: a 2 by 2 top face, the same bottom face and two walls
//! // per edge, so 16 panels. The plates face each other 0.3 µm apart.
//! assert_eq!(panels.panels.len(), 32);
//! let bottom_plate = &panels.panels[0];
//! assert_eq!(bottom_plate.surface, Surface::Top);
//! assert!((bottom_plate.vertices[0][2] - 0.8e-6).abs() < 1e-15);
//! ```

use std::cmp::Ordering;
use std::collections::{BTreeSet, HashMap};
use std::fmt;

use crate::resistance::{contains, validate_region, Extent, RegionError, Segment};
use crate::stackup::{ConductorLayer, Stackup};

pub use crate::resistance::Point;

/// Metres per micrometre.
const MICROMETRE: f64 = 1e-6;

/// Largest mesh this build assembles.
const MAX_PANELS: usize = 4_000_000;

/// How the surfaces of a conductor are placed in height.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SurfaceConvention {
    /// One sheet per shape at its mid-height, `z_bottom_um +
    /// thickness_um / 2`, for a conductor thin against the distances to
    /// its neighbours.
    ThinSheet,
    /// A top face at `z_bottom_um + thickness_um`, a bottom face at
    /// `z_bottom_um` and a wall along every edge of the outline and of
    /// every hole.
    FiniteThickness,
}

/// The surface of a conductor a panel lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Surface {
    /// The top face of a finite-thickness shape, normal `+z`.
    Top,
    /// The bottom face of a finite-thickness shape, normal `-z`.
    Bottom,
    /// The mid-height sheet of a thin-sheet shape, normal `+z` by
    /// convention.
    Midplane,
    /// A vertical wall along an edge of the outline or of a hole, normal
    /// pointing away from the metal.
    Sidewall,
}

/// One conductor polygon with its holes, drawn on one layer.
#[derive(Debug, Clone, PartialEq)]
pub struct Shape {
    /// Name of a conductor layer of the stackup, which fixes the height.
    pub layer: String,
    /// ID of the electrical conductor the shape belongs to. Shapes that
    /// share an ID are one equipotential.
    pub conductor: String,
    /// Closed simple polygon of integer vertices and edges of any slope,
    /// either orientation.
    pub outline: Vec<Point>,
    /// Simple polygons strictly inside the outline, cut out of it.
    pub holes: Vec<Vec<Point>>,
}

/// The geometry to mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct Geometry<'a> {
    /// The stackup the shapes are drawn against.
    pub stackup: &'a Stackup,
    /// Length of one integer coordinate unit, in micrometres.
    pub dbu_um: f64,
    /// How each shape's surfaces are placed in height.
    pub surface: SurfaceConvention,
    /// The shapes, in the order their panels follow.
    pub shapes: Vec<Shape>,
}

/// Panel refinement.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshControl {
    /// Largest extent of a panel on either axis of the drawing, and of a
    /// wall panel along its edge and in height, in micrometres. Infinite
    /// leaves one panel per trapezoid of the outline.
    pub max_edge_um: f64,
}

impl Default for MeshControl {
    fn default() -> Self {
        Self {
            max_edge_um: f64::INFINITY,
        }
    }
}

/// One flat convex piece of a conductor surface.
#[derive(Debug, Clone, PartialEq)]
pub struct Panel {
    /// Index of the panel's conductor in [`PanelMesh::conductors`].
    pub conductor: usize,
    /// The surface the panel lies on.
    pub surface: Surface,
    /// Vertices in metres, three or four, counter-clockwise seen from
    /// outside the metal.
    pub vertices: Vec<[f64; 3]>,
    /// Area in square metres, positive.
    pub area: f64,
    /// Unit normal, pointing out of the metal.
    pub normal: [f64; 3],
    /// Area centroid in metres.
    pub centroid: [f64; 3],
}

/// Result of [`mesh`].
#[derive(Debug, Clone, PartialEq)]
pub struct PanelMesh {
    /// Conductor IDs, one per equipotential, in order of first appearance
    /// among the shapes; [`Panel::conductor`] indexes this list.
    pub conductors: Vec<String>,
    /// Every panel, in the order the module documentation gives.
    pub panels: Vec<Panel>,
}

/// Why a geometry was not meshed.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `dbu_um` is not finite and strictly positive.
    InvalidDatabaseUnit(f64),
    /// `max_edge_um` is not positive, or is NaN; infinite is allowed.
    InvalidMesh,
    /// The conductor ID of shape `0` is blank.
    BlankConductor(usize),
    /// The shape names no conductor layer of the stackup.
    UnknownLayer { shape: usize, layer: String },
    /// The shape names a conductor layer whose `z_bottom_um` is not finite
    /// or whose `thickness_um` is not finite and positive, as a stackup
    /// built field by field may carry.
    InvalidLayer { shape: usize, layer: String },
    /// A coordinate exceeds `2^40` in magnitude, at vertex `index` of the
    /// shape; `hole` names the hole for a hole polygon.
    CoordinateOutOfRange {
        shape: usize,
        hole: Option<usize>,
        index: usize,
        value: i64,
    },
    /// Fewer than three vertices, a repeated vertex or a zero-length edge,
    /// at vertex `index` of the shape; `hole` names the hole.
    DegeneratePolygon {
        shape: usize,
        hole: Option<usize>,
        index: usize,
    },
    /// Two edges of the outline of the shape that are not neighbours meet;
    /// `first` and `second` are their indices.
    SelfIntersecting {
        shape: usize,
        first: usize,
        second: usize,
    },
    /// Hole `hole` of the shape touches the outline or another hole, or
    /// lies outside the outline.
    HoleTouchesBoundary { shape: usize, hole: usize },
    /// Shapes `first` and `second` carry different conductor IDs, their
    /// layers overlap in height, and their footprints overlap or touch:
    /// the conductors would be shorted.
    IncompatibleOverlap { first: usize, second: usize },
    /// Shapes `first` and `second` carry one conductor ID, their layers
    /// overlap in height, and their footprints overlap or touch: a
    /// surface would be counted twice.
    CoincidentConductor { first: usize, second: usize },
    /// The exact geometry of an edge or a panel of the shape is lost in
    /// the output arithmetic: a panel of positive area collapses to a
    /// line. The mesh is refused, not rounded.
    GeometryOverflow { shape: usize },
    /// The mesh would hold up to `0` panels, above what this build
    /// assembles. The count is an upper bound on the refined panels.
    MeshTooLarge(usize),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDatabaseUnit(dbu) => {
                write!(f, "database unit must be finite and positive, got {dbu}")
            }
            Self::InvalidMesh => write!(f, "max_edge_um must be positive and not NaN"),
            Self::BlankConductor(shape) => {
                write!(f, "shape {shape} has a blank conductor ID")
            }
            Self::UnknownLayer { shape, layer } => {
                write!(f, "shape {shape} names unknown conductor layer `{layer}`")
            }
            Self::InvalidLayer { shape, layer } => write!(
                f,
                "shape {shape} names conductor layer `{layer}` whose height is not finite \
                 or whose thickness is not positive"
            ),
            Self::CoordinateOutOfRange {
                shape,
                hole,
                index,
                value,
            } => write!(
                f,
                "coordinate {value} at index {index} of {} of shape {shape} exceeds the \
                 +/-2^40 limit",
                name_of(*hole)
            ),
            Self::DegeneratePolygon { shape, hole, index } => write!(
                f,
                "{} of shape {shape} has a degenerate vertex at index {index}",
                name_of(*hole)
            ),
            Self::SelfIntersecting {
                shape,
                first,
                second,
            } => write!(
                f,
                "outline edges {first} and {second} of shape {shape} cross or touch"
            ),
            Self::HoleTouchesBoundary { shape, hole } => write!(
                f,
                "hole {hole} of shape {shape} touches the outline or another hole, or lies \
                 outside the outline"
            ),
            Self::IncompatibleOverlap { first, second } => write!(
                f,
                "shapes {first} and {second} are different conductors but meet where their \
                 layers overlap in height"
            ),
            Self::CoincidentConductor { first, second } => write!(
                f,
                "shapes {first} and {second} are one conductor but meet where their layers \
                 overlap in height"
            ),
            Self::GeometryOverflow { shape } => write!(
                f,
                "a panel of shape {shape} is too small for the floating-point arithmetic"
            ),
            Self::MeshTooLarge(panels) => write!(
                f,
                "the refined mesh has up to {panels} panels, above the limit of {MAX_PANELS}"
            ),
        }
    }
}

impl std::error::Error for Error {}

fn name_of(hole: Option<usize>) -> String {
    match hole {
        Some(hole) => format!("hole {hole}"),
        None => "the outline".to_owned(),
    }
}

impl Error {
    fn of_region(shape: usize, error: RegionError) -> Self {
        match error {
            RegionError::CoordinateOutOfRange { hole, index, value } => {
                Error::CoordinateOutOfRange {
                    shape,
                    hole,
                    index,
                    value,
                }
            }
            RegionError::DegeneratePolygon { hole, index } => {
                Error::DegeneratePolygon { shape, hole, index }
            }
            RegionError::SelfIntersecting { first, second } => Error::SelfIntersecting {
                shape,
                first,
                second,
            },
            RegionError::HoleTouchesBoundary { hole } => Error::HoleTouchesBoundary { shape, hole },
        }
    }
}

/// An exact rational height on a slab boundary, `num / den` with `den > 0`.
/// Coordinates are bounded by `2^40`, so a numerator is below `2^83` and a
/// denominator below `2^41`, and every product of two of them fits an
/// `i128`.
#[derive(Debug, Clone, Copy)]
struct Fraction {
    num: i128,
    den: i128,
}

impl Fraction {
    /// Height of `segment` at `x`, which lies between its endpoints.
    fn of(segment: &Segment, x: i64) -> Self {
        let dx = i128::from(segment.b.x - segment.a.x);
        let dy = i128::from(segment.b.y - segment.a.y);
        let num = i128::from(segment.a.y) * dx + dy * i128::from(x - segment.a.x);
        if dx > 0 {
            Self { num, den: dx }
        } else {
            Self {
                num: -num,
                den: -dx,
            }
        }
    }

    /// `self - other`.
    fn minus(self, other: Self) -> Self {
        Self {
            num: self.num * other.den - other.num * self.den,
            den: self.den * other.den,
        }
    }

    fn to_f64(self) -> f64 {
        self.num as f64 / self.den as f64
    }

    /// The height as `f64`. Zero is an apex, where the two edges of a band
    /// meet exactly. A height too small for `f64` to tell from zero is
    /// lost geometry, and a negative one cannot occur.
    fn height(self) -> Result<f64, ()> {
        match self.num.cmp(&0) {
            Ordering::Equal => Ok(0.0),
            Ordering::Greater => {
                let height = self.to_f64();
                (height > 0.0).then_some(height).ok_or(())
            }
            Ordering::Less => Err(()),
        }
    }

    fn cmp(self, other: Self) -> Ordering {
        (self.num * other.den).cmp(&(other.num * self.den))
    }
}

/// One validated shape, ready to mesh.
struct Prepared {
    /// Position of the shape in the input.
    index: usize,
    conductor: usize,
    z_bottom_um: f64,
    thickness_um: f64,
    /// Counter-clockwise.
    outline: Vec<Segment>,
    /// Each clockwise, so the metal lies left of every edge.
    holes: Vec<Vec<Segment>>,
    extent: Extent,
}

/// A trapezoid of metal across one slab: between a lower and an upper
/// edge, from `x0` to `x1`.
struct Band {
    x0: i64,
    x1: i64,
    lower: [Fraction; 2],
    upper: [Fraction; 2],
}

impl Band {
    /// Heights of the band at `x0` and `x1`, in database units.
    fn heights(&self) -> Result<[f64; 2], ()> {
        Ok([
            self.upper[0].minus(self.lower[0]).height()?,
            self.upper[1].minus(self.lower[1]).height()?,
        ])
    }

    /// Columns of no more than `edge` database units across the slab and
    /// the most rows any column is cut into.
    fn cuts(&self, edge: f64) -> Result<(usize, usize), ()> {
        let [h0, h1] = self.heights()?;
        Ok((
            parts((self.x1 - self.x0) as f64, edge),
            parts(h0.max(h1), edge),
        ))
    }

    /// Panels of the band in database units, columns left to right and
    /// rows bottom to top.
    fn panels(&self, edge: f64) -> Result<Vec<Vec<[f64; 2]>>, ()> {
        let [h0, h1] = self.heights()?;
        let (x0, x1) = (self.x0 as f64, self.x1 as f64);
        let (l0, l1) = (self.lower[0].to_f64(), self.lower[1].to_f64());
        let columns = parts(x1 - x0, edge);
        let mut panels = Vec::new();
        for column in 0..columns {
            let (ta, tb) = (
                column as f64 / columns as f64,
                (column + 1) as f64 / columns as f64,
            );
            let (xa, xb) = (x0 + (x1 - x0) * ta, x0 + (x1 - x0) * tb);
            let (la, lb) = (l0 + (l1 - l0) * ta, l0 + (l1 - l0) * tb);
            let (ha, hb) = (h0 + (h1 - h0) * ta, h0 + (h1 - h0) * tb);
            let rows = parts(ha.max(hb), edge);
            for row in 0..rows {
                let (fa, fb) = (row as f64 / rows as f64, (row + 1) as f64 / rows as f64);
                panels.push(quad(
                    [xa, la + fa * ha],
                    [xb, lb + fa * hb],
                    [xb, lb + fb * hb],
                    [xa, la + fb * ha],
                ));
            }
        }
        Ok(panels)
    }
}

impl Prepared {
    fn new(
        shape: &Shape,
        index: usize,
        conductor: usize,
        layer: &ConductorLayer,
    ) -> Result<Self, Error> {
        let (outline, holes) = validate_region(&shape.outline, &shape.holes)
            .map_err(|error| Error::of_region(index, error))?;
        let outline = orient(outline, false);
        let holes = holes.into_iter().map(|hole| orient(hole, true)).collect();
        let extent = Extent::of(&outline);
        Ok(Self {
            index,
            conductor,
            z_bottom_um: layer.z_bottom_um,
            thickness_um: layer.thickness_um,
            outline,
            holes,
            extent,
        })
    }

    fn overflow(&self) -> Error {
        Error::GeometryOverflow { shape: self.index }
    }

    fn rings(&self) -> impl Iterator<Item = &[Segment]> {
        std::iter::once(&self.outline[..]).chain(self.holes.iter().map(|h| &h[..]))
    }

    /// Whether the region meets `other`: an edge of one meets an edge of
    /// the other, or one contains a vertex of the other. Rings that do not
    /// meet either are apart or one is inside the other, so one vertex
    /// each way settles containment.
    fn meets(&self, other: &Prepared) -> bool {
        self.extent.overlaps(other.extent)
            && (self.rings().any(|a| {
                other
                    .rings()
                    .any(|b| a.iter().any(|s| b.iter().any(|t| s.meets(*t))))
            }) || self.contains(other.outline[0].a)
                || other.contains(self.outline[0].a))
    }

    fn contains(&self, p: Point) -> bool {
        contains(&self.outline, p) && !self.holes.iter().any(|h| contains(h, p))
    }

    /// The x coordinates of the slab boundaries, ascending.
    fn slabs(&self) -> Vec<i64> {
        let mut xs = BTreeSet::new();
        for p in self.rings().flatten().flat_map(|s| [s.a, s.b]) {
            xs.insert(p.x);
        }
        xs.into_iter().collect()
    }

    /// The bands of the slab `x0..x1`, bottom to top. Vertical edges lie
    /// on slab boundaries; every other edge spans a slab whole or misses
    /// it, as no vertex falls inside. The rings cross a vertical line
    /// inside the slab an even number of times, so the edges pair up.
    fn bands(&self, x0: i64, x1: i64) -> Vec<Band> {
        let mut edges: Vec<[Fraction; 2]> = self
            .rings()
            .flatten()
            .filter(|s| s.a.x != s.b.x)
            .filter(|s| s.a.x.min(s.b.x) <= x0 && x1 <= s.a.x.max(s.b.x))
            .map(|s| [Fraction::of(s, x0), Fraction::of(s, x1)])
            .collect();
        edges.sort_by(|a, b| a[0].cmp(b[0]).then(a[1].cmp(b[1])));
        let (pairs, unpaired) = edges.as_chunks::<2>();
        debug_assert!(
            unpaired.is_empty(),
            "edges cross a slab an even number of times"
        );
        pairs
            .iter()
            .map(|pair| Band {
                x0,
                x1,
                lower: pair[0],
                upper: pair[1],
            })
            .collect()
    }

    /// An upper bound on the panels of one face of the shape.
    fn face_bound(&self, edge: f64) -> Result<usize, Error> {
        let xs = self.slabs();
        let mut bound = 0usize;
        for slab in xs.windows(2) {
            for band in self.bands(slab[0], slab[1]) {
                let (columns, rows) = band.cuts(edge).map_err(|()| self.overflow())?;
                bound = bound.saturating_add(columns.saturating_mul(rows));
            }
        }
        Ok(bound)
    }

    /// The number of wall panels of the shape, for edges no longer than
    /// `edge_dbu` database units and no taller than `edge_um` micrometres.
    fn wall_count(&self, edge_dbu: f64, edge_um: f64) -> usize {
        self.rings()
            .flatten()
            .map(|s| {
                parts(length_dbu(s), edge_dbu).saturating_mul(parts(self.thickness_um, edge_um))
            })
            .fold(0, usize::saturating_add)
    }

    /// Footprint panels in database units: convex counter-clockwise
    /// triangles and quadrilaterals, slabs left to right, bands bottom to
    /// top, columns left to right, rows bottom to top.
    fn footprint(&self, edge: f64) -> Result<Vec<Vec<[f64; 2]>>, Error> {
        let xs = self.slabs();
        let mut panels = Vec::new();
        for slab in xs.windows(2) {
            for band in self.bands(slab[0], slab[1]) {
                panels.extend(band.panels(edge).map_err(|()| self.overflow())?);
            }
        }
        Ok(panels)
    }
}

/// Twice the signed area of `ring`, exactly.
fn twice_area(ring: &[Segment]) -> i128 {
    ring.iter()
        .map(|s| i128::from(s.a.x) * i128::from(s.b.y) - i128::from(s.b.x) * i128::from(s.a.y))
        .sum()
}

/// `ring` turned round, and turned to start at its lowest vertex, the
/// leftmost of those, so that the shape meshes the same whatever
/// orientation and first vertex the ring was drawn with. The outline then
/// runs counter-clockwise and each hole clockwise, so the metal lies left
/// of every edge. A ring of zero area is collinear, and a collinear ring
/// doubles back on itself, so validation has already refused it.
fn orient(ring: Vec<Segment>, clockwise: bool) -> Vec<Segment> {
    let ring = if (twice_area(&ring) < 0) == clockwise {
        ring
    } else {
        ring.iter()
            .rev()
            .map(|s| Segment { a: s.b, b: s.a })
            .collect()
    };
    let start = ring
        .iter()
        .enumerate()
        .min_by_key(|&(i, s)| (s.a.y, s.a.x, i))
        .map_or(0, |(i, _)| i);
    ring[start..]
        .iter()
        .chain(ring[..start].iter())
        .copied()
        .collect()
}

fn length_dbu(segment: &Segment) -> f64 {
    let (dx, dy) = (segment.b.x - segment.a.x, segment.b.y - segment.a.y);
    ((dx as f64) * dx as f64 + (dy as f64) * dy as f64).sqrt()
}

/// Cuts `span` into equal parts no wider than `edge`; an infinite `edge`
/// leaves it whole.
fn parts(span: f64, edge: f64) -> usize {
    if !edge.is_finite() || span <= 0.0 {
        return 1;
    }
    let ratio = span / edge;
    ((ratio - 1e-9 * ratio.max(1.0)).ceil().max(1.0) as usize).min(MAX_PANELS)
}

/// A convex panel of up to four vertices, dropping a vertex that repeats
/// its neighbour, which marks the apex of a triangle.
fn quad(p0: [f64; 2], p1: [f64; 2], p2: [f64; 2], p3: [f64; 2]) -> Vec<[f64; 2]> {
    let mut vertices = Vec::with_capacity(4);
    for p in [p0, p1, p2, p3] {
        if vertices.last() != Some(&p) {
            vertices.push(p);
        }
    }
    if vertices.len() > 1 && vertices.first() == vertices.last() {
        vertices.pop();
    }
    vertices
}

/// Area, unit normal and area centroid of a convex polygon of `vertices`
/// in order: Newell's method about the first vertex for the area vector,
/// and a fan of triangles from that vertex for the centroid. `Err` when
/// the area is not positive and finite.
fn finish(vertices: &[[f64; 3]]) -> Result<(f64, [f64; 3], [f64; 3]), ()> {
    let first = vertices[0];
    let relative = |v: [f64; 3]| [v[0] - first[0], v[1] - first[1], v[2] - first[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let mut normal = [0.0; 3];
    let mut weighted = [0.0; 3];
    let mut total = 0.0;
    for i in 0..vertices.len() {
        let (a, b) = (
            relative(vertices[i]),
            relative(vertices[(i + 1) % vertices.len()]),
        );
        let c = cross(a, b);
        for axis in 0..3 {
            normal[axis] += c[axis];
        }
        if i > 0 && i + 1 < vertices.len() {
            let weight = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
            for axis in 0..3 {
                weighted[axis] +=
                    weight * (first[axis] + vertices[i][axis] + vertices[i + 1][axis]);
            }
            total += weight;
        }
    }
    let norm = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
    let area = norm / 2.0;
    if !(area > 0.0 && area.is_finite() && total > 0.0) {
        return Err(());
    }
    let mut centroid = [0.0; 3];
    for axis in 0..3 {
        centroid[axis] = weighted[axis] / total / 3.0;
    }
    Ok((area, normal.map(|n| n / norm), centroid))
}

fn panel(conductor: usize, surface: Surface, vertices: Vec<[f64; 3]>) -> Result<Panel, ()> {
    if vertices.len() < 3 {
        return Err(());
    }
    let (area, normal, centroid) = finish(&vertices)?;
    Ok(Panel {
        conductor,
        surface,
        vertices,
        area,
        normal,
        centroid,
    })
}

/// Settings shared by every shape of one mesh.
struct Meshing {
    convention: SurfaceConvention,
    /// Largest edge in database units, for the drawing.
    edge_dbu: f64,
    /// Largest edge in micrometres, for heights.
    edge_um: f64,
    /// Metres per database unit.
    dbu_m: f64,
}

impl Meshing {
    fn shape(&self, shape: &Prepared, panels: &mut Vec<Panel>) -> Result<(), Error> {
        let faces = match self.convention {
            SurfaceConvention::ThinSheet => 1,
            SurfaceConvention::FiniteThickness => 2,
        };
        let walls = shape.wall_count(self.edge_dbu, self.edge_um);
        let bound = shape.face_bound(self.edge_dbu)?;
        let total = walls.saturating_add(bound.saturating_mul(faces));
        if total > MAX_PANELS {
            return Err(Error::MeshTooLarge(total));
        }
        let footprint = shape.footprint(self.edge_dbu)?;
        self.faces(shape, &footprint, panels)?;
        self.walls(shape, panels)
    }

    /// The mid-plane sheet, or the top face then the bottom face with its
    /// vertices reversed, so the normal points down.
    fn faces(
        &self,
        shape: &Prepared,
        footprint: &[Vec<[f64; 2]>],
        panels: &mut Vec<Panel>,
    ) -> Result<(), Error> {
        let to_m = |um: f64| um * MICROMETRE;
        let lift = |polygon: &[[f64; 2]], z: f64| -> Vec<[f64; 3]> {
            polygon
                .iter()
                .map(|&[x, y]| [x * self.dbu_m, y * self.dbu_m, z])
                .collect()
        };
        match self.convention {
            SurfaceConvention::ThinSheet => {
                let z = to_m(shape.z_bottom_um + shape.thickness_um / 2.0);
                for polygon in footprint {
                    panels.push(
                        panel(shape.conductor, Surface::Midplane, lift(polygon, z))
                            .map_err(|()| shape.overflow())?,
                    );
                }
            }
            SurfaceConvention::FiniteThickness => {
                let top = to_m(shape.z_bottom_um + shape.thickness_um);
                let low = to_m(shape.z_bottom_um);
                for polygon in footprint {
                    panels.push(
                        panel(shape.conductor, Surface::Top, lift(polygon, top))
                            .map_err(|()| shape.overflow())?,
                    );
                }
                for polygon in footprint {
                    let mut reversed = lift(polygon, low);
                    reversed.reverse();
                    panels.push(
                        panel(shape.conductor, Surface::Bottom, reversed)
                            .map_err(|()| shape.overflow())?,
                    );
                }
            }
        }
        Ok(())
    }

    /// A wall along every edge of every ring, cut along the edge and from
    /// the bottom face up to the top face, the vertices ordered so that
    /// the normal points away from the metal.
    fn walls(&self, shape: &Prepared, panels: &mut Vec<Panel>) -> Result<(), Error> {
        if self.convention == SurfaceConvention::ThinSheet {
            return Ok(());
        }
        let to_m = |um: f64| um * MICROMETRE;
        let low = to_m(shape.z_bottom_um);
        let top = to_m(shape.z_bottom_um + shape.thickness_um);
        for segment in shape.rings().flatten() {
            let along = parts(length_dbu(segment), self.edge_dbu);
            let up = parts(shape.thickness_um, self.edge_um);
            let at = |t: f64| {
                [
                    (segment.a.x as f64 + (segment.b.x - segment.a.x) as f64 * t) * self.dbu_m,
                    (segment.a.y as f64 + (segment.b.y - segment.a.y) as f64 * t) * self.dbu_m,
                ]
            };
            for k in 0..along {
                let (p, q) = (
                    at(k as f64 / along as f64),
                    at((k + 1) as f64 / along as f64),
                );
                for j in 0..up {
                    // The top row ends exactly on the top face.
                    let z0 = if j == 0 {
                        low
                    } else {
                        low + (top - low) * j as f64 / up as f64
                    };
                    let z1 = if j + 1 == up {
                        top
                    } else {
                        low + (top - low) * (j + 1) as f64 / up as f64
                    };
                    let lifted = vec![
                        [p[0], p[1], z0],
                        [q[0], q[1], z0],
                        [q[0], q[1], z1],
                        [p[0], p[1], z1],
                    ];
                    panels.push(
                        panel(shape.conductor, Surface::Sidewall, lifted)
                            .map_err(|()| shape.overflow())?,
                    );
                }
            }
        }
        Ok(())
    }
}

#[derive(Default)]
struct Conductors {
    names: Vec<String>,
    by_name: HashMap<String, usize>,
}

impl Conductors {
    /// Index of `name`, appended on its first appearance.
    fn index_of(&mut self, name: &str) -> usize {
        if let Some(&index) = self.by_name.get(name) {
            return index;
        }
        let index = self.names.len();
        self.names.push(name.to_owned());
        self.by_name.insert(name.to_owned(), index);
        index
    }
}

/// Cuts `geometry` into panels.
///
/// # Errors
///
/// Every setting, layer, geometry and overlap fault is an [`Error`], and
/// so is a mesh above the build's panel limit or a panel too small for
/// the output arithmetic; nothing is returned for a refused geometry.
pub fn mesh(geometry: &Geometry<'_>, control: &MeshControl) -> Result<PanelMesh, Error> {
    if !(geometry.dbu_um.is_finite() && geometry.dbu_um > 0.0) {
        return Err(Error::InvalidDatabaseUnit(geometry.dbu_um));
    }
    if !(control.max_edge_um > 0.0 && !control.max_edge_um.is_nan()) {
        return Err(Error::InvalidMesh);
    }
    let layers: HashMap<&str, &ConductorLayer> = geometry
        .stackup
        .conductors
        .iter()
        .map(|layer| (layer.name.as_str(), layer))
        .collect();
    let mut conductors = Conductors::default();
    let mut shapes = Vec::with_capacity(geometry.shapes.len());
    for (index, shape) in geometry.shapes.iter().enumerate() {
        if shape.conductor.trim().is_empty() {
            return Err(Error::BlankConductor(index));
        }
        let layer =
            layers
                .get(shape.layer.as_str())
                .copied()
                .ok_or_else(|| Error::UnknownLayer {
                    shape: index,
                    layer: shape.layer.clone(),
                })?;
        if !(layer.z_bottom_um.is_finite()
            && layer.thickness_um.is_finite()
            && layer.thickness_um > 0.0)
        {
            return Err(Error::InvalidLayer {
                shape: index,
                layer: shape.layer.clone(),
            });
        }
        let conductor = conductors.index_of(&shape.conductor);
        shapes.push(Prepared::new(shape, index, conductor, layer)?);
    }

    for first in 0..shapes.len() {
        for second in first + 1..shapes.len() {
            let (a, b) = (&shapes[first], &shapes[second]);
            let (a_top, b_top) = (
                a.z_bottom_um + a.thickness_um,
                b.z_bottom_um + b.thickness_um,
            );
            if a.z_bottom_um <= b_top && b.z_bottom_um <= a_top && a.meets(b) {
                return Err(if a.conductor == b.conductor {
                    Error::CoincidentConductor { first, second }
                } else {
                    Error::IncompatibleOverlap { first, second }
                });
            }
        }
    }

    let meshing = Meshing {
        convention: geometry.surface,
        edge_dbu: control.max_edge_um / geometry.dbu_um,
        edge_um: control.max_edge_um,
        dbu_m: geometry.dbu_um * MICROMETRE,
    };
    let mut panels = Vec::new();
    for shape in &shapes {
        meshing.shape(shape, &mut panels)?;
    }
    Ok(PanelMesh {
        conductors: conductors.names,
        panels,
    })
}
