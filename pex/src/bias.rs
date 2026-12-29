//! Etch bias: the shape a conductor has after its layer is etched, as
//! against the shape that was drawn.
//!
//! [`ConductorLayer::etch_bias_um`](crate::stackup::ConductorLayer::etch_bias_um)
//! states the bias of a layer, and [`apply`] moves an outline with its
//! holes by it. [`capacitance::mesh`](crate::capacitance::mesh) does this
//! for every shape from the bias of its layer;
//! [`resistance::extract_biased`](crate::resistance::extract_biased) and
//! [`Conductor::biased`](crate::resistance::Conductor::biased) do it for a
//! sheet. A bias of zero moves nothing.
//!
//! # The quantity
//!
//! `etch_bias_um` is how far the etch moves each edge of a shape drawn on
//! the layer, in micrometres, and it is positive outwards. A positive bias
//! leaves more metal than was drawn: the outline moves away from the metal
//! and every hole shrinks. A negative bias takes metal away, as an
//! overetch does. So a line drawn `W` wide is `W + 2 b` wide as etched and
//! a slot drawn `S` wide is `S − 2 b` wide, `b` the bias of the layer: the
//! number is the movement of one edge, and the width of a line changes by
//! twice it.
//!
//! This is the convention of polygon sizing in the DRC language of KLayout,
//! which its reference calls "per-edge biasing": "It will apply a bias per
//! edge of the polygons and return the biased layer", a positive bias grows
//! the polygons, and a corner of 90 degrees is left as it is (KLayout, DRC
//! Reference, Layer objects, `sized`,
//! <https://www.klayout.de/doc-qt5/about/drc_ref_layer.html#sized>, read on
//! 2026-12-25). The Interconnect Technology Format (ITF) states the same
//! quantity for each sidewall with the opposite sign, "an etch of each
//! sidewall, µm, positive shrinking the drawn width", as the `fsv` reader of
//! OpenROAD documents it (`openroad/fsv/include/fsv/Stack.h` at
//! `b906974c04aec44d56c15c32bdc40e50ff9ca246`); an ITF stack is written
//! here as `etch_bias_um = -ETCH`.
//!
//! # What moves
//!
//! Every edge moves the bias along its outward normal, away from the metal,
//! a hole's edges included: the outline grows and each hole shrinks. A
//! moved edge is parallel to the drawn one, whatever its slope. A corner
//! where the metal turns is where its two moved edges meet, and so moves
//! diagonally: a corner of 90 degrees by the bias on each axis, a convex
//! corner away from the metal under a positive bias and into it under a
//! negative one, a concave corner the other way round. A vertex the ring
//! runs straight through moves with its edge. The biased shape has the
//! vertices of the drawn one, in the same order and orientation: none is
//! added and none is lost, so that a mesh of the biased shape is cut where
//! a mesh of the same shape drawn at its final size is.
//!
//! # Sloped edges
//!
//! An edge of any slope is biased, a corner of 45 degrees as one of 90
//! degrees. The move of an edge is the vector of the length of the bias
//! along its normal, and a corner is where the lines of its two moved edges
//! cross. Both are rounded to database units, as [Rounding](#rounding)
//! says. A horizontal or a vertical edge moves by the bias on one axis
//! alone, and nothing of it is rounded: in a shape with edges of other
//! slopes too, each horizontal or vertical edge stays so and moves by
//! exactly the bias. With zero bias a shape of any slopes is taken as drawn.
//!
//! # Rounding
//!
//! Each component of the move of an edge is rounded to the nearest database
//! unit, halves away from zero, in exact integer arithmetic, and each corner
//! likewise. A moved edge is therefore parallel to the drawn one and within
//! `√2 / 2` of a unit of where the bias exactly puts it, a vector of two
//! components each within a half unit: the largest error in the position of
//! an edge. A corner is within `√2 / 2` of a unit of the crossing of the
//! moved edges. An edge of 45 degrees moved `d` units goes `d / √2` on each
//! axis, rounded.
//!
//! The moved line of an edge parallel to an axis or at 45 degrees passes
//! through database points at every step of the drawn direction, and in a
//! shape whose every edge is of one of those kinds every corner is a
//! database point: its biased shape is its moved edges, exactly. At another
//! slope the crossing of two moved edges is generally off the grid, and the
//! biased edge, drawn from corner to rounded corner, is turned from its
//! moved line by the rounding. A point within a drawn edge moves with the
//! edge to a database point of the moved line, which lies on the biased
//! edge only when both corners of the edge are on that line; an edge
//! terminal within an edge of which they are not is an [`Error::EdgeOffGrid`],
//! as [`Conductor::biased`](crate::resistance::Conductor::biased) reports.
//!
//! # Sharp corners
//!
//! Where a ring turns by `t`, the etched corner is `b / cos(t / 2)` from the
//! drawn one. A turn of more than 150 degrees, a tip or a notch of less than
//! 30 degrees, is refused as [`Error::SharpCorner`] naming the corner: its
//! etched corner would be over `1 / cos 75°`, nearly four, times the bias
//! from where it was drawn. The reader of a `PATH` bevels such a turn
//! ([`gds`](crate::gds)); the bias keeps every vertex, so refuses it. An
//! octagon, a chamfered rectangle and a triangle with no angle under 30
//! degrees pass.
//!
//! # Database units
//!
//! Coordinates are integers, so the bias is a whole number of database
//! units, `etch_bias_um / dbu_um`. One that is not is an
//! [`Error::FractionalBias`], refused and never rounded: a rounded bias is
//! another process than the one written. The quotient of two `f64` values
//! carries representation error, `0.07 / 0.01` being 7.000000000000001, so
//! a quotient within [`FRACTION_TOLERANCE`] of a whole number is that
//! number; the tolerance is 1e-9 of the larger of 1 and that number, and a
//! quotient further than that from every whole number is fractional. A bias
//! that is NaN or infinite is an [`Error::NonFiniteBias`] and a `dbu_um`
//! that is not finite and positive an [`Error::InvalidDatabaseUnit`].
//!
//! # What is refused
//!
//! The biased shape is to be what the drawn one is, one region with as many
//! holes as were drawn, each inside it and apart from the others, so that
//! its panels and its sheet keep their meaning. A bias that would change
//! that is refused, not repaired:
//!
//! * a corner that turns by more than 150 degrees, [`Error::SharpCorner`],
//!   as [Sharp corners](#sharp-corners) says;
//! * an outline left with no area, [`Error::Vanished`]: the bias removes
//!   the shape, as a negative bias does a bar drawn no wider than twice it;
//! * an outline that crosses itself, [`Error::Split`]: a negative bias cuts
//!   a neck or an arm drawn narrower than twice it, in two or away, and a
//!   positive one closes a bay narrower than twice it;
//! * a hole left with no area, [`Error::ClosedHole`], or crossed,
//!   [`Error::SplitHole`]: a positive bias closes a slot drawn no wider than
//!   twice it and splits one with a waist drawn narrower, and a negative one
//!   lets a hole close round a bridge of metal drawn narrower than twice it;
//! * a hole that meets the outline or another hole,
//!   [`Error::HoleTouchesBoundary`]: a negative bias lets a hole grow into
//!   the edge of the shape or into its neighbour.
//!
//! The test is exact. An outline or a hole is moved by meeting its moved
//! edges, and the result is taken only when every moved edge runs as it
//! was drawn, before any rounding, and the moved ring is simple: then it is
//! the shape moved, which the unit tests hold against the cells of the
//! shape moved one by one. A part of the shape drawn narrower than twice the
//! bias is not quietly done away with, then: the shape is refused. A ring
//! that loses all its area is gone when it is made of horizontal and
//! vertical edges, or is convex: then its etched ring has turned round. A
//! ring of other slopes that is not convex and loses all its area is
//! refused as crossed.
//!
//! # Example
//!
//! ```
//! use pex::bias;
//! use pex::resistance::Point;
//!
//! let outline = vec![
//!     Point::new(0, 0),
//!     Point::new(1000, 0),
//!     Point::new(1000, 500),
//!     Point::new(0, 500),
//! ];
//! let hole = vec![
//!     Point::new(400, 150),
//!     Point::new(600, 150),
//!     Point::new(600, 350),
//!     Point::new(400, 350),
//! ];
//!
//! // 0.05 µm on a database unit of 1 nm: every edge of the outline moves
//! // 50 units away from the metal and every edge of the hole 50 units in.
//! let grown = bias::apply(&outline, std::slice::from_ref(&hole), 0.05, 0.001).unwrap();
//! assert_eq!(grown.outline[0], Point::new(-50, -50));
//! assert_eq!(grown.outline[2], Point::new(1050, 550));
//! assert_eq!(grown.holes[0][0], Point::new(450, 200));
//! assert_eq!(grown.holes[0][2], Point::new(550, 300));
//!
//! let shrunk = bias::apply(&outline, &[hole], -0.05, 0.001).unwrap();
//! assert_eq!(shrunk.outline[0], Point::new(50, 50));
//! assert_eq!(shrunk.holes[0][0], Point::new(350, 100));
//!
//! // A strip at 45 degrees, with vertical ends, grown by the same bias:
//! // its ends move 50 units out, each 45 degree edge goes 50 / √2, 35
//! // units on each axis, and each corner is where the moved edges cross.
//! let strip = vec![
//!     Point::new(0, 0),
//!     Point::new(3000, 3000),
//!     Point::new(3000, 5000),
//!     Point::new(0, 2000),
//! ];
//! let grown = bias::apply(&strip, &[], 0.05, 0.001).unwrap();
//! assert_eq!(grown.outline[1], Point::new(3050, 2980));
//! assert_eq!(grown.outline[3], Point::new(-50, 2020));
//!
//! // A bias that is not a whole number of database units is refused.
//! let error = bias::apply(&outline, &[], 0.0005, 0.001).unwrap_err();
//! assert_eq!(
//!     error,
//!     bias::Error::FractionalBias {
//!         etch_bias_um: 0.0005,
//!         dbu_um: 0.001
//!     }
//! );
//! ```

use std::fmt;

use crate::resistance::{
    contains, in_range, name_of, twice_area, validate_polygon, validate_region, Point, RegionError,
    Segment, COORDINATE_LIMIT,
};

/// A bias is a whole number of database units when its size in units is
/// within this fraction of one, of the larger of 1 and that number.
pub const FRACTION_TOLERANCE: f64 = 1e-9;

/// A ring with an edge of another slope than an axis is moved in `i128`
/// arithmetic up to this bias; a larger one takes every corner of it past
/// the coordinate limit, and is refused as such.
const SLOPED_BIAS_LIMIT: i128 = 4 * COORDINATE_LIMIT as i128;

/// A vector of the integer geometry, as a component on each axis.
type Vector = (i128, i128);

/// The etch bias of one layer, in whole database units.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EtchBias {
    units: i64,
}

/// An outline with its holes, in integer coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    /// The outline.
    pub outline: Vec<Point>,
    /// The holes, in input order.
    pub holes: Vec<Vec<Point>>,
}

/// Why an etch bias was not applied to a shape.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `dbu_um` is not finite and strictly positive.
    InvalidDatabaseUnit(f64),
    /// The bias is NaN or infinite.
    NonFiniteBias(f64),
    /// The bias is not a whole number of database units, within
    /// [`FRACTION_TOLERANCE`].
    FractionalBias {
        /// The bias, in micrometres.
        etch_bias_um: f64,
        /// The length of one database unit, in micrometres.
        dbu_um: f64,
    },
    /// Vertex `vertex` of the outline, or of hole `hole`, is a corner
    /// where the ring turns by more than 150 degrees.
    SharpCorner { hole: Option<usize>, vertex: usize },
    /// The outline as drawn is not a region `pex::resistance` accepts.
    InvalidRegion(RegionError),
    /// A coordinate of the biased shape is beyond the `2^40` limit, at
    /// vertex `index` of the outline or of hole `hole`. A bias beyond
    /// four times the limit on a ring with a sloped edge is reported at
    /// vertex 0, with the bias as the value.
    CoordinateOutOfRange {
        hole: Option<usize>,
        index: usize,
        value: i64,
    },
    /// The biased outline has no area left: the bias removes the shape.
    Vanished,
    /// The biased outline crosses itself: the bias splits the shape, or
    /// cuts away a part of it drawn narrower than twice the bias.
    Split,
    /// The biased hole `hole` has no area left.
    ClosedHole {
        /// The hole, in input order.
        hole: usize,
    },
    /// The biased hole `hole` crosses itself: the bias splits it, or
    /// closes part of it.
    SplitHole {
        /// The hole, in input order.
        hole: usize,
    },
    /// The biased hole `hole` meets the outline or another hole.
    HoleTouchesBoundary {
        /// The hole, in input order.
        hole: usize,
    },
    /// A terminal lies within edge `edge` of the outline, or of hole
    /// `hole`, and a corner of the biased edge is off the line the bias
    /// moves the edge to: no database point of that line is on the biased
    /// edge, so the terminal cannot follow it.
    EdgeOffGrid { hole: Option<usize>, edge: usize },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDatabaseUnit(dbu) => {
                write!(f, "database unit must be finite and positive, got {dbu}")
            }
            Self::NonFiniteBias(bias) => write!(f, "etch bias must be finite, got {bias}"),
            Self::FractionalBias {
                etch_bias_um,
                dbu_um,
            } => write!(
                f,
                "etch bias {etch_bias_um} um is not a whole number of {dbu_um} um database units"
            ),
            Self::SharpCorner { hole, vertex } => write!(
                f,
                "corner {vertex} of {} turns by more than 150 degrees: the etched corner would \
                 be nearly four times the bias from the drawn one",
                name_of(*hole)
            ),
            Self::InvalidRegion(error) => write!(
                f,
                "the drawn shape is not a region: {}",
                crate::resistance::Error::from(*error)
            ),
            Self::CoordinateOutOfRange { hole, index, value } => write!(
                f,
                "etched coordinate {value} at index {index} of {} exceeds the +/-2^40 limit",
                name_of(*hole)
            ),
            Self::Vanished => write!(f, "the etch bias leaves the shape no area"),
            Self::Split => write!(
                f,
                "the etched outline crosses itself: the bias splits the shape or cuts away a \
                 part drawn narrower than twice the bias"
            ),
            Self::ClosedHole { hole } => write!(f, "the etch bias closes hole {hole}"),
            Self::SplitHole { hole } => write!(
                f,
                "etched hole {hole} crosses itself: the bias splits it or closes part of it"
            ),
            Self::HoleTouchesBoundary { hole } => {
                write!(f, "etched hole {hole} meets the outline or another hole")
            }
            Self::EdgeOffGrid { hole, edge } => write!(
                f,
                "etched edge {edge} of {} is off the database grid, so a terminal within it \
                 cannot follow it",
                name_of(*hole)
            ),
        }
    }
}

impl std::error::Error for Error {}

/// Applies an etch bias of `etch_bias_um` micrometres to the outline with
/// holes `outline` and `holes`, whose coordinates are in database units of
/// `dbu_um` micrometres.
///
/// # Errors
///
/// Returns an [`Error`] for a bias that is not a whole number of database
/// units, for a corner that turns by more than 150 degrees, and for a bias
/// that would leave the shape with another topology than the one drawn; the
/// module documentation lists them. The outline as drawn is validated
/// first, and a fault of it is an [`Error::InvalidRegion`].
pub fn apply(
    outline: &[Point],
    holes: &[Vec<Point>],
    etch_bias_um: f64,
    dbu_um: f64,
) -> Result<Region, Error> {
    EtchBias::new(etch_bias_um, dbu_um)?.apply(outline, holes)
}

impl EtchBias {
    /// The etch bias of `etch_bias_um` micrometres on a database unit of
    /// `dbu_um` micrometres.
    ///
    /// # Errors
    ///
    /// [`Error::InvalidDatabaseUnit`] if `dbu_um` is not finite and
    /// positive, [`Error::NonFiniteBias`] if the bias is not finite, and
    /// [`Error::FractionalBias`] if the bias is not a whole number of
    /// database units.
    pub fn new(etch_bias_um: f64, dbu_um: f64) -> Result<Self, Error> {
        if !(dbu_um.is_finite() && dbu_um > 0.0) {
            return Err(Error::InvalidDatabaseUnit(dbu_um));
        }
        if !etch_bias_um.is_finite() {
            return Err(Error::NonFiniteBias(etch_bias_um));
        }
        if etch_bias_um == 0.0 {
            return Ok(Self { units: 0 });
        }
        let units = etch_bias_um / dbu_um;
        let whole = units.round();
        if !units.is_finite() || (units - whole).abs() > FRACTION_TOLERANCE * whole.abs().max(1.0) {
            return Err(Error::FractionalBias {
                etch_bias_um,
                dbu_um,
            });
        }
        Ok(Self {
            units: whole as i64,
        })
    }

    /// The bias in database units.
    pub fn units(&self) -> i64 {
        self.units
    }

    /// Whether the bias is zero and moves nothing.
    pub fn is_zero(&self) -> bool {
        self.units == 0
    }

    /// Moves the outline with holes `outline` and `holes` by the bias.
    ///
    /// # Errors
    ///
    /// As [`apply`].
    pub fn apply(&self, outline: &[Point], holes: &[Vec<Point>]) -> Result<Region, Error> {
        let (outline, holes) = validate_region(outline, holes).map_err(Error::InvalidRegion)?;
        if self.units == 0 {
            return Ok(points_of(&outline, &holes));
        }
        Moved::of(self, &outline, &holes)?.region(&outline, &holes, self.units)
    }

    /// How far the edges of `ring` move along their right normal, which
    /// points away from the metal: the metal is on the left of the edges
    /// of an outline drawn counter-clockwise and of a hole drawn clockwise,
    /// and on the right otherwise.
    fn shift(&self, ring: &[Segment], outline: bool) -> i128 {
        let metal_left = (twice_area(ring) > 0) == outline;
        if metal_left {
            i128::from(self.units)
        } else {
            -i128::from(self.units)
        }
    }
}

/// The rings of a validated drawn region, each moved by a bias.
pub(crate) struct Moved {
    outline: Offset,
    holes: Vec<Offset>,
}

impl Moved {
    /// The rings `outline` and `holes` moved by the bias, which is not zero.
    pub(crate) fn of(
        bias: &EtchBias,
        outline: &[Segment],
        holes: &[Vec<Segment>],
    ) -> Result<Self, Error> {
        Ok(Self {
            outline: Offset::of(outline, bias.shift(outline, true), None)?,
            holes: holes
                .iter()
                .enumerate()
                .map(|(hole, ring)| Offset::of(ring, bias.shift(ring, false), Some(hole)))
                .collect::<Result<_, _>>()?,
        })
    }

    /// The moved region, checked: every ring within the coordinate limit
    /// and of the fate it is allowed under a bias of `units`, and the rings
    /// as a region again.
    pub(crate) fn region(
        &self,
        outline: &[Segment],
        holes: &[Vec<Segment>],
        units: i64,
    ) -> Result<Region, Error> {
        for (hole, ring) in std::iter::once((None, &self.outline)).chain(
            self.holes
                .iter()
                .enumerate()
                .map(|(hole, ring)| (Some(hole), ring)),
        ) {
            for (index, corner) in ring.corners.iter().enumerate() {
                if !in_range(corner.x, corner.y) {
                    return Err(Error::CoordinateOutOfRange {
                        hole,
                        index,
                        value: corner.x.wrapping_abs().max(corner.y.wrapping_abs()),
                    });
                }
            }
        }
        let outcome = fate(outline, &self.outline, None, units);
        if outcome != Fate::Whole {
            return Err(lost(outcome, None));
        }
        for (hole, (drawn, moved)) in holes.iter().zip(&self.holes).enumerate() {
            let outcome = fate(drawn, moved, Some(hole), units);
            if outcome != Fate::Whole {
                return Err(lost(outcome, Some(hole)));
            }
        }
        let region = Region {
            outline: self.outline.corners.clone(),
            holes: self.holes.iter().map(|ring| ring.corners.clone()).collect(),
        };
        match validate_region(&region.outline, &region.holes) {
            Err(RegionError::HoleTouchesBoundary { hole }) => {
                Err(Error::HoleTouchesBoundary { hole })
            }
            Err(RegionError::CoordinateOutOfRange { hole, index, value }) => {
                Err(Error::CoordinateOutOfRange { hole, index, value })
            }
            Err(RegionError::DegeneratePolygon { hole, .. }) => Err(lost(Fate::Crossed, hole)),
            Err(RegionError::SelfIntersecting { .. }) => Err(Error::Split),
            Ok(_) => Ok(region),
        }
    }

    /// Where the bias takes `p`, a vertex of the validated drawn region
    /// with rings `outline` and `holes` or a point inside one of their
    /// edges: a vertex as a vertex and a point of an edge with its edge.
    /// `Ok(None)` when `p` lies on neither, for the caller's own check of
    /// the boundary to report.
    ///
    /// # Errors
    ///
    /// [`Error::EdgeOffGrid`] when `p` is inside an edge a corner of which
    /// the rounding takes off the line the bias moves the edge to.
    pub(crate) fn on_boundary(
        &self,
        outline: &[Segment],
        holes: &[Vec<Segment>],
        p: Point,
    ) -> Result<Option<Point>, Error> {
        let rings = std::iter::once((None, outline, &self.outline)).chain(
            holes
                .iter()
                .zip(&self.holes)
                .enumerate()
                .map(|(hole, (ring, offset))| (Some(hole), ring.as_slice(), offset)),
        );
        for (hole, ring, offset) in rings {
            if let Some(index) = ring.iter().position(|s| s.a == p) {
                return Ok(Some(offset.corners[index]));
            }
            if let Some(edge) = ring.iter().position(|s| inside(*s, p)) {
                if !offset.edge_on_line(edge) {
                    return Err(Error::EdgeOffGrid { hole, edge });
                }
                let (dx, dy) = offset.shifts[edge];
                return Ok(Some(moved(p, dx, dy)));
            }
        }
        Ok(None)
    }
}

/// What a bias did to one ring of the drawn shape.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fate {
    /// It is a ring of the kind it was drawn as: one outline, or one hole.
    Whole,
    /// It has no area left of that kind.
    Gone,
    /// It crosses itself, or an edge of it no longer runs as drawn: the
    /// bias cuts it.
    Crossed,
}

/// The fault of a ring of fate `fate`, the outline or hole `hole`.
fn lost(fate: Fate, hole: Option<usize>) -> Error {
    match (fate, hole) {
        (Fate::Gone, None) => Error::Vanished,
        (Fate::Gone, Some(hole)) => Error::ClosedHole { hole },
        (_, None) => Error::Split,
        (_, Some(hole)) => Error::SplitHole { hole },
    }
}

/// What the bias did to `moved`, the image of the drawn ring `drawn`.
///
/// An outline is gone when, shrunk, nothing is left in it, and a hole when,
/// shrunk, nothing is left in it: a ring gone is reported before how its
/// moved edges cross, which says nothing once they do, and is known by
/// [`gone`]. Otherwise the ring is crossed when a moved edge no longer runs
/// as drawn, when the moved ring is not simple, or when it runs the other
/// way round, and whole when every moved edge runs as drawn and they meet
/// in a simple ring of the orientation drawn.
fn fate(drawn: &[Segment], moved: &Offset, hole: Option<usize>, units: i64) -> Fate {
    let shrink = match hole {
        None => -units,
        Some(_) => units,
    };
    if shrink > 0 && gone(drawn, moved, i128::from(shrink)) {
        return Fate::Gone;
    }
    let turned_round = twice_area(&moved.segments()) * twice_area(drawn) <= 0;
    if !moved.runs_as_drawn() || turned_round || validate_polygon(&moved.corners, hole).is_err() {
        Fate::Crossed
    } else {
        Fate::Whole
    }
}

/// Whether shrinking the inside of `drawn` by `s` on every side leaves
/// nothing, under its image `moved`. A ring of horizontal and vertical
/// edges shrinks as its cells do ([`shrinks_to_nothing`]). Any other ring
/// is taken to be gone only when it is convex, by [`inset_is_empty`]. A
/// ring of other slopes that is not convex is never taken to be gone: with
/// all its area lost it is crossed.
fn gone(drawn: &[Segment], moved: &Offset, s: i128) -> bool {
    if drawn.iter().all(|s| s.a.x == s.b.x || s.a.y == s.b.y) {
        shrinks_to_nothing(drawn, s)
    } else {
        convex(drawn) && inset_is_empty(drawn, moved)
    }
}

/// Whether every corner of the ring turns the way of its orientation or
/// runs straight, which a simple ring that is convex does, and only one.
fn convex(ring: &[Segment]) -> bool {
    let orientation = twice_area(ring).signum();
    (0..ring.len()).all(|index| {
        cross(
            direction(ring[(index + ring.len() - 1) % ring.len()]),
            direction(ring[index]),
        ) * orientation
            >= 0
    })
}

/// Whether nothing is left of the inside of the convex ring `drawn` once
/// every edge is where its move in `moved` puts it, parallel to itself:
/// the half-plane each moved edge bounds on the inside of the ring is to
/// hold no point in common with the others. The drawn ring is bounded, so
/// a region left, if any, is bounded and has a corner where two moved
/// edges cross; the region is empty when no crossing of two moved edges
/// lies on the inside of every moved edge. Each crossing is `base + t`
/// times the direction of its first edge, `t = num / den`, and is on the
/// inside of edge `k` when the normal of `k` turned towards the inside
/// gives a negative value there; the products are of 256 bits. The cost
/// is cubic in the edges of the ring, and is paid only for a convex ring
/// of sloped edges that is being lost.
fn inset_is_empty(drawn: &[Segment], moved: &Offset) -> bool {
    let count = drawn.len();
    let orientation = twice_area(drawn).signum();
    let lines: Vec<(Vector, Vector, Vector)> = (0..count)
        .map(|index| {
            let unit = primitive(drawn[index]);
            let base = (
                i128::from(drawn[index].a.x) + moved.shifts[index].0,
                i128::from(drawn[index].a.y) + moved.shifts[index].1,
            );
            (base, unit, (unit.1, -unit.0))
        })
        .collect();
    (0..count).all(|i| {
        ((i + 1)..count).all(|j| {
            let ((a, e, _), (b, f, _)) = (lines[i], lines[j]);
            let den = cross(e, f);
            den == 0 || {
                let num = cross((b.0 - a.0, b.1 - a.1), f);
                (0..count).any(|k| {
                    let (c, _, normal) = lines[k];
                    let value = wide_add(
                        wide(dot(normal, (a.0 - c.0, a.1 - c.1)), den),
                        wide(num, cross(e, lines[k].1)),
                    );
                    orientation * den.signum() * wide_sign(value) > 0
                })
            }
        })
    })
}

/// Whether shrinking the inside of the simple ring `ring` by `s` on every
/// side leaves nothing of any area.
///
/// Shrinking by a square shrinks by its horizontal and by its vertical
/// side in turn. Between two consecutive y coordinates of its vertices
/// the ring covers runs of whole columns, which the first side shrinks to
/// `[a + s, b − s]`. The second shrinks the bands of y in which such a
/// run covers `x`, in a row, to `2 s` less. Between two consecutive ends
/// `e` and `e'` of shrunk runs the bands that cover `x` are those that
/// cover both, since a run holding `x` holds `e` and `e'`; so something of
/// area survives where some `e` and `e'` are covered, each by a run of
/// its own, over bands in a row more than `2 s` tall.
fn shrinks_to_nothing(ring: &[Segment], s: i128) -> bool {
    let doubled: Vec<Segment> = ring
        .iter()
        .map(|segment| Segment {
            a: Point::new(segment.a.x * 2, segment.a.y * 2),
            b: Point::new(segment.b.x * 2, segment.b.y * 2),
        })
        .collect();
    let lines = |axis: fn(Point) -> i64| -> Vec<i64> {
        let mut lines: Vec<i64> = ring
            .iter()
            .flat_map(|segment| [axis(segment.a), axis(segment.b)])
            .collect();
        lines.sort_unstable();
        lines.dedup();
        lines
    };
    let xs = lines(|p| p.x);
    let ys = lines(|p| p.y);
    // The shrunk runs of each band of y, each an `[a + s, b − s]`, and
    // the ends of every one of them.
    let mut bands: Vec<Vec<[i128; 2]>> = Vec::with_capacity(ys.len().saturating_sub(1));
    let mut ends: Vec<i128> = Vec::new();
    for band in ys.windows(2) {
        let y = 2 * band[0] + 1;
        let mut runs: Vec<[i128; 2]> = Vec::new();
        let mut in_run = false;
        for column in xs.windows(2) {
            if !contains(&doubled, Point::new(2 * column[0] + 1, y)) {
                in_run = false;
            } else if in_run {
                runs.last_mut().expect("a run is open")[1] = i128::from(column[1]);
            } else {
                runs.push([i128::from(column[0]), i128::from(column[1])]);
                in_run = true;
            }
        }
        let shrunk: Vec<[i128; 2]> = runs
            .into_iter()
            .filter(|[a, b]| b - a > 2 * s)
            .map(|[a, b]| [a + s, b - s])
            .collect();
        ends.extend(shrunk.iter().flatten().copied());
        bands.push(shrunk);
    }
    ends.sort_unstable();
    ends.dedup();
    !ends.windows(2).any(|pair| {
        let (e, e_next) = (pair[0], pair[1]);
        let mut height: i128 = 0;
        ys.windows(2).zip(&bands).any(|(band, runs)| {
            height = if runs.iter().any(|[a, b]| *a <= e && e <= *b)
                && runs.iter().any(|[a, b]| *a <= e_next && e_next <= *b)
            {
                height + i128::from(band[1] - band[0])
            } else {
                0
            };
            height > 2 * s
        })
    })
}

/// The vertices of the rings `outline` and `holes`, in their order.
fn points_of(outline: &[Segment], holes: &[Vec<Segment>]) -> Region {
    Region {
        outline: outline.iter().map(|s| s.a).collect(),
        holes: holes
            .iter()
            .map(|ring| ring.iter().map(|s| s.a).collect())
            .collect(),
    }
}

/// The move of `segment` along its right normal: the vector of length
/// `shift` in that direction, each component rounded to the nearest
/// database unit. Nothing is rounded for a horizontal or a vertical edge.
fn edge_shift(segment: &Segment, shift: i128) -> Vector {
    let (dx, dy) = direction(*segment);
    if dy == 0 {
        (0, -shift * dx.signum())
    } else if dx == 0 {
        (shift * dy.signum(), 0)
    } else {
        (scaled(shift, dy, (dx, dy)), scaled(shift, -dx, (dx, dy)))
    }
}

/// `length * part / |d|` to the nearest integer, halves away from zero,
/// exactly: the greatest `r` with `(r - 1/2) |d| <= |length * part|`. The
/// length is at most [`SLOPED_BIAS_LIMIT`] and a component of `d` at most
/// twice [`COORDINATE_LIMIT`], so every product here fits 256 bits.
fn scaled(length: i128, part: i128, d: Vector) -> i128 {
    let norm = dot(d, d).unsigned_abs();
    let target = square(2 * length.unsigned_abs() * part.unsigned_abs());
    let (mut low, mut high) = (0, length.unsigned_abs());
    while low < high {
        let r = low + (high - low).div_ceil(2);
        if product((2 * r - 1) * (2 * r - 1), norm) <= target {
            low = r;
        } else {
            high = r - 1;
        }
    }
    low as i128 * length.signum() * part.signum()
}

/// The 256-bit product of `a` and `b`, high half first, so that two
/// products compare as their tuples.
fn product(a: u128, b: u128) -> (u128, u128) {
    let (low, high) = a.carrying_mul(b, 0);
    (high, low)
}

fn square(a: u128) -> (u128, u128) {
    product(a, a)
}

/// The 256-bit product of `a` and `b`, as a signed value of high half and
/// low half.
fn wide(a: i128, b: i128) -> (i128, u128) {
    let (low, high) = a.unsigned_abs().carrying_mul(b.unsigned_abs(), 0);
    if (a < 0) == (b < 0) {
        (high as i128, low)
    } else {
        let (low, carry) = (!low).overflowing_add(1);
        ((!high).wrapping_add(u128::from(carry)) as i128, low)
    }
}

/// The sum of two signed 256-bit values.
fn wide_add(a: (i128, u128), b: (i128, u128)) -> (i128, u128) {
    let (low, carry) = a.1.overflowing_add(b.1);
    (a.0 + b.0 + i128::from(carry), low)
}

/// The sign of a signed 256-bit value.
fn wide_sign(a: (i128, u128)) -> i128 {
    if a.0 != 0 {
        a.0.signum()
    } else {
        i128::from(a.1 != 0)
    }
}

/// `num / den` to the nearest integer, halves away from zero.
fn nearest(num: i128, den: i128) -> i128 {
    let (quotient, rest) = (num / den, (num % den).unsigned_abs());
    if rest >= den.unsigned_abs() - rest {
        quotient + num.signum() * den.signum()
    } else {
        quotient
    }
}

fn direction(segment: Segment) -> Vector {
    (
        i128::from(segment.b.x - segment.a.x),
        i128::from(segment.b.y - segment.a.y),
    )
}

fn dot(a: Vector, b: Vector) -> i128 {
    a.0 * b.0 + a.1 * b.1
}

fn cross(a: Vector, b: Vector) -> i128 {
    a.0 * b.1 - a.1 * b.0
}

/// The direction of `segment` as its primitive vector, which spans its
/// database points.
fn primitive(segment: Segment) -> Vector {
    let (dx, dy) = direction(segment);
    let (mut a, mut b) = (dx.unsigned_abs(), dy.unsigned_abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    (dx / a as i128, dy / a as i128)
}

/// Whether edges of primitive directions `before` and `after` meet in a
/// corner that turns by more than 150 degrees, which [`Error::SharpCorner`]
/// refuses. The cosine of the turn is `g / sqrt(p q)`, `g` their dot
/// product and `p` and `q` their squared lengths, and is at least the
/// cosine of 150 degrees when `g` is not negative or `4 g² <= 3 p q`.
fn sharp(before: Vector, after: Vector) -> bool {
    let g = dot(before, after);
    g < 0 && {
        let g = g.unsigned_abs();
        product(4 * g, g)
            > product(
                3 * dot(before, before).unsigned_abs(),
                dot(after, after).unsigned_abs(),
            )
    }
}

/// `p` moved `dx` and `dy`, beyond `i64` only as far as the limit check
/// needs to see.
fn moved(p: Point, dx: i128, dy: i128) -> Point {
    Point::new((i128::from(p.x) + dx) as i64, (i128::from(p.y) + dy) as i64)
}

/// A ring moved by a bias: every edge along its right normal by its
/// rounded move, each corner where the lines of the moved edges cross.
struct Offset {
    /// Vertex `i` moved, each component rounded to the nearest database unit.
    corners: Vec<Point>,
    /// The move of edge `i`, each component rounded to the nearest
    /// database unit.
    shifts: Vec<Vector>,
    /// The length of edge `i` in steps of its primitive direction.
    steps: Vec<i128>,
    /// The crossing of moved edges `i - 1` and `i` before the rounding.
    crossings: Vec<Crossing>,
    /// Whether corner `i` is on the line the bias moves edge `i` to.
    on_line: Vec<bool>,
}

/// The crossing of moved edges `i - 1` and `i` of a ring, before the
/// rounding, as its place on each of the two lines.
struct Crossing {
    /// Along edge `i`, in steps of its direction, from where the move of
    /// edge `i` takes the start of the edge: `own / den`.
    own: i128,
    /// Along edge `i - 1`, in steps of its direction, from where the move
    /// of edge `i - 1` takes the end of the edge: `prev / den`.
    prev: i128,
    /// Positive.
    den: i128,
}

impl Offset {
    /// The ring `ring`, of hole `hole`, with every edge moved `shift` along
    /// its right normal.
    fn of(ring: &[Segment], shift: i128, hole: Option<usize>) -> Result<Self, Error> {
        let count = ring.len();
        let sloped = ring.iter().any(|s| s.a.x != s.b.x && s.a.y != s.b.y);
        if sloped && shift.abs() >= SLOPED_BIAS_LIMIT {
            return Err(Error::CoordinateOutOfRange {
                hole,
                index: 0,
                value: shift as i64,
            });
        }
        let directions: Vec<Vector> = ring.iter().map(|s| primitive(*s)).collect();
        let shifts: Vec<Vector> = ring.iter().map(|s| edge_shift(s, shift)).collect();
        let steps: Vec<i128> = ring
            .iter()
            .zip(&directions)
            .map(|(s, unit)| {
                let (dx, dy) = direction(*s);
                if unit.0 != 0 {
                    dx / unit.0
                } else {
                    dy / unit.1
                }
            })
            .collect();
        let mut corners = Vec::with_capacity(count);
        let mut crossings = Vec::with_capacity(count);
        let mut on_line = Vec::with_capacity(count);
        for index in 0..count {
            let previous = (index + count - 1) % count;
            let (before, after) = (directions[previous], directions[index]);
            if sharp(before, after) {
                return Err(Error::SharpCorner {
                    hole,
                    vertex: index,
                });
            }
            let between = (
                shifts[index].0 - shifts[previous].0,
                shifts[index].1 - shifts[previous].1,
            );
            let base = (
                i128::from(ring[index].a.x) + shifts[index].0,
                i128::from(ring[index].a.y) + shifts[index].1,
            );
            let den = cross(before, after);
            let (corner, crossing) = if den == 0 {
                (
                    moved(ring[index].a, shifts[index].0, shifts[index].1),
                    Crossing {
                        own: 0,
                        prev: 0,
                        den: 1,
                    },
                )
            } else {
                let own = cross(between, before);
                (
                    Point::new(
                        nearest(base.0 * den + own * after.0, den) as i64,
                        nearest(base.1 * den + own * after.1, den) as i64,
                    ),
                    Crossing {
                        own: own * den.signum(),
                        prev: cross(between, after) * den.signum(),
                        den: den.abs(),
                    },
                )
            };
            on_line.push(
                cross(
                    (i128::from(corner.x) - base.0, i128::from(corner.y) - base.1),
                    after,
                ) == 0,
            );
            corners.push(corner);
            crossings.push(crossing);
        }
        Ok(Self {
            corners,
            shifts,
            steps,
            crossings,
            on_line,
        })
    }

    fn segments(&self) -> Vec<Segment> {
        (0..self.corners.len())
            .map(|index| Segment {
                a: self.corners[index],
                b: self.corners[(index + 1) % self.corners.len()],
            })
            .collect()
    }

    /// Whether both corners of edge `edge` are on the line the bias moves
    /// it to, so that the biased edge lies on that line.
    fn edge_on_line(&self, edge: usize) -> bool {
        self.on_line[edge] && self.on_line[(edge + 1) % self.corners.len()]
    }

    /// Whether every moved edge runs as drawn, before the rounding: along
    /// edge `i`, corner `i + 1` is beyond corner `i`. The place of corner
    /// `i` on edge `i` is `own / den` and that of corner `i + 1` is
    /// `steps + prev / den` of the next crossing, so the edge runs as
    /// drawn when `steps * den * den' + prev' * den - own * den'` is
    /// positive; the products are of 256 bits.
    fn runs_as_drawn(&self) -> bool {
        (0..self.corners.len()).all(|edge| {
            let (here, next) = (
                &self.crossings[edge],
                &self.crossings[(edge + 1) % self.corners.len()],
            );
            let total = wide(self.steps[edge] * here.den, next.den);
            let total = wide_add(total, wide(next.prev, here.den));
            let total = wide_add(total, wide(-here.own, next.den));
            wide_sign(total) > 0
        })
    }
}

/// Whether `p` lies strictly between the endpoints of `segment`.
fn inside(segment: Segment, p: Point) -> bool {
    let (a, b) = (segment.a, segment.b);
    if p == a || p == b {
        return false;
    }
    let cross = i128::from(p.x - a.x) * i128::from(b.y - a.y)
        - i128::from(p.y - a.y) * i128::from(b.x - a.x);
    cross == 0
        && a.x.min(b.x) <= p.x
        && p.x <= a.x.max(b.x)
        && a.y.min(b.y) <= p.y
        && p.y <= a.y.max(b.y)
}

#[cfg(test)]
mod tests {
    use super::*;

    const DBU_UM: f64 = 0.001;

    /// A `w` by `h` rectangle from `(x0, y0)`, drawn counter-clockwise.
    fn rect(x0: i64, y0: i64, x1: i64, y1: i64) -> Vec<Point> {
        vec![
            Point::new(x0, y0),
            Point::new(x1, y0),
            Point::new(x1, y1),
            Point::new(x0, y1),
        ]
    }

    fn apply(outline: &[Point], holes: &[Vec<Point>], bias_um: f64) -> Result<Region, Error> {
        super::apply(outline, holes, bias_um, DBU_UM)
    }

    /// An L drawn counter-clockwise: a 1000 by 200 bar along x with a 200
    /// by 800 leg standing on its left end, the concave corner at
    /// (200, 200).
    fn ell() -> Vec<Point> {
        vec![
            Point::new(0, 0),
            Point::new(1000, 0),
            Point::new(1000, 200),
            Point::new(200, 200),
            Point::new(200, 1000),
            Point::new(0, 1000),
        ]
    }

    /// A T drawn counter-clockwise: a 1000 by 200 bar on a stem 120 wide
    /// and 800 tall, under the middle of the bar.
    fn tee() -> Vec<Point> {
        vec![
            Point::new(440, 0),
            Point::new(560, 0),
            Point::new(560, 800),
            Point::new(1000, 800),
            Point::new(1000, 1000),
            Point::new(0, 1000),
            Point::new(0, 800),
            Point::new(440, 800),
        ]
    }

    /// A slot with a waist: two chambers 300 by 300 joined by a waist 100
    /// wide and 200 tall.
    fn waisted_slot() -> Vec<Point> {
        vec![
            Point::new(100, 100),
            Point::new(400, 100),
            Point::new(400, 400),
            Point::new(300, 400),
            Point::new(300, 600),
            Point::new(400, 600),
            Point::new(400, 900),
            Point::new(100, 900),
            Point::new(100, 600),
            Point::new(200, 600),
            Point::new(200, 400),
            Point::new(100, 400),
        ]
    }

    /// A C-shaped slot: a 600 by 600 opening round a 200 by 200 island of
    /// metal, which a bridge 100 tall joins to the metal beyond it.
    fn bridged_slot() -> Vec<Point> {
        vec![
            Point::new(200, 200),
            Point::new(800, 200),
            Point::new(800, 450),
            Point::new(600, 450),
            Point::new(600, 400),
            Point::new(400, 400),
            Point::new(400, 600),
            Point::new(600, 600),
            Point::new(600, 550),
            Point::new(800, 550),
            Point::new(800, 800),
            Point::new(200, 800),
        ]
    }

    #[test]
    fn a_rectangle_moves_every_edge_by_the_bias() {
        let outline = rect(0, 0, 1000, 500);
        assert_eq!(
            apply(&outline, &[], 0.05).unwrap().outline,
            rect(-50, -50, 1050, 550)
        );
        assert_eq!(
            apply(&outline, &[], -0.05).unwrap().outline,
            rect(50, 50, 950, 450)
        );
        assert_eq!(
            apply(&outline, &[], -0.249).unwrap().outline,
            rect(249, 249, 751, 251)
        );
    }

    #[test]
    fn every_corner_is_where_its_moved_edges_meet() {
        // Grown by 100: the convex corners move 100 out on both axes and
        // the concave one as far into the bay.
        assert_eq!(
            apply(&ell(), &[], 0.1).unwrap().outline,
            vec![
                Point::new(-100, -100),
                Point::new(1100, -100),
                Point::new(1100, 300),
                Point::new(300, 300),
                Point::new(300, 1100),
                Point::new(-100, 1100),
            ]
        );
        // Shrunk by 50: every corner moves 50 the other way, and the
        // concave one into the metal.
        assert_eq!(
            apply(&ell(), &[], -0.05).unwrap().outline,
            vec![
                Point::new(50, 50),
                Point::new(950, 50),
                Point::new(950, 150),
                Point::new(150, 150),
                Point::new(150, 950),
                Point::new(50, 950),
            ]
        );
    }

    #[test]
    fn a_vertex_the_ring_runs_straight_through_moves_with_its_edge() {
        let outline = vec![
            Point::new(0, 0),
            Point::new(400, 0),
            Point::new(1000, 0),
            Point::new(1000, 500),
            Point::new(0, 500),
        ];
        assert_eq!(
            apply(&outline, &[], 0.05).unwrap().outline,
            vec![
                Point::new(-50, -50),
                Point::new(400, -50),
                Point::new(1050, -50),
                Point::new(1050, 550),
                Point::new(-50, 550),
            ]
        );
    }

    #[test]
    fn a_hole_shrinks_as_the_outline_grows() {
        let outline = rect(0, 0, 1000, 1000);
        let hole = rect(400, 200, 600, 700);
        let grown = apply(&outline, std::slice::from_ref(&hole), 0.05).unwrap();
        assert_eq!(grown.outline, rect(-50, -50, 1050, 1050));
        assert_eq!(grown.holes, vec![rect(450, 250, 550, 650)]);
        let shrunk = apply(&outline, &[hole], -0.05).unwrap();
        assert_eq!(shrunk.outline, rect(50, 50, 950, 950));
        assert_eq!(shrunk.holes, vec![rect(350, 150, 650, 750)]);
    }

    #[test]
    fn the_orientation_and_order_of_the_drawn_rings_are_kept() {
        let outline = rect(0, 0, 1000, 1000);
        let hole = rect(400, 200, 600, 700);
        let reversed = |ring: &[Point]| ring.iter().rev().copied().collect::<Vec<_>>();
        let turned = |ring: &[Point]| ring[1..].iter().chain(ring[..1].iter()).copied().collect();
        let expected = apply(&outline, std::slice::from_ref(&hole), 0.05).unwrap();
        let other = apply(&reversed(&outline), &[turned(&reversed(&hole))], 0.05).unwrap();
        assert_eq!(other.outline, reversed(&expected.outline));
        assert_eq!(other.holes[0], turned(&reversed(&expected.holes[0])));
        let zero = apply(&outline, std::slice::from_ref(&hole), 0.0).unwrap();
        assert_eq!((zero.outline, zero.holes), (outline, vec![hole]));
    }

    #[test]
    fn zero_bias_moves_nothing_and_takes_oblique_shapes() {
        let oblique = vec![Point::new(0, 0), Point::new(300, 0), Point::new(0, 400)];
        let slot = vec![
            Point::new(100, 100),
            Point::new(400, 100),
            Point::new(100, 500),
        ];
        for bias in [0.0, -0.0] {
            let region = apply(&oblique, &[], bias).unwrap();
            assert_eq!(region.outline, oblique);
            let region = apply(&rect(0, 0, 1000, 1000), std::slice::from_ref(&slot), bias).unwrap();
            assert_eq!(region.holes, vec![slot.clone()]);
        }
        assert!(EtchBias::new(0.0, DBU_UM).unwrap().is_zero());
        assert_eq!(EtchBias::new(-0.0, DBU_UM).unwrap().units(), 0);
    }

    /// A strip at 45 degrees between vertical ends, from `x` = 0 to 3000,
    /// between the lines `y = x` and `y = x + 2000`: 1414 wide.
    fn strip() -> Vec<Point> {
        vec![
            Point::new(0, 0),
            Point::new(3000, 3000),
            Point::new(3000, 5000),
            Point::new(0, 2000),
        ]
    }

    /// A square of side 1414 turned by 45 degrees.
    fn turned() -> Vec<Point> {
        vec![
            Point::new(1000, 1000),
            Point::new(3000, 3000),
            Point::new(2000, 4000),
            Point::new(0, 2000),
        ]
    }

    /// A diamond about (500, 500), 200 from its centre to each corner.
    fn diamond() -> Vec<Point> {
        vec![
            Point::new(500, 300),
            Point::new(300, 500),
            Point::new(500, 700),
            Point::new(700, 500),
        ]
    }

    #[test]
    fn a_sloped_edge_moves_along_its_normal_and_its_corners_are_where_the_moved_edges_meet() {
        // Grown by 50: the ends move 50 out, each 45 degree edge goes
        // 50 / sqrt(2), 35 units on each axis, and each corner is where
        // the moved edges cross.
        assert_eq!(
            apply(&strip(), &[], 0.05).unwrap().outline,
            vec![
                Point::new(-50, -120),
                Point::new(3050, 2980),
                Point::new(3050, 5120),
                Point::new(-50, 2020),
            ]
        );
        // Shrunk by 50 the same way, in.
        assert_eq!(
            apply(&strip(), &[], -0.05).unwrap().outline,
            vec![
                Point::new(50, 120),
                Point::new(2950, 3020),
                Point::new(2950, 4880),
                Point::new(50, 1980),
            ]
        );
        // A square turned by 45 degrees, grown by 100: each corner moves
        // 100 sqrt(2), 142 units, along an axis.
        assert_eq!(
            apply(&turned(), &[], 0.1).unwrap().outline,
            vec![
                Point::new(1000, 858),
                Point::new(3142, 3000),
                Point::new(2000, 4142),
                Point::new(-142, 2000),
            ]
        );
        // Drawn the other way round, the biased ring is the same one the
        // other way round.
        let reversed = |ring: &[Point]| ring.iter().rev().copied().collect::<Vec<_>>();
        assert_eq!(
            apply(&reversed(&turned()), &[], 0.1).unwrap().outline,
            reversed(&apply(&turned(), &[], 0.1).unwrap().outline)
        );
        // Turned by a quarter and moved, it is the same shape turned and
        // moved: nothing depends on where on the grid it lies.
        let quarter = |p: Point| Point::new(7_000_000_000i64 - p.y, p.x - 5_000_000_000);
        let far: Vec<Point> = turned().iter().map(|&p| quarter(p)).collect();
        assert_eq!(
            apply(&far, &[], 0.1).unwrap().outline,
            apply(&turned(), &[], 0.1)
                .unwrap()
                .outline
                .iter()
                .map(|&p| quarter(p))
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn an_axis_aligned_edge_of_a_shape_with_sloped_edges_moves_by_exactly_the_bias() {
        // A 1000 by 500 rectangle with its top right corner cut off at 45
        // degrees, grown by 50: the horizontal and the vertical edges move
        // 50, the chamfer goes 35 on each axis, and the corners are where
        // the moved edges cross.
        let chamfered = vec![
            Point::new(0, 0),
            Point::new(1000, 0),
            Point::new(1000, 300),
            Point::new(800, 500),
            Point::new(0, 500),
        ];
        assert_eq!(
            apply(&chamfered, &[], 0.05).unwrap().outline,
            vec![
                Point::new(-50, -50),
                Point::new(1050, -50),
                Point::new(1050, 320),
                Point::new(820, 550),
                Point::new(-50, 550),
            ]
        );
        // A trapezoid with one edge at 45 degrees, grown by 10.
        let trapezoid = vec![
            Point::new(0, 0),
            Point::new(300, 0),
            Point::new(300, 400),
            Point::new(0, 100),
        ];
        assert_eq!(
            apply(&trapezoid, &[], 0.01).unwrap().outline,
            vec![
                Point::new(-10, -10),
                Point::new(310, -10),
                Point::new(310, 424),
                Point::new(-10, 104),
            ]
        );
    }

    #[test]
    fn a_hole_with_sloped_edges_shrinks_as_the_outline_grows() {
        let outline = rect(0, 0, 1000, 1000);
        let grown = apply(&outline, std::slice::from_ref(&diamond()), 0.05).unwrap();
        assert_eq!(grown.outline, rect(-50, -50, 1050, 1050));
        assert_eq!(
            grown.holes,
            vec![vec![
                Point::new(500, 370),
                Point::new(370, 500),
                Point::new(500, 630),
                Point::new(630, 500),
            ]]
        );
        let shrunk = apply(&outline, &[diamond()], -0.05).unwrap();
        assert_eq!(shrunk.outline, rect(50, 50, 950, 950));
        assert_eq!(
            shrunk.holes,
            vec![vec![
                Point::new(500, 230),
                Point::new(230, 500),
                Point::new(500, 770),
                Point::new(770, 500),
            ]]
        );
    }

    #[test]
    fn a_sharp_corner_is_refused_and_named() {
        // A wedge whose tip at (400, 0) is of 2 atan(60 / 400), 17 degrees.
        let wedge = vec![Point::new(0, 0), Point::new(400, 0), Point::new(0, 60)];
        for bias in [0.01, -0.01] {
            assert_eq!(
                apply(&wedge, &[], bias).unwrap_err(),
                Error::SharpCorner {
                    hole: None,
                    vertex: 1
                }
            );
        }
        // A notch 20 wide and 900 deep in the top of a plate: a tip of
        // 1.3 degrees, the fourth vertex.
        let notched = vec![
            Point::new(0, 0),
            Point::new(1000, 0),
            Point::new(1000, 1000),
            Point::new(510, 1000),
            Point::new(500, 100),
            Point::new(490, 1000),
            Point::new(0, 1000),
        ];
        for bias in [0.01, -0.01] {
            assert_eq!(
                apply(&notched, &[], bias).unwrap_err(),
                Error::SharpCorner {
                    hole: None,
                    vertex: 4
                }
            );
        }
        // In a hole, named as a hole.
        let wedge_in = vec![
            Point::new(500, 500),
            Point::new(900, 500),
            Point::new(500, 560),
        ];
        assert_eq!(
            apply(
                &rect(0, 0, 2000, 2000),
                std::slice::from_ref(&wedge_in),
                0.01
            )
            .unwrap_err(),
            Error::SharpCorner {
                hole: Some(0),
                vertex: 1
            }
        );
        // The message names the corner.
        assert_eq!(
            apply(&wedge, &[], 0.01).unwrap_err().to_string(),
            "corner 1 of the outline turns by more than 150 degrees: the etched corner would be \
             nearly four times the bias from the drawn one"
        );
        // With no bias the sharp shapes are taken as drawn.
        assert_eq!(apply(&wedge, &[], 0.0).unwrap().outline, wedge);
        // A triangle of 3, 4 and 5 turns by 143 degrees at its sharpest
        // and passes, grown by 10: its edge of slope 4 / 3 goes (8, 6),
        // and each corner is where the moved edges cross, exactly.
        let triangle = vec![Point::new(0, 0), Point::new(300, 0), Point::new(0, 400)];
        assert_eq!(
            apply(&triangle, &[], 0.01).unwrap().outline,
            vec![
                Point::new(-10, -10),
                Point::new(320, -10),
                Point::new(-10, 430)
            ]
        );
        assert!(apply(
            &[Point::new(0, 0), Point::new(300, 0), Point::new(0, 300)],
            &[],
            0.01
        )
        .is_ok());
    }

    #[test]
    fn a_sloped_shape_that_loses_its_area_is_refused() {
        // The strip is 1000 / sqrt(2), 707 wide. Shrunk by 350 a hair of it
        // is left, 12 units tall at its ends; by 360 none is, and by 2000
        // the outline has turned right round: gone all the same.
        let narrow = vec![
            Point::new(0, 0),
            Point::new(1000, 1000),
            Point::new(1000, 2000),
            Point::new(0, 1000),
        ];
        assert_eq!(
            apply(&narrow, &[], -0.35).unwrap().outline,
            vec![
                Point::new(350, 844),
                Point::new(650, 1144),
                Point::new(650, 1156),
                Point::new(350, 856),
            ]
        );
        for bias in [-0.36, -0.5, -1.0, -2.0] {
            assert_eq!(apply(&narrow, &[], bias).unwrap_err(), Error::Vanished);
        }
        // An 80 by 80 plate with 10 cut off each corner, shrunk by 30: the
        // chamfers are cut away and the outline crosses itself, though 20
        // by 20 of the plate is left; it is not gone. Shrunk by 41, more
        // than the 40 from its centre to each side, it is.
        let plate = vec![
            Point::new(10, 0),
            Point::new(70, 0),
            Point::new(80, 10),
            Point::new(80, 70),
            Point::new(70, 80),
            Point::new(10, 80),
            Point::new(0, 70),
            Point::new(0, 10),
        ];
        assert_eq!(apply(&plate, &[], -0.03).unwrap_err(), Error::Split);
        for bias in [-0.041, -0.05, -0.3] {
            assert_eq!(apply(&plate, &[], bias).unwrap_err(), Error::Vanished);
        }
        // A diamond hole 141 from its centre to each side is narrowed by
        // 100. By 141 or 142 its walls meet on one line, 100 sqrt(2) from
        // the centre: it has no area, and is crossed. By 143 it is closed,
        // the later hole named.
        let outline = rect(0, 0, 1000, 1000);
        assert_eq!(
            apply(&outline, std::slice::from_ref(&diamond()), 0.1)
                .unwrap()
                .holes,
            vec![vec![
                Point::new(500, 442),
                Point::new(442, 500),
                Point::new(500, 558),
                Point::new(558, 500),
            ]]
        );
        for bias in [0.141, 0.142] {
            assert_eq!(
                apply(&outline, std::slice::from_ref(&diamond()), bias).unwrap_err(),
                Error::SplitHole { hole: 0 }
            );
        }
        let holes = vec![rect(1000, 100, 1900, 900), diamond()];
        assert_eq!(
            apply(&rect(0, 0, 2000, 1000), &holes, 0.143).unwrap_err(),
            Error::ClosedHole { hole: 1 }
        );
        // Two towers on a bar, joined by a neck 600 tall, the outer corners
        // chamfered: shrunk by 250 the neck is 100 tall and its corner at
        // (1200, 600) moves to (1700, 350); by 300 or more it closes, and
        // the outline crosses itself.
        let necked = vec![
            Point::new(0, 0),
            Point::new(2000, 0),
            Point::new(2000, 800),
            Point::new(1800, 1000),
            Point::new(1200, 1000),
            Point::new(1200, 600),
            Point::new(800, 600),
            Point::new(800, 1000),
            Point::new(200, 1000),
            Point::new(0, 800),
        ];
        let shrunk = apply(&necked, &[], -0.25).unwrap();
        assert_eq!(shrunk.outline[5], Point::new(1450, 350));
        assert_eq!(shrunk.outline[3], Point::new(1696, 750));
        assert_eq!(shrunk.outline[2], Point::new(1750, 696));
        for bias in [-0.3, -0.31] {
            assert_eq!(apply(&necked, &[], bias).unwrap_err(), Error::Split);
        }
    }

    /// The convex hull of `points`, counter-clockwise.
    fn hull(points: &[Point]) -> Vec<Point> {
        let mut points = points.to_vec();
        points.sort_unstable_by_key(|p| (p.x, p.y));
        points.dedup();
        let turn = |a: Point, b: Point, c: Point| {
            i128::from(b.x - a.x) * i128::from(c.y - a.y)
                - i128::from(b.y - a.y) * i128::from(c.x - a.x)
        };
        let walk = |points: &[Point]| {
            let mut ring: Vec<Point> = Vec::new();
            for &p in points {
                while ring.len() >= 2 && turn(ring[ring.len() - 2], ring[ring.len() - 1], p) <= 0 {
                    ring.pop();
                }
                ring.push(p);
            }
            ring.pop();
            ring
        };
        let lower = walk(&points);
        let upper = walk(&points.iter().rev().copied().collect::<Vec<_>>());
        lower.into_iter().chain(upper).collect()
    }

    /// A convex sloped shape: the hull of `count` random points of a box
    /// `size` on a side, with a sloped edge, its lowest corner at the
    /// origin.
    fn sloped(rng: &mut Rng, count: usize, size: i64) -> Vec<Point> {
        loop {
            let points: Vec<Point> = (0..count)
                .map(|_| Point::new(rng.below(size as u64) as i64, rng.below(size as u64) as i64))
                .collect();
            let ring = hull(&points);
            let sloped = (0..ring.len()).any(|i| {
                let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
                a.x != b.x && a.y != b.y
            });
            if ring.len() >= 3 && sloped {
                let least = ring.iter().map(|p| (p.x, p.y)).min().unwrap();
                return ring
                    .iter()
                    .map(|&p| Point::new(p.x - least.0, p.y - least.1))
                    .collect();
            }
        }
    }

    #[test]
    fn every_moved_edge_is_within_the_rounding_of_its_exact_place() {
        // The move of each edge is within sqrt(2) / 2 of the bias along its
        // normal, and each corner within sqrt(2) / 2 of the crossing of the
        // moved edges: the largest error in the position of an edge, here
        // against the places in floating point.
        let mut rng = Rng(0xA076_1D64_78BD_642F);
        let (mut accepted, mut refused) = (0, 0);
        let bound = std::f64::consts::SQRT_2 / 2.0 + 1e-9;
        for _ in 0..400 {
            let (count, size) = (3 + rng.below(6) as usize, 1 + rng.below(3000) as i64);
            let shape = sloped(&mut rng, count, size);
            let far = rng.below(2) == 0;
            let outline: Vec<Point> = shape
                .iter()
                .map(|&p| Point::new(p.x + if far { 900_000_000 } else { 0 }, p.y))
                .collect();
            let units = (1 + rng.below(400)) as i64 * if rng.below(2) == 0 { 1 } else { -1 };
            let drawn = validate_polygon(&outline, None).unwrap();
            let Ok(moved) = Offset::of(&drawn, i128::from(units), None) else {
                refused += 1;
                continue;
            };
            for (edge, (sx, sy)) in drawn.iter().zip(&moved.shifts) {
                let (dx, dy) = direction(*edge);
                let length = ((dx * dx + dy * dy) as f64).sqrt();
                let along_normal = (*sx as f64 * dy as f64 - *sy as f64 * dx as f64) / length;
                assert!(
                    (along_normal - units as f64).abs() <= bound,
                    "edge {edge:?} moved by ({sx}, {sy}) under {units}"
                );
            }
            for index in 0..drawn.len() {
                let previous = (index + drawn.len() - 1) % drawn.len();
                let base = (
                    i128::from(drawn[index].a.x) + moved.shifts[index].0,
                    i128::from(drawn[index].a.y) + moved.shifts[index].1,
                );
                let (here, before) = (primitive(drawn[index]), primitive(drawn[previous]));
                let den = cross(before, here);
                let crossing = if den == 0 {
                    (base.0 as f64, base.1 as f64)
                } else {
                    let between = (
                        moved.shifts[index].0 - moved.shifts[previous].0,
                        moved.shifts[index].1 - moved.shifts[previous].1,
                    );
                    let t = cross(between, before) as f64 / den as f64;
                    (
                        base.0 as f64 + t * here.0 as f64,
                        base.1 as f64 + t * here.1 as f64,
                    )
                };
                let corner = moved.corners[index];
                let error = ((corner.x as f64 - crossing.0).powi(2)
                    + (corner.y as f64 - crossing.1).powi(2))
                .sqrt();
                assert!(
                    error <= bound,
                    "corner {index} at {corner:?} against the crossing at {crossing:?}, by {units}"
                );
            }
            accepted += 1;
        }
        eprintln!("accepted {accepted}, refused {refused}");
        assert!(accepted > 200 && refused > 0);
    }

    #[test]
    fn an_edge_at_45_degrees_or_along_an_axis_keeps_its_line_and_its_corners_land_on_the_grid() {
        // A convex ring of edges along the axes and at 45 degrees: a walk
        // east, north-east, north and so round, of legs that close. Every
        // corner falls on a database point of both its moved edges, so the
        // biased ring is the drawn one with every edge moved, exactly.
        let mut rng = Rng(0x2545_F491_4F6C_DD1D);
        let mut count = 0;
        for _ in 0..300 {
            let east = rng.below(40) as i64;
            let north_east = rng.below(20) as i64;
            let north = rng.below(40) as i64;
            let north_west = rng.below(20) as i64;
            let south_west = rng.below(20) as i64;
            let south_east = rng.below(20) as i64;
            let west = east + north_east - north_west - south_west + south_east;
            let south = north_east + north + north_west - south_west - south_east;
            if west < 0 || south < 0 {
                continue;
            }
            let legs = [
                ((1, 0), east),
                ((1, 1), north_east),
                ((0, 1), north),
                ((-1, 1), north_west),
                ((-1, 0), west),
                ((-1, -1), south_west),
                ((0, -1), south),
                ((1, -1), south_east),
            ];
            let mut ring: Vec<Point> = vec![Point::new(0, 0)];
            for ((dx, dy), length) in legs {
                let last = *ring.last().unwrap();
                if length > 0 {
                    ring.push(Point::new(last.x + dx * length, last.y + dy * length));
                }
            }
            assert_eq!(*ring.last().unwrap(), Point::new(0, 0));
            ring.pop();
            let Ok(drawn) = validate_polygon(&ring, None) else {
                continue;
            };
            for units in [7i64, -7, 100, -100, 1, -1] {
                let Ok(moved) = Offset::of(&drawn, i128::from(units), None) else {
                    continue;
                };
                for index in 0..drawn.len() {
                    assert!(
                        moved.on_line[index],
                        "corner {index} of {ring:?} off its line by {units}"
                    );
                    assert!(
                        moved.edge_on_line(index),
                        "edge {index} of {ring:?} off its line by {units}"
                    );
                }
                let Ok(region) = Moved::of(&EtchBias { units }, &drawn, &[])
                    .and_then(|moved| moved.region(&drawn, &[], units))
                else {
                    continue;
                };
                assert_eq!(region.outline.len(), drawn.len());
                let moved_to = region.outline.iter().cycle().skip(1);
                for (edge, (a, b)) in drawn.iter().zip(region.outline.iter().zip(moved_to)) {
                    let (dx, dy) = (i128::from(b.x - a.x), i128::from(b.y - a.y));
                    assert!(
                        cross((dx, dy), direction(*edge)) == 0,
                        "edge {edge:?} turned by {units} in {ring:?}"
                    );
                }
                count += 1;
            }
        }
        eprintln!("octilinear rings biased {count}");
        assert!(count > 500);
    }

    #[test]
    fn a_fractional_bias_is_refused_on_both_sides_of_the_tolerance() {
        // 0.07 µm is 70 units of 1 nm and 7 of 10 nm, though 0.07 / 0.01 is
        // 7.000000000000001 in `f64`.
        assert_eq!(EtchBias::new(0.07, 0.01).unwrap().units(), 7);
        assert_eq!(EtchBias::new(0.07, DBU_UM).unwrap().units(), 70);
        assert_eq!(EtchBias::new(-0.07, 0.01).unwrap().units(), -7);
        assert_eq!(EtchBias::new(0.01, 0.005).unwrap().units(), 2);
        // The tolerance at 70 units is 7e-8 units: half of it is taken as
        // 70 and twice it is a fractional bias.
        assert_eq!(EtchBias::new(0.070000000035, DBU_UM).unwrap().units(), 70);
        assert_eq!(
            EtchBias::new(0.07000000014, DBU_UM).unwrap_err(),
            Error::FractionalBias {
                etch_bias_um: 0.07000000014,
                dbu_um: DBU_UM
            }
        );
        // At one unit the tolerance is 1e-9 units.
        assert_eq!(EtchBias::new(0.0010000000004, DBU_UM).unwrap().units(), 1);
        assert_eq!(
            EtchBias::new(0.001000000002, DBU_UM).unwrap_err(),
            Error::FractionalBias {
                etch_bias_um: 0.001000000002,
                dbu_um: DBU_UM
            }
        );
        // Half a unit is fractional on any database unit, and is never
        // rounded.
        for (bias, dbu) in [(0.0005, DBU_UM), (0.012, 0.005)] {
            assert_eq!(
                EtchBias::new(bias, dbu).unwrap_err(),
                Error::FractionalBias {
                    etch_bias_um: bias,
                    dbu_um: dbu
                }
            );
        }
        assert_eq!(
            apply(&rect(0, 0, 1000, 500), &[], 0.0005).unwrap_err(),
            Error::FractionalBias {
                etch_bias_um: 0.0005,
                dbu_um: DBU_UM
            }
        );
    }

    #[test]
    fn a_non_finite_bias_or_database_unit_is_refused() {
        for bias in [f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(EtchBias::new(bias, DBU_UM), Err(Error::NonFiniteBias(bias)));
        }
        assert!(matches!(
            EtchBias::new(f64::NAN, DBU_UM),
            Err(Error::NonFiniteBias(_))
        ));
        assert_eq!(
            EtchBias::new(0.01, 0.0),
            Err(Error::InvalidDatabaseUnit(0.0))
        );
        assert_eq!(
            EtchBias::new(0.01, -DBU_UM),
            Err(Error::InvalidDatabaseUnit(-DBU_UM))
        );
        assert_eq!(
            EtchBias::new(0.01, f64::INFINITY),
            Err(Error::InvalidDatabaseUnit(f64::INFINITY))
        );
        assert!(matches!(
            EtchBias::new(0.01, f64::NAN),
            Err(Error::InvalidDatabaseUnit(_))
        ));
        // A quotient too large for `f64` is not a whole number either.
        assert!(matches!(
            EtchBias::new(1e308, 1e-308),
            Err(Error::FractionalBias { .. })
        ));
    }

    #[test]
    fn a_fault_of_the_drawn_region_is_reported_as_drawn() {
        let bow_tie = vec![
            Point::new(0, 0),
            Point::new(100, 100),
            Point::new(100, 0),
            Point::new(0, 100),
        ];
        for bias in [0.05, -0.05, 0.0] {
            assert_eq!(
                apply(&bow_tie, &[], bias).unwrap_err(),
                Error::InvalidRegion(RegionError::SelfIntersecting {
                    first: 0,
                    second: 2
                })
            );
        }
    }

    #[test]
    fn a_shape_no_wider_than_twice_a_negative_bias_vanishes() {
        // The bar is 500 wide: a bias of 250 leaves it no width and 300
        // turns its outline round; both have no shape left.
        for bias in [-0.25, -0.3, -1.0] {
            assert_eq!(
                apply(&rect(0, 0, 1000, 500), &[], bias).unwrap_err(),
                Error::Vanished
            );
        }
    }

    #[test]
    fn a_negative_bias_splits_a_neck_or_cuts_away_an_arm() {
        // Two blocks 800 wide joined by a neck 600 tall.
        let necked = vec![
            Point::new(0, 0),
            Point::new(2000, 0),
            Point::new(2000, 1000),
            Point::new(1200, 1000),
            Point::new(1200, 600),
            Point::new(800, 600),
            Point::new(800, 1000),
            Point::new(0, 1000),
        ];
        // Shrunk by 250 the neck is 100 tall: its corner at (1200, 600)
        // moves to (1450, 350).
        let shrunk = apply(&necked, &[], -0.25).unwrap();
        assert_eq!(shrunk.outline[4], Point::new(1450, 350));
        // A bias of 300 closes the neck and a larger one cuts the shape
        // in two.
        for bias in [-0.3, -0.31] {
            assert_eq!(apply(&necked, &[], bias).unwrap_err(), Error::Split);
        }
        // The stem of the T is 120 wide.
        let shrunk = apply(&tee(), &[], -0.05).unwrap();
        assert_eq!(shrunk.outline[0], Point::new(490, 50));
        assert_eq!(shrunk.outline[1], Point::new(510, 50));
        for bias in [-0.06, -0.07] {
            assert_eq!(apply(&tee(), &[], bias).unwrap_err(), Error::Split);
        }
    }

    #[test]
    fn a_positive_bias_closes_a_bay() {
        // A U with a bay 400 wide and 700 deep.
        let u_shape = vec![
            Point::new(0, 0),
            Point::new(1000, 0),
            Point::new(1000, 1000),
            Point::new(700, 1000),
            Point::new(700, 300),
            Point::new(300, 300),
            Point::new(300, 1000),
            Point::new(0, 1000),
        ];
        // Grown by 150 the bay is 100 wide: its corner at (700, 300)
        // moves to (550, 450).
        let grown = apply(&u_shape, &[], 0.15).unwrap();
        assert_eq!(grown.outline[4], Point::new(550, 450));
        for bias in [0.2, 0.25] {
            assert_eq!(apply(&u_shape, &[], bias).unwrap_err(), Error::Split);
        }
    }

    #[test]
    fn a_slot_no_wider_than_twice_a_positive_bias_is_closed() {
        let outline = rect(0, 0, 1000, 1000);
        let slot = rect(100, 100, 900, 200);
        for bias in [0.05, 0.1, 0.11] {
            assert_eq!(
                apply(&outline, std::slice::from_ref(&slot), bias).unwrap_err(),
                Error::ClosedHole { hole: 0 }
            );
        }
        // A hair under twice the bias leaves a hair of slot.
        let region = apply(&outline, &[slot], 0.049).unwrap();
        assert_eq!(region.holes, vec![rect(149, 149, 851, 151)]);
        // The closed hole is named.
        let holes = vec![rect(100, 300, 900, 500), rect(100, 600, 900, 700)];
        assert_eq!(
            apply(&outline, &holes, 0.06).unwrap_err(),
            Error::ClosedHole { hole: 1 }
        );
        assert_eq!(
            apply(&outline, &holes, 0.04).unwrap().holes,
            vec![rect(140, 340, 860, 460), rect(140, 640, 860, 660)]
        );
    }

    #[test]
    fn a_slot_that_crosses_itself_is_split() {
        let outline = rect(0, 0, 1000, 1000);
        // The waist of the slot is 100 wide: grown by 40 it is 20, with
        // the corner at (300, 600) moved to (340, 640), and grown by 50 or
        // more the two chambers part.
        let narrowed = apply(&outline, &[waisted_slot()], 0.04).unwrap();
        assert_eq!(narrowed.holes[0][4], Point::new(260, 640));
        for bias in [0.05, 0.06] {
            assert_eq!(
                apply(&outline, &[waisted_slot()], bias).unwrap_err(),
                Error::SplitHole { hole: 0 }
            );
        }
        // The bridge across the C-shaped slot is 100 tall and the island
        // 200 wide: shrunk by 40 the bridge is 20 and the island 120, and
        // by 50 or more the slot closes round the island.
        let grown = apply(&outline, &[bridged_slot()], -0.04).unwrap();
        assert_eq!(grown.holes[0][3], Point::new(560, 490));
        assert_eq!(grown.holes[0][8], Point::new(560, 510));
        assert_eq!(grown.holes[0][5], Point::new(440, 440));
        for bias in [-0.05, -0.06] {
            assert_eq!(
                apply(&outline, &[bridged_slot()], bias).unwrap_err(),
                Error::SplitHole { hole: 0 }
            );
        }
    }

    #[test]
    fn a_hole_that_reaches_the_outline_or_another_hole_is_refused() {
        let outline = rect(0, 0, 1000, 1000);
        // A rim of 100, thinned from both sides: shrunk by 49 it is 2 and
        // by 50 the hole is at the edge.
        let hole = rect(100, 100, 900, 900);
        assert_eq!(
            apply(&outline, std::slice::from_ref(&hole), -0.049)
                .unwrap()
                .holes,
            vec![rect(51, 51, 949, 949)]
        );
        assert_eq!(
            apply(&outline, &[hole], -0.05).unwrap_err(),
            Error::HoleTouchesBoundary { hole: 0 }
        );
        // Two slots 100 apart in a rim of 200: shrunk by 49 they are 2
        // apart and by 50 they meet; the later one is named.
        let holes = vec![rect(200, 300, 450, 700), rect(550, 300, 800, 700)];
        let grown = apply(&outline, &holes.clone(), -0.049).unwrap();
        assert_eq!(grown.holes[0], rect(151, 251, 499, 749));
        assert_eq!(grown.holes[1], rect(501, 251, 849, 749));
        assert_eq!(
            apply(&outline, &holes, -0.05).unwrap_err(),
            Error::HoleTouchesBoundary { hole: 1 }
        );
    }

    /// xorshift64*: a small deterministic random generator.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    /// A shape monotone in x: column `i` of cells holds the rows from
    /// `low[i]` to `high[i]`, neighbouring columns overlapping, with
    /// rectangular slots inside single columns.
    struct Columns {
        low: Vec<i64>,
        high: Vec<i64>,
        slots: Vec<[i64; 4]>,
    }

    impl Columns {
        /// A shape of two to six columns 2 to 6 tall, with a slot in one
        /// column of three rows or more one time in three.
        fn random(rng: &mut Rng) -> Self {
            let columns = 2 + rng.below(5) as usize;
            let mut low = Vec::new();
            let mut high = Vec::new();
            let mut bottom = 2 + rng.below(4) as i64;
            for _ in 0..columns {
                low.push(bottom);
                high.push(bottom + 2 + rng.below(5) as i64);
                bottom = (bottom + rng.below(4) as i64 - 1).max(0);
            }
            let mut slots = Vec::new();
            let column = rng.below(columns as u64) as usize;
            let span = high[column] - low[column];
            if rng.below(3) == 0 && span >= 3 {
                let y0 = low[column] + 1 + rng.below((span - 2) as u64) as i64;
                let y1 = (y0 + 1 + rng.below(2) as i64).min(high[column] - 1);
                if y1 > y0 {
                    slots.push([column as i64, y0, column as i64 + 1, y1]);
                }
            }
            Self { low, high, slots }
        }

        /// The outline, drawn counter-clockwise, and the slots as holes.
        fn rings(&self) -> (Vec<Point>, Vec<Vec<Point>>) {
            let columns = self.low.len() as i64;
            let mut outline = vec![Point::new(0, self.low[0])];
            for i in 1..self.low.len() {
                if self.low[i] != self.low[i - 1] {
                    outline.push(Point::new(i as i64, self.low[i - 1]));
                    outline.push(Point::new(i as i64, self.low[i]));
                }
            }
            outline.push(Point::new(columns, self.low[self.low.len() - 1]));
            outline.push(Point::new(columns, self.high[self.high.len() - 1]));
            for i in (1..self.high.len()).rev() {
                if self.high[i] != self.high[i - 1] {
                    outline.push(Point::new(i as i64, self.high[i]));
                    outline.push(Point::new(i as i64, self.high[i - 1]));
                }
            }
            outline.push(Point::new(0, self.high[0]));
            let holes = self
                .slots
                .iter()
                .map(|[x0, y0, x1, y1]| rect(*x0, *y0, *x1, *y1))
                .collect();
            (outline, holes)
        }

        /// Whether the cell `(i, j)` is metal.
        fn metal(&self, i: i64, j: i64) -> bool {
            if i < 0 || i >= self.low.len() as i64 {
                return false;
            }
            self.low[i as usize] <= j
                && j < self.high[i as usize]
                && !self
                    .slots
                    .iter()
                    .any(|[x0, y0, x1, y1]| *x0 <= i && i < *x1 && *y0 <= j && j < *y1)
        }
    }

    type Cells = std::collections::HashSet<(i64, i64)>;

    /// The cells of the drawn shape.
    fn drawn_cells(shape: &Columns) -> Cells {
        (-8..16)
            .flat_map(|i| (-8..24).map(move |j| (i, j)))
            .filter(|&(i, j)| shape.metal(i, j))
            .collect()
    }

    /// The cells of the region `region`, by point-in-polygon tests of
    /// their centres on a doubled grid.
    fn cells(region: &Region) -> Cells {
        let (outline, holes) = validate_region(&region.outline, &region.holes).unwrap();
        let scale = |s: &Segment| Segment {
            a: Point::new(s.a.x * 2, s.a.y * 2),
            b: Point::new(s.b.x * 2, s.b.y * 2),
        };
        let outline: Vec<Segment> = outline.iter().map(scale).collect();
        let holes: Vec<Vec<Segment>> = holes
            .iter()
            .map(|hole| hole.iter().map(scale).collect())
            .collect();
        (-8..16)
            .flat_map(|i| (-8..24).map(move |j| (i, j)))
            .filter(|&(i, j)| {
                let p = Point::new(2 * i + 1, 2 * j + 1);
                contains(&outline, p) && !holes.iter().any(|hole| contains(hole, p))
            })
            .collect()
    }

    /// The cells of `metal` moved by `units`: grown by a square of half
    /// side `units`, or shrunk by one of half side `-units`.
    fn moved_cells(metal: &dyn Fn(i64, i64) -> bool, units: i64) -> Cells {
        (-8..16)
            .flat_map(|i| (-8..24).map(move |j| (i, j)))
            .filter(|&(i, j)| {
                if units >= 0 {
                    (-units..=units).any(|di| (-units..=units).any(|dj| metal(i + di, j + dj)))
                } else {
                    let d = -units;
                    (-d..=d).all(|di| (-d..=d).all(|dj| metal(i + di, j + dj)))
                }
            })
            .collect()
    }

    /// Connected components of `cells` under four-neighbour adjacency,
    /// and its holes: components of the other cells of the box that reach
    /// neither the border of the box nor a cell `open`.
    fn topology(cells: &Cells, open: &dyn Fn(i64, i64) -> bool) -> (usize, usize) {
        let walk = |start: (i64, i64), metal: bool, seen: &mut Cells| -> bool {
            let mut border = false;
            let mut stack = vec![start];
            seen.insert(start);
            while let Some((i, j)) = stack.pop() {
                border |= i == -9 || i == 16 || j == -9 || j == 24 || open(i, j);
                for d in [(1, 0), (-1, 0), (0, 1), (0, -1)] {
                    let next = (i + d.0, j + d.1);
                    let inside = (-9..17).contains(&next.0) && (-9..25).contains(&next.1);
                    if inside && cells.contains(&next) == metal && seen.insert(next) {
                        stack.push(next);
                    }
                }
            }
            border
        };
        let mut seen = Cells::new();
        let mut components = 0;
        for &c in cells.iter() {
            if !seen.contains(&c) {
                components += 1;
                walk(c, true, &mut seen);
            }
        }
        let mut seen = Cells::new();
        let mut holes = 0;
        for i in -9..17 {
            for j in -9..25 {
                let c = (i, j);
                if !cells.contains(&c) && !seen.contains(&c) && !walk(c, false, &mut seen) {
                    holes += 1;
                }
            }
        }
        (components, holes)
    }

    #[test]
    fn an_accepted_shape_is_its_cells_moved_and_a_vanished_one_is_empty() {
        let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
        let (mut accepted, mut refused, mut vanished) = (0, 0, 0);
        let outside = |i: i64, j: i64| !(-8..16).contains(&i) || !(-8..24).contains(&j);
        for _ in 0..6000 {
            let shape = Columns::random(&mut rng);
            let (outline, holes) = shape.rings();
            if validate_region(&outline, &holes).is_err() {
                continue;
            }
            let units = rng.below(7) as i64 - 3;
            let bias = EtchBias { units };
            let drawn = drawn_cells(&shape);
            assert_eq!(topology(&drawn, &outside), (1, holes.len()));
            // The cells the bias covers, each moved on its own: the
            // reference, which knows nothing of the rings.
            let moved = moved_cells(&|i, j| shape.metal(i, j), units);
            match bias.apply(&outline, &holes) {
                Ok(region) => {
                    accepted += 1;
                    assert_eq!(
                        cells(&region),
                        moved,
                        "the moved shape is not the cells it should cover: {outline:?} \
                         {holes:?} by {units}"
                    );
                    assert_eq!(region.outline.len(), outline.len());
                    assert!(region
                        .holes
                        .iter()
                        .zip(&holes)
                        .all(|(moved, hole)| moved.len() == hole.len()));
                }
                Err(error) => {
                    refused += 1;
                    if error == Error::Vanished {
                        vanished += 1;
                        assert!(moved.is_empty(), "{outline:?} by {units} is not gone");
                    } else if holes.is_empty() {
                        // A shape without holes is gone only as a whole.
                        assert!(!moved.is_empty(), "{outline:?} by {units} is gone");
                    }
                }
            }
        }
        eprintln!("accepted {accepted}, refused {refused}, vanished {vanished}");
        assert!(accepted > 1000 && refused > 100 && vanished > 0);
    }
}
