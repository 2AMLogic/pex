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
//! corner where the metal turns through 90 degrees is where its two moved
//! edges meet, and so moves diagonally, by the bias on each axis: a convex
//! corner away from the metal under a positive bias and into it under a
//! negative one, a concave corner the other way round. A vertex the ring
//! runs straight through moves with its edge. The biased shape has the
//! vertices of the drawn one, in the same order and orientation: none is
//! added and none is lost, so that a mesh of the biased shape is cut where
//! a mesh of the same shape drawn at its final size is.
//!
//! # Manhattan outlines
//!
//! An outline or a hole is biased when every edge of it is horizontal or
//! vertical. A nonzero bias on one with an edge of another slope is an
//! [`Error::ObliqueEdge`] naming the edge, not a rounded corner: an oblique
//! edge moved along its normal does not land on database units, a 45 degree
//! edge moved `d` units going `d / √2` on each axis. With zero bias an
//! oblique shape is accepted as drawn.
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
//! was drawn and meets its neighbours in a simple ring: then it is the
//! shape moved, which the unit tests hold against the cells of the shape
//! moved one by one. A part of the shape drawn narrower than twice the
//! bias is not quietly done away with, then: the shape is refused.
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
    contains, in_range, validate_polygon, validate_region, Point, RegionError, Segment,
};

/// A bias is a whole number of database units when its size in units is
/// within this fraction of one, of the larger of 1 and that number.
pub const FRACTION_TOLERANCE: f64 = 1e-9;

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
    /// Edge `edge` of the outline, or of hole `hole`, is not horizontal or
    /// vertical.
    ObliqueEdge { hole: Option<usize>, edge: usize },
    /// The outline as drawn is not a region `pex::resistance` accepts.
    InvalidRegion(RegionError),
    /// A coordinate of the biased shape is beyond the `2^40` limit, at
    /// vertex `index` of the outline or of hole `hole`.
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
            Self::ObliqueEdge { hole, edge } => write!(
                f,
                "edge {edge} of {} is not horizontal or vertical",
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

/// Applies an etch bias of `etch_bias_um` micrometres to the outline with
/// holes `outline` and `holes`, whose coordinates are in database units of
/// `dbu_um` micrometres.
///
/// # Errors
///
/// Returns an [`Error`] for a bias that is not a whole number of database
/// units, for a nonzero bias on an edge that is not horizontal or
/// vertical, and for a bias that would leave the shape with another
/// topology than the one drawn; the module documentation lists them. The
/// outline as drawn is validated first, and a fault of it is an
/// [`Error::InvalidRegion`].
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
        let rings = std::iter::once((None, outline.as_slice())).chain(
            holes
                .iter()
                .enumerate()
                .map(|(hole, ring)| (Some(hole), ring.as_slice())),
        );
        for (hole, ring) in rings {
            for (edge, segment) in ring.iter().enumerate() {
                if self.units != 0 && segment.a.x != segment.b.x && segment.a.y != segment.b.y {
                    return Err(Error::ObliqueEdge { hole, edge });
                }
            }
        }
        if self.units == 0 {
            return Ok(points_of(&outline, &holes));
        }
        self.move_region(&outline, &holes)
    }

    /// The validated drawn region moved, then checked: every ring within
    /// the coordinate limit and of the fate it is allowed, and the rings
    /// as a region again.
    fn move_region(&self, outline: &[Segment], holes: &[Vec<Segment>]) -> Result<Region, Error> {
        let moved_outline = offset(outline, self.shift(outline, true));
        let moved_holes: Vec<Vec<Segment>> = holes
            .iter()
            .map(|hole| offset(hole, self.shift(hole, false)))
            .collect();
        for (hole, ring) in std::iter::once((None, moved_outline.as_slice())).chain(
            moved_holes
                .iter()
                .enumerate()
                .map(|(hole, ring)| (Some(hole), ring.as_slice())),
        ) {
            for (index, segment) in ring.iter().enumerate() {
                if !in_range(segment.a.x, segment.a.y) {
                    return Err(Error::CoordinateOutOfRange {
                        hole,
                        index,
                        value: segment.a.x.wrapping_abs().max(segment.a.y.wrapping_abs()),
                    });
                }
            }
        }
        let outline_fate = fate(outline, &moved_outline, None, self.units);
        if outline_fate != Fate::Whole {
            return Err(lost(outline_fate, None));
        }
        let hole_fates: Vec<Fate> = holes
            .iter()
            .zip(&moved_holes)
            .enumerate()
            .map(|(hole, (drawn, moved))| fate(drawn, moved, Some(hole), self.units))
            .collect();
        for (hole, &fate) in hole_fates.iter().enumerate() {
            if fate != Fate::Whole {
                return Err(lost(fate, Some(hole)));
            }
        }
        let region = points_of(&moved_outline, &moved_holes);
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

    /// Where the bias takes `p`, a vertex of the validated drawn region
    /// with rings `outline` and `holes` or a point inside one of their
    /// edges: a vertex as a vertex and a point of an edge with its edge.
    /// `None` when `p` lies on neither, for the caller's own check of the
    /// boundary to report.
    pub(crate) fn on_boundary(
        &self,
        outline: &[Segment],
        holes: &[Vec<Segment>],
        p: Point,
    ) -> Option<Point> {
        let rings = std::iter::once((true, outline))
            .chain(holes.iter().map(|ring| (false, ring.as_slice())));
        for (is_outline, ring) in rings {
            if let Some(index) = ring.iter().position(|s| s.a == p) {
                return Some(vertex(ring, self.shift(ring, is_outline), index));
            }
            if let Some(segment) = ring.iter().find(|s| inside(**s, p)) {
                let shift = self.shift(ring, is_outline);
                let (dx, dy) = normal(segment);
                return Some(moved(p, shift * dx, shift * dy));
            }
        }
        None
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
/// An outline is gone when, shrunk, nothing of area is left in it, and a
/// hole when, shrunk, nothing of area is left in it: a ring gone is
/// reported before how its moved edges cross, which says nothing once
/// they do. Otherwise the ring is
/// crossed when an edge of it no longer runs as drawn or when it is not a
/// simple ring, and whole when every moved edge runs as drawn and they
/// meet in a simple ring of the orientation drawn.
fn fate(drawn: &[Segment], moved: &[Segment], hole: Option<usize>, units: i64) -> Fate {
    let shrink = match hole {
        None => -units,
        Some(_) => units,
    };
    if shrink > 0 && shrinks_to_nothing(drawn, i128::from(shrink)) {
        return Fate::Gone;
    }
    let run = |axis: fn(Point) -> i64, drawn: &Segment, moved: &Segment| {
        (i128::from(axis(drawn.b)) - i128::from(axis(drawn.a)))
            * (i128::from(axis(moved.b)) - i128::from(axis(moved.a)))
    };
    let runs: Vec<i128> = drawn
        .iter()
        .zip(moved)
        .map(|(drawn, moved)| {
            if drawn.a.x != drawn.b.x {
                run(|p| p.x, drawn, moved)
            } else {
                run(|p| p.y, drawn, moved)
            }
        })
        .collect();
    if runs.iter().any(|&run| run <= 0)
        || validate_polygon(&moved.iter().map(|s| s.a).collect::<Vec<_>>(), hole).is_err()
    {
        Fate::Crossed
    } else {
        Fate::Whole
    }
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

/// Twice the signed area of `ring`, exactly.
fn twice_area(ring: &[Segment]) -> i128 {
    ring.iter()
        .map(|s| i128::from(s.a.x) * i128::from(s.b.y) - i128::from(s.b.x) * i128::from(s.a.y))
        .sum()
}

/// The unit normal of a horizontal or vertical segment, to the right of
/// its direction.
fn normal(segment: &Segment) -> (i128, i128) {
    let sign = |up: bool, down: bool| up as i128 - down as i128;
    (
        sign(segment.b.y > segment.a.y, segment.b.y < segment.a.y),
        sign(segment.b.x < segment.a.x, segment.b.x > segment.a.x),
    )
}

/// `p` moved `dx` and `dy`, beyond `i64` only as far as the limit check
/// needs to see.
fn moved(p: Point, dx: i128, dy: i128) -> Point {
    Point::new((i128::from(p.x) + dx) as i64, (i128::from(p.y) + dy) as i64)
}

/// Vertex `index` of `ring` with every edge moved `shift` along its right
/// normal: where the two edges that meet there meet after the move. Edges
/// that run straight through it land on one line and move it once.
fn vertex(ring: &[Segment], shift: i128, index: usize) -> Point {
    let previous = normal(&ring[(index + ring.len() - 1) % ring.len()]);
    let next = normal(&ring[index]);
    let (dx, dy) = if previous == next {
        previous
    } else {
        (previous.0 + next.0, previous.1 + next.1)
    };
    moved(ring[index].a, shift * dx, shift * dy)
}

/// `ring` with every edge moved `shift` along its right normal.
fn offset(ring: &[Segment], shift: i128) -> Vec<Segment> {
    (0..ring.len())
        .map(|index| Segment {
            a: vertex(ring, shift, index),
            b: vertex(ring, shift, (index + 1) % ring.len()),
        })
        .collect()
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

    #[test]
    fn an_oblique_edge_is_refused_by_a_nonzero_bias() {
        let oblique_outline = vec![
            Point::new(0, 0),
            Point::new(300, 0),
            Point::new(300, 400),
            Point::new(0, 100),
        ];
        let oblique_hole = vec![
            Point::new(300, 100),
            Point::new(500, 120),
            Point::new(480, 300),
            Point::new(300, 300),
        ];
        for bias in [0.01, -0.01] {
            assert_eq!(
                apply(&oblique_outline, &[], bias).unwrap_err(),
                Error::ObliqueEdge {
                    hole: None,
                    edge: 2
                }
            );
            assert_eq!(
                apply(
                    &rect(0, 0, 1000, 1000),
                    &[rect(100, 100, 200, 300), oblique_hole.clone()],
                    bias
                )
                .unwrap_err(),
                Error::ObliqueEdge {
                    hole: Some(1),
                    edge: 0
                }
            );
        }
        // Drawn as they are, with no bias, both are regions.
        assert_eq!(
            apply(&oblique_outline, &[], 0.0).unwrap().outline,
            oblique_outline
        );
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
