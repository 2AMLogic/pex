//! The cells of a stream flattened into the frame of one cell, every
//! point transformed exactly, and kept to a window. Private to
//! [`pex::gds`](super).
//!
//! A placement reflects a point about the x axis, turns it by a number
//! of quarter turns and moves it, in that order; the placements of the
//! chain of references from the top cell compose into one, and every
//! coordinate is an integer throughout, in 128-bit arithmetic. A
//! transform the database grid cannot hold is refused where it is
//! drawn: a magnification other than one, an angle that is not a
//! multiple of 90 degrees, and an absolute magnification or angle,
//! which places a cell in the frame of the top cell rather than in
//! that of its parent.
//!
//! A PATH becomes the rectangles of its segments, the outer quarter of
//! a mitred joint at every turn and, by its type, an extension at each
//! end: pieces that touch or overlap, which the layout merges. Its
//! segments are to be parallel to an axis, none doubling back, and its
//! width even, or its outline leaves the grid. A
//! BOX is a rectangle of its four corners. The hierarchy is walked in
//! the order of the stream, each reference where it stands; an array
//! places its members in the order of its columns and rows, and its
//! spacings, the ends the record gives over the counts, are to be
//! whole database units. A cell whose extent misses the window is not
//! entered, and an element, a PATH with all its pieces, is kept whole
//! when its extent meets the
//! window: nothing is cut at the edge of a window, so a net that
//! crosses it stays one.

use std::collections::HashMap;

use super::elements::{Cell, Element, Transform};
use super::{Error, Place};
use crate::resistance::{validate_region, Point, COORDINATE_LIMIT};

/// A window: the least and the greatest x and y it holds, inclusive.
pub(crate) type Window = (i128, i128, i128, i128);

/// Where an element was drawn: the name of its cell and its position in it.
type Where<'a> = (&'a str, usize);

/// The place of an error in the stream, as [`Error`] names it.
fn place_of(where_: Where<'_>) -> Place {
    Place {
        cell: where_.0.to_owned(),
        element: where_.1,
    }
}

/// A placement: a point is reflected about the x axis when
/// `reflection`, turned by `quarter_turns` quarter turns
/// counter-clockwise, then moved by `(x, y)`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Placement {
    reflection: bool,
    quarter_turns: u8,
    x: i128,
    y: i128,
}

impl Placement {
    /// The placement of the top cell in its own frame.
    fn identity() -> Self {
        Self {
            reflection: false,
            quarter_turns: 0,
            x: 0,
            y: 0,
        }
    }

    /// `(x, y)` reflected and turned, not moved.
    fn turn(self, x: i128, y: i128) -> (i128, i128) {
        let (x, y) = if self.reflection { (x, -y) } else { (x, y) };
        match self.quarter_turns {
            1 => (-y, x),
            2 => (-x, -y),
            3 => (y, -x),
            _ => (x, y),
        }
    }

    fn apply(self, x: i64, y: i64) -> (i128, i128) {
        let (x, y) = self.turn(i128::from(x), i128::from(y));
        (x + self.x, y + self.y)
    }

    /// The placement that applies `inner` first and then `self`.
    fn after(self, inner: Self) -> Self {
        let turns = if self.reflection {
            4 - inner.quarter_turns
        } else {
            inner.quarter_turns
        };
        let (x, y) = self.turn(inner.x, inner.y);
        Self {
            reflection: self.reflection != inner.reflection,
            quarter_turns: (self.quarter_turns + turns) % 4,
            x: x + self.x,
            y: y + self.y,
        }
    }

    /// The placement of a reference of `transform` at `at`, drawn at
    /// `where_`.
    fn of(transform: Option<&Transform>, at: (i64, i64), where_: Where<'_>) -> Result<Self, Error> {
        let mut placement = Self {
            reflection: false,
            quarter_turns: 0,
            x: i128::from(at.0),
            y: i128::from(at.1),
        };
        let Some(transform) = transform else {
            return Ok(placement);
        };
        if transform.absolute {
            return Err(Error::AbsoluteTransform {
                place: place_of(where_),
            });
        }
        if let Some(magnification) = transform.magnification {
            if magnification != 1.0 {
                return Err(Error::UnsupportedMagnification {
                    place: place_of(where_),
                    magnification,
                });
            }
        }
        if let Some(angle) = transform.angle {
            let turns = (angle / 90.0).round();
            if !angle.is_finite() || turns * 90.0 != angle {
                return Err(Error::UnsupportedAngle {
                    place: place_of(where_),
                    angle,
                });
            }
            placement.quarter_turns = (turns as i128).rem_euclid(4) as u8;
        }
        placement.reflection = transform.reflection;
        Ok(placement)
    }
}

/// The extent of a figure in one frame: its least and greatest x and y.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Extent {
    x0: i128,
    y0: i128,
    x1: i128,
    y1: i128,
}

impl Extent {
    /// The extent of `points`, `None` when there are none.
    fn of(points: &[Point]) -> Option<Self> {
        points.iter().fold(None, |extent: Option<Self>, point| {
            let (x, y) = (i128::from(point.x), i128::from(point.y));
            Some(match extent {
                None => Self {
                    x0: x,
                    y0: y,
                    x1: x,
                    y1: y,
                },
                Some(extent) => Self {
                    x0: extent.x0.min(x),
                    y0: extent.y0.min(y),
                    x1: extent.x1.max(x),
                    y1: extent.y1.max(y),
                },
            })
        })
    }

    /// The extent of the rectangle of the two corner points.
    pub(crate) fn of_corners(x0: i64, y0: i64, x1: i64, y1: i64) -> Self {
        Self {
            x0: i128::from(x0),
            y0: i128::from(y0),
            x1: i128::from(x1),
            y1: i128::from(y1),
        }
    }

    /// The extent grown by `by` on every side.
    fn grown(self, by: i128) -> Self {
        Self {
            x0: self.x0 - by,
            y0: self.y0 - by,
            x1: self.x1 + by,
            y1: self.y1 + by,
        }
    }

    /// The extent of both.
    fn hull(self, other: Self) -> Self {
        Self {
            x0: self.x0.min(other.x0),
            y0: self.y0.min(other.y0),
            x1: self.x1.max(other.x1),
            y1: self.y1.max(other.y1),
        }
    }

    /// The extent of this one under `placement`.
    fn placed(self, placement: Placement) -> Self {
        let corners = [
            (self.x0, self.y0),
            (self.x1, self.y0),
            (self.x1, self.y1),
            (self.x0, self.y1),
        ];
        let (x, y) = placement.turn(corners[0].0, corners[0].1);
        let (mut x0, mut y0, mut x1, mut y1) = (x, y, x, y);
        for &(x, y) in &corners[1..] {
            let (x, y) = placement.turn(x, y);
            x0 = x0.min(x);
            y0 = y0.min(y);
            x1 = x1.max(x);
            y1 = y1.max(y);
        }
        Self {
            x0: x0 + placement.x,
            y0: y0 + placement.y,
            x1: x1 + placement.x,
            y1: y1 + placement.y,
        }
    }

    /// Whether the extent meets the window; without one, always.
    pub(crate) fn within(self, window: Option<Window>) -> bool {
        match window {
            None => true,
            Some((x0, y0, x1, y1)) => {
                self.x0 <= x1 && x0 <= self.x1 && self.y0 <= y1 && y0 <= self.y1
            }
        }
    }
}

/// An element placed in the frame of the top cell.
#[derive(Debug)]
pub(crate) struct Placed {
    /// Where it was drawn.
    pub place: Place,
    /// What it is once placed.
    pub kind: PlacedKind,
}

/// A placed element: a polygon with the pair it is drawn on, a text,
/// or a node.
#[derive(Debug)]
pub(crate) enum PlacedKind {
    Polygon {
        layer: u32,
        datatype: u32,
        outline: Vec<Point>,
    },
    Text {
        layer: u32,
        texttype: u32,
        at: Point,
        text: String,
    },
    Node,
}

/// A reference of a cell to another, resolved.
#[derive(Debug, Clone, Copy)]
struct Reference {
    /// The referenced cell.
    cell: usize,
    /// The placement of the reference in the frame of its cell.
    placement: Placement,
    /// The counts and the spacings of an array: its columns and rows,
    /// and the displacement of a column and of a row, which are the
    /// ends the record gives over the counts.
    array: Option<Array>,
}

#[derive(Debug, Clone, Copy)]
struct Array {
    columns: i64,
    rows: i64,
    column: (i128, i128),
    row: (i128, i128),
}

impl Array {
    /// The array of an AREF at `at`, refused when a spacing is not a
    /// whole number of database units.
    fn of(
        array: &super::elements::Array,
        at: (i64, i64),
        where_: Where<'_>,
    ) -> Result<Self, Error> {
        if array.columns <= 0 || array.rows <= 0 {
            return Err(Error::BadArray {
                place: place_of(where_),
            });
        }
        let end = |displaced: (i64, i64), count: i64| {
            let (dx, dy) = (
                i128::from(displaced.0 - at.0),
                i128::from(displaced.1 - at.1),
            );
            let spacing = (dx / i128::from(count), dy / i128::from(count));
            let whole = spacing.0 * i128::from(count) == dx && spacing.1 * i128::from(count) == dy;
            (spacing, whole)
        };
        let (column, whole_column) = end(array.column_end, array.columns);
        let (row, whole_row) = end(array.row_end, array.rows);
        if !(whole_column && whole_row) {
            return Err(Error::OffGridArray {
                place: place_of(where_),
            });
        }
        Ok(Self {
            columns: array.columns,
            rows: array.rows,
            column,
            row,
        })
    }

    /// The placements of the members, in the order of the columns and
    /// the rows, each the placement of the reference moved by the
    /// spacing.
    fn members(&self, reference: Placement) -> impl Iterator<Item = Placement> + '_ {
        let Array { columns, rows, .. } = *self;
        (0..rows)
            .flat_map(move |r| (0..columns).map(move |c| (c, r)))
            .map(move |(c, r)| {
                let mut member = reference;
                member.x += i128::from(c) * self.column.0 + i128::from(r) * self.row.0;
                member.y += i128::from(c) * self.column.1 + i128::from(r) * self.row.1;
                member
            })
    }
}

/// Flattens the cell `top` of `cells` into its own frame, keeping what
/// meets `window`, and refuses more than `limit` placed elements and
/// instances.
pub(crate) fn flatten(
    cells: &[Cell],
    top: usize,
    window: Option<Window>,
    limit: usize,
) -> Result<Vec<Placed>, Error> {
    let index: HashMap<&str, usize> = cells
        .iter()
        .enumerate()
        .map(|(i, cell)| (cell.name.as_str(), i))
        .collect();
    // The cells reachable from the top, leaves first; a cell reached
    // while it is being reached is a cycle. A reference is resolved, by
    // element, as the walk meets it, so nothing outside the tree of the
    // top cell is validated.
    let mut references: Vec<Vec<Option<Reference>>> = vec![Vec::new(); cells.len()];
    references[top] = vec![None; cells[top].elements.len()];
    let mut order: Vec<usize> = Vec::new();
    let mut state = vec![0_u8; cells.len()];
    state[top] = 1;
    // Each cell with the element the walk reads next.
    let mut stack = vec![(top, 0_usize)];
    while let Some(&mut (cell, ref mut next)) = stack.last_mut() {
        let element = *next;
        let Some(element_drawn) = cells[cell].elements.get(element) else {
            state[cell] = 2;
            order.push(cell);
            stack.pop();
            continue;
        };
        *next += 1;
        let Element::Reference {
            name,
            transform,
            at,
            array,
        } = element_drawn
        else {
            continue;
        };
        let where_ = (cells[cell].name.as_str(), element);
        let child = *index
            .get(name.as_str())
            .ok_or_else(|| Error::UnknownCell { name: name.clone() })?;
        let placement = Placement::of(transform.as_ref(), *at, where_)?;
        let array = match array {
            Some(array) => Some(Array::of(array, *at, where_)?),
            None => None,
        };
        references[cell][element] = Some(Reference {
            cell: child,
            placement,
            array,
        });
        match state[child] {
            1 => {
                return Err(Error::CyclicHierarchy {
                    cell: cells[child].name.clone(),
                });
            }
            0 => {
                state[child] = 1;
                references[child] = vec![None; cells[child].elements.len()];
                stack.push((child, 0));
            }
            _ => {}
        }
    }

    // The extent of every reachable cell in its own frame, leaves first.
    let mut extents: Vec<Option<Extent>> = vec![None; cells.len()];
    for &cell in &order {
        let mut extent: Option<Extent> = None;
        let hull = |own: Option<Extent>, extent: Option<Extent>| match (extent, own) {
            (Some(a), Some(b)) => Some(a.hull(b)),
            (None, some) | (some, None) => some,
        };
        for drawn in &cells[cell].elements {
            let own = match drawn {
                Element::Boundary { points, .. } | Element::Box { points, .. } => {
                    Extent::of(&raw(points))
                }
                Element::Path {
                    width,
                    bgn_extn,
                    end_extn,
                    points,
                    ..
                } => Extent::of(&raw(points)).map(|extent| {
                    let width = width.unwrap_or(0).unsigned_abs() as i128 + 1;
                    extent.grown(width + i128::from((*bgn_extn).max(0) + (*end_extn).max(0)))
                }),
                Element::Text { at, .. } => Extent::of(&[Point::new(at.0, at.1)]),
                Element::Node | Element::Reference { .. } => None,
            };
            extent = hull(own, extent);
        }
        for reference in references[cell].iter().flatten() {
            let Some(child) = extents[reference.cell] else {
                continue;
            };
            let members: Vec<Placement> = match &reference.array {
                None => vec![reference.placement],
                Some(array) => {
                    let Array { columns, rows, .. } = *array;
                    let base = reference.placement;
                    [
                        (0, 0),
                        (columns - 1, 0),
                        (0, rows - 1),
                        (columns - 1, rows - 1),
                    ]
                    .into_iter()
                    .map(|(c, r)| {
                        let mut corner = base;
                        corner.x += i128::from(c) * array.column.0 + i128::from(r) * array.row.0;
                        corner.y += i128::from(c) * array.column.1 + i128::from(r) * array.row.1;
                        corner
                    })
                    .collect()
                }
            };
            for member in members {
                extent = hull(Some(child.placed(member)), extent);
            }
        }
        extents[cell] = extent;
    }

    // The walk: each reference where it stands in the stream.
    struct Frame {
        cell: usize,
        placement: Placement,
        next: usize,
    }
    let mut placed = Vec::new();
    let mut count = 0_usize;
    let mut stack = vec![Frame {
        cell: top,
        placement: Placement::identity(),
        next: 0,
    }];
    while !stack.is_empty() {
        let top = stack.len() - 1;
        let cell = stack[top].cell;
        let placement = stack[top].placement;
        if stack[top].next == cells[cell].elements.len() {
            stack.pop();
            continue;
        }
        let element = stack[top].next;
        stack[top].next += 1;
        let where_ = (cells[cell].name.as_str(), element);
        let mut keep = |kind: PlacedKind, extent: Option<Extent>| -> Result<(), Error> {
            count += 1;
            if count > limit {
                return Err(Error::ExpansionLimit { limit });
            }
            if extent.is_none_or(|extent| extent.within(window)) {
                placed.push(Placed {
                    place: place_of(where_),
                    kind,
                });
            }
            Ok(())
        };
        match &cells[cell].elements[element] {
            Element::Boundary {
                layer,
                datatype,
                points,
            } => {
                let outline = polygon(points, placement, where_)?;
                let extent = Extent::of(&outline);
                keep(
                    PlacedKind::Polygon {
                        layer: *layer,
                        datatype: *datatype,
                        outline,
                    },
                    extent,
                )?;
            }
            Element::Box {
                layer,
                boxtype,
                points,
            } => {
                let outline = rectangle(points, placement, where_)?;
                let extent = Extent::of(&outline);
                keep(
                    PlacedKind::Polygon {
                        layer: *layer,
                        datatype: *boxtype,
                        outline,
                    },
                    extent,
                )?;
            }
            Element::Path {
                layer,
                datatype,
                pathtype,
                width,
                bgn_extn,
                end_extn,
                points,
            } => {
                let pieces = path(
                    *pathtype, *width, *bgn_extn, *end_extn, points, placement, where_,
                )?;
                // The window takes or leaves the whole path.
                let whole = pieces
                    .iter()
                    .filter_map(|outline| Extent::of(outline))
                    .reduce(Extent::hull);
                for outline in pieces {
                    keep(
                        PlacedKind::Polygon {
                            layer: *layer,
                            datatype: *datatype,
                            outline,
                        },
                        whole,
                    )?;
                }
            }
            Element::Text {
                layer,
                texttype,
                at,
                text,
            } => {
                let at = placed_point(*at, placement, where_)?;
                let extent = Extent::of(&[at]);
                keep(
                    PlacedKind::Text {
                        layer: *layer,
                        texttype: *texttype,
                        at,
                        text: text.clone(),
                    },
                    extent,
                )?;
            }
            Element::Node => keep(PlacedKind::Node, None)?,
            Element::Reference { .. } => {
                let reference = references[cell][element]
                    .as_ref()
                    .expect("the reference of the element");
                // A spacing is in the frame of the referencing cell, so
                // a member is placed there and then by the parent. One
                // at a time: the limit bounds what an array allocates.
                let single = reference.array.is_none().then_some(reference.placement);
                let members = single
                    .into_iter()
                    .chain(
                        reference
                            .array
                            .iter()
                            .flat_map(|array| array.members(reference.placement)),
                    )
                    .map(|member| placement.after(member));
                let mut entering = Vec::new();
                for member in members {
                    count += 1;
                    if count > limit {
                        return Err(Error::ExpansionLimit { limit });
                    }
                    if extents[reference.cell]
                        .is_none_or(|extent| extent.placed(member).within(window))
                    {
                        entering.push(Frame {
                            cell: reference.cell,
                            placement: member,
                            next: 0,
                        });
                    }
                }
                for frame in entering.into_iter().rev() {
                    stack.push(frame);
                }
            }
        }
    }
    Ok(placed)
}

/// The points of an element in the frame of its cell, as [`Point`]s.
fn raw(points: &[(i64, i64)]) -> Vec<Point> {
    points.iter().map(|&(x, y)| Point::new(x, y)).collect()
}

/// A point of an element in the frame of the top cell, within the
/// limit of the engines.
fn placed_point(at: (i64, i64), placement: Placement, where_: Where<'_>) -> Result<Point, Error> {
    let (x, y) = placement.apply(at.0, at.1);
    let limit = i128::from(COORDINATE_LIMIT);
    if x.abs() > limit || y.abs() > limit {
        return Err(Error::CoordinateOutOfRange {
            place: place_of(where_),
            value: x.abs().max(y.abs()),
        });
    }
    Ok(Point::new(x as i64, y as i64))
}

/// The outline of a closed boundary: its points transformed, without
/// the closing point and without a vertex repeated next to itself, and
/// a simple ring.
fn polygon(
    points: &[(i64, i64)],
    placement: Placement,
    where_: Where<'_>,
) -> Result<Vec<Point>, Error> {
    let mut outline: Vec<Point> = Vec::with_capacity(points.len());
    for &point in points {
        let point = placed_point(point, placement, where_)?;
        if outline.last() != Some(&point) {
            outline.push(point);
        }
    }
    if outline.len() < 2 {
        return Err(Error::DegenerateBoundary {
            place: place_of(where_),
            points: points.len(),
        });
    }
    if outline.first() != outline.last() {
        return Err(Error::OpenBoundary {
            place: place_of(where_),
            points: points.len(),
        });
    }
    outline.pop();
    if outline.len() < 3 {
        return Err(Error::DegenerateBoundary {
            place: place_of(where_),
            points: points.len(),
        });
    }
    validate_region(&outline, &[]).map_err(|source| Error::InvalidPolygon {
        place: place_of(where_),
        source,
    })?;
    Ok(outline)
}

/// The outline of a box, counter-clockwise from its lowest corner: its
/// distinct points are to be the four corners of their extent.
fn rectangle(
    points: &[(i64, i64)],
    placement: Placement,
    where_: Where<'_>,
) -> Result<Vec<Point>, Error> {
    let mut corners: Vec<Point> = Vec::with_capacity(points.len());
    for &point in points {
        let point = placed_point(point, placement, where_)?;
        if !corners.contains(&point) {
            corners.push(point);
        }
    }
    let (x0, x1) = corners
        .iter()
        .fold((i64::MAX, i64::MIN), |(a, b), p| (a.min(p.x), b.max(p.x)));
    let (y0, y1) = corners
        .iter()
        .fold((i64::MAX, i64::MIN), |(a, b), p| (a.min(p.y), b.max(p.y)));
    let outline = [
        Point::new(x0, y0),
        Point::new(x1, y0),
        Point::new(x1, y1),
        Point::new(x0, y1),
    ];
    if corners.len() != 4 || outline.iter().any(|corner| !corners.contains(corner)) {
        return Err(Error::SkewedBox {
            place: place_of(where_),
        });
    }
    Ok(outline.to_vec())
}

/// The pieces of a PATH in the frame of the top cell.
fn path(
    pathtype: i64,
    width: Option<i64>,
    bgn_extn: i64,
    end_extn: i64,
    points: &[(i64, i64)],
    placement: Placement,
    where_: Where<'_>,
) -> Result<Vec<Vec<Point>>, Error> {
    let source = points;
    let mut points: Vec<(i64, i64)> = Vec::with_capacity(source.len());
    for &point in source {
        let point = placed_point(point, placement, where_)?;
        let value = (point.x, point.y);
        if points.last() != Some(&value) {
            points.push(value);
        }
    }
    let width = width.unwrap_or(0);
    if width == 0 {
        return Err(Error::ZeroWidthPath {
            place: place_of(where_),
        });
    }
    let width = width.unsigned_abs();
    if !width.is_multiple_of(2) {
        return Err(Error::OddPathWidth {
            place: place_of(where_),
            width: width as i64,
        });
    }
    let half = i64::try_from(width / 2).expect("a width of four bytes");
    let rectangle = |x0: i64, y0: i64, x1: i64, y1: i64| {
        vec![
            Point::new(x0, y0),
            Point::new(x1, y0),
            Point::new(x1, y1),
            Point::new(x0, y1),
        ]
    };
    let square = |x: i64, y: i64| rectangle(x - half, y - half, x + half, y + half);
    let direction = |from: (i64, i64), to: (i64, i64)| -> Result<(i64, i64), Error> {
        match (to.0.cmp(&from.0), to.1.cmp(&from.1)) {
            (std::cmp::Ordering::Equal, _) => Ok((0, (to.1 - from.1).signum())),
            (_, std::cmp::Ordering::Equal) => Ok(((to.0 - from.0).signum(), 0)),
            _ => Err(Error::ObliquePath {
                place: place_of(where_),
            }),
        }
    };
    let (Some(&first), Some(&last)) = (points.first(), points.last()) else {
        return Err(Error::DegeneratePath {
            place: place_of(where_),
        });
    };
    if points.len() == 1 {
        return match pathtype {
            2 => Ok(vec![square(first.0, first.1)]),
            _ => Err(Error::DegeneratePath {
                place: place_of(where_),
            }),
        };
    }
    // The points at which the path turns, with its two ends: a point
    // on a straight run is no joint.
    let mut vertices = vec![first];
    let mut heading = direction(first, points[1])?;
    for pair in points[1..].windows(2) {
        let next = direction(pair[0], pair[1])?;
        if next == (-heading.0, -heading.1) {
            return Err(Error::ReversedPath {
                place: place_of(where_),
            });
        }
        if next != heading {
            vertices.push(pair[0]);
            heading = next;
        }
    }
    vertices.push(last);
    let points = vertices;
    let mut pieces = Vec::new();
    for pair in points.windows(2) {
        let (from, to) = (pair[0], pair[1]);
        let (dx, dy) = direction(from, to)?;
        let (x0, x1) = if dx == 0 {
            (from.0 - half, from.0 + half)
        } else {
            (from.0.min(to.0), from.0.max(to.0))
        };
        let (y0, y1) = if dy == 0 {
            (from.1 - half, from.1 + half)
        } else {
            (from.1.min(to.1), from.1.max(to.1))
        };
        pieces.push(rectangle(x0, y0, x1, y1));
    }
    // A mitred joint adds the quarter outside the turn, which neither
    // segment covers.
    for turn in points.windows(3) {
        let at = turn[1];
        let (inward, outward) = (direction(turn[0], at)?, direction(at, turn[2])?);
        let (x, y) = (
            at.0 + (inward.0 - outward.0) * half,
            at.1 + (inward.1 - outward.1) * half,
        );
        pieces.push(rectangle(
            at.0.min(x),
            at.1.min(y),
            at.0.max(x),
            at.1.max(y),
        ));
    }
    let mut cap = |end: (i64, i64), inner: (i64, i64), by: i64| -> Result<(), Error> {
        if by < 0 {
            return Err(Error::NegativePathExtension {
                place: place_of(where_),
            });
        }
        if by == 0 {
            return Ok(());
        }
        let (dx, dy) = direction(inner, end)?;
        let (x0, x1) = if dx == 0 {
            (end.0 - half, end.0 + half)
        } else {
            (end.0.min(end.0 + dx * by), end.0.max(end.0 + dx * by))
        };
        let (y0, y1) = if dy == 0 {
            (end.1 - half, end.1 + half)
        } else {
            (end.1.min(end.1 + dy * by), end.1.max(end.1 + dy * by))
        };
        pieces.push(rectangle(x0, y0, x1, y1));
        Ok(())
    };
    match pathtype {
        0 => {}
        // Each extension runs from its end away from the path.
        2 => {
            cap(first, points[1], half)?;
            cap(last, points[points.len() - 2], half)?;
        }
        4 => {
            cap(first, points[1], bgn_extn)?;
            cap(last, points[points.len() - 2], end_extn)?;
        }
        1 => {
            return Err(Error::RoundEndPath {
                place: place_of(where_),
            })
        }
        other => {
            return Err(Error::UnknownPathType {
                place: place_of(where_),
                pathtype: other,
            })
        }
    }
    Ok(pieces)
}
