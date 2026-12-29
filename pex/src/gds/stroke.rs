//! The outline of a PATH, stroked from its centreline in integer
//! arithmetic. Private to [`pex::gds`](super).
//!
//! The centreline is placed in the frame of the top cell first and
//! stroked there, every rounding symmetric about the vertex it is made
//! at, so the outline does not depend on the direction the points are
//! given in (with the extensions exchanged) nor on a quarter turn or a
//! reflection of the placement.
//!
//! # Offsets
//!
//! The offset of a segment of direction `d` is the normal of length half
//! the width, each component rounded to the nearest database unit, and
//! an end extension is the vector of its length along `d`, rounded the
//! same way. Both are exact for an axis-aligned segment. A rounded
//! component is never halfway between two units. Axis-aligned and 45
//! degree rails keep their slopes through joints. At other slopes,
//! rounding the joints independently can change the slope of a rail.
//!
//! # Joints
//!
//! Two edges meet in a mitre where their lines cross. When the crossing
//! is not a database point, it is rounded along the line of an
//! axis-aligned or 45 degree segment, which keeps that edge at its
//! exact angle, and per component relative to the centreline vertex
//! when neither segment is one; two 45 degree or axis-aligned edges of
//! one path always cross on the grid. A turn of more than 120 degrees,
//! where the mitre would reach beyond twice the half width, is bevelled
//! on its outer side. Nearly parallel rounded lines can cross far from
//! the joint. For a forward turn with tangent at most 1/16 in magnitude
//! (about 3.6 degrees), use the offset at the vertex if half the width
//! times that tangent is at most 4 database units. An axis-aligned or
//! 45 degree rail supplies the offset if present, otherwise take the
//! rounded mean of the two offsets.
//!
//! # Ends
//!
//! A round end (PATHTYPE 1) approximates a semicircle with half of a
//! regular circumscribed octagon. Its chamfer length and projected
//! offsets are rounded to the grid. A chord can therefore cut inside
//! the semicircle. Label containment uses the resulting polygon.

use super::flatten::{place_of, placed_point, Placement, Where};
use super::Error;
use crate::resistance::{validate_region, Point, COORDINATE_LIMIT};

type Vector = (i128, i128);

fn add(a: Vector, b: Vector) -> Vector {
    (a.0 + b.0, a.1 + b.1)
}

fn sub(a: Vector, b: Vector) -> Vector {
    (a.0 - b.0, a.1 - b.1)
}

fn dot(a: Vector, b: Vector) -> i128 {
    a.0 * b.0 + a.1 * b.1
}

fn cross(a: Vector, b: Vector) -> i128 {
    a.0 * b.1 - a.1 * b.0
}

/// The 256-bit product of `a` and `b`, high half first, so that two
/// products compare as their tuples.
fn wide(a: u128, b: u128) -> (u128, u128) {
    let half = u128::from(u64::MAX);
    let (a1, a0, b1, b0) = (a >> 64, a & half, b >> 64, b & half);
    let (low, mid, other, high) = (a0 * b0, a0 * b1, a1 * b0, a1 * b1);
    let carry = (low >> 64) + (mid & half) + (other & half);
    (
        high + (mid >> 64) + (other >> 64) + (carry >> 64),
        (carry << 64) | (low & half),
    )
}

fn square(a: u128) -> (u128, u128) {
    wide(a, a)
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

/// `length * component / |d|` to the nearest integer, for a component of
/// the direction `d`. `length` and the components of `d` are at most
/// twice [`COORDINATE_LIMIT`].
fn component(length: i128, component: i128, d: Vector) -> i128 {
    let norm = dot(d, d).unsigned_abs();
    let target = 2 * length.unsigned_abs() * component.unsigned_abs();
    let target = square(target);
    // The greatest `r` with `(2 r - 1) |d| <= 2 |length * component|`.
    let (mut low, mut high) = (0, length.unsigned_abs());
    while low < high {
        let r = low + (high - low).div_ceil(2);
        if wide((2 * r - 1) * (2 * r - 1), norm) <= target {
            low = r;
        } else {
            high = r - 1;
        }
    }
    low as i128 * length.signum() * component.signum()
}

/// The vector of length `length` along `d`, rounded.
fn along(length: i128, d: Vector) -> Vector {
    (component(length, d.0, d), component(length, d.1, d))
}

/// The vector of length `length` a quarter turn left of `d`, rounded.
fn across(length: i128, d: Vector) -> Vector {
    let (x, y) = along(length, d);
    (-y, x)
}

/// Whether `d` is parallel to an axis or to a diagonal.
fn octilinear(d: Vector) -> bool {
    d.0 == 0 || d.1 == 0 || d.0.abs() == d.1.abs()
}

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.unsigned_abs(), b.unsigned_abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a as i128
}

/// Where the edges of two segments of directions `a` and `b`, offset by
/// `m` and `n` from their common vertex, meet, relative to that vertex.
/// `None` when that is farther than any database point.
fn mitre(a: Vector, m: Vector, b: Vector, n: Vector, half: i128) -> Option<Vector> {
    let turn = cross(a, b).abs();
    let forward = dot(a, b);
    // |tan(angle)| = |cross| / dot on a forward turn. Limit both the
    // angle and its effect across the half width, even on narrow paths.
    if 16 * turn <= forward && half * turn <= 4 * forward {
        return Some(if octilinear(a) {
            m
        } else if octilinear(b) {
            n
        } else {
            (nearest(m.0 + n.0, 2), nearest(m.1 + n.1, 2))
        });
    }
    // The first line is the one to round along.
    let (a, m, b, n) = if !octilinear(a) && octilinear(b) {
        (b, n, a, m)
    } else {
        (a, m, b, n)
    };
    // The crossing is `m + a * num / den`.
    let (num, den) = (cross(sub(n, m), b), cross(a, b));
    let point = if octilinear(a) {
        let steps = gcd(a.0, a.1);
        let count = nearest(num * steps, den);
        (
            m.0.checked_add(count.checked_mul(a.0 / steps)?)?,
            m.1.checked_add(count.checked_mul(a.1 / steps)?)?,
        )
    } else {
        (
            nearest(m.0 * den + num * a.0, den),
            nearest(m.1 * den + num * a.1, den),
        )
    };
    let limit = 4 * u128::from(COORDINATE_LIMIT.unsigned_abs());
    (point.0.unsigned_abs() <= limit && point.1.unsigned_abs() <= limit).then_some(point)
}

/// Drops every vertex of the ring that lies on the line through its
/// neighbours: a repeated point, a point within a straight edge and the
/// tip of an edge that is retraced. None of them bounds any area.
fn drop_straight_vertices(ring: &mut Vec<Point>) {
    let (mut at, mut kept) = (0, 0);
    while ring.len() >= 3 && kept < ring.len() {
        let len = ring.len();
        let (a, b, c) = (ring[(at + len - 1) % len], ring[at], ring[(at + 1) % len]);
        let cross = i128::from(b.x - a.x) * i128::from(c.y - a.y)
            - i128::from(b.y - a.y) * i128::from(c.x - a.x);
        if cross == 0 {
            ring.remove(at);
            at = (at + len - 2) % (len - 1);
            kept = 0;
        } else {
            at = (at + 1) % len;
            kept += 1;
        }
    }
}

/// The outline of a PATH in the frame of the top cell, counter-clockwise
/// from its leftmost vertex, the lowest of those.
pub(super) fn path(
    pathtype: i64,
    width: Option<i64>,
    bgn_extn: i64,
    end_extn: i64,
    points: &[(i64, i64)],
    placement: Placement,
    where_: Where<'_>,
) -> Result<Vec<Point>, Error> {
    let place = || place_of(where_);
    let width = width.unwrap_or(0);
    if width == 0 {
        return Err(Error::ZeroWidthPath { place: place() });
    }
    let width = width.unsigned_abs();
    if !width.is_multiple_of(2) {
        return Err(Error::OddPathWidth {
            place: place(),
            width: width as i64,
        });
    }
    let bounded = |length: i128| {
        if length > i128::from(COORDINATE_LIMIT) {
            Err(Error::CoordinateOutOfRange {
                place: place(),
                value: length,
            })
        } else {
            Ok(length)
        }
    };
    let half = bounded(i128::from(width / 2))?;
    let mut points = points
        .iter()
        .map(|&point| {
            placed_point(point, placement, where_).map(|p| (i128::from(p.x), i128::from(p.y)))
        })
        .collect::<Result<Vec<Vector>, _>>()?;
    points.dedup();
    if points.is_empty() || (points.len() == 1 && !matches!(pathtype, 1 | 2)) {
        return Err(Error::DegeneratePath { place: place() });
    }
    let (begin, end) = match pathtype {
        0 => (0, 0),
        2 => (half, half),
        4 if bgn_extn >= 0 && end_extn >= 0 => (
            bounded(i128::from(bgn_extn))?,
            bounded(i128::from(end_extn))?,
        ),
        4 => return Err(Error::NegativePathExtension { place: place() }),
        // How far the edges of a round end run past the last point.
        1 => {
            // `half * (sqrt(2) - 1)`, rounded.
            let diagonal = (8 * half.unsigned_abs().pow(2)).isqrt().div_ceil(2);
            let chamfer = diagonal as i128 - half;
            (chamfer, chamfer)
        }
        other => {
            return Err(Error::UnknownPathType {
                place: place(),
                pathtype: other,
            })
        }
    };

    // A point a straight run passes through is no joint.
    let mut vertices: Vec<Vector> = Vec::with_capacity(points.len());
    for point in points {
        if let [.., before, last] = vertices[..] {
            let (a, b) = (sub(last, before), sub(point, last));
            if cross(a, b) == 0 {
                if dot(a, b) < 0 {
                    return Err(Error::ReversedPath { place: place() });
                }
                vertices.pop();
            }
        }
        vertices.push(point);
    }
    let mut directions: Vec<Vector> = vertices.windows(2).map(|w| sub(w[1], w[0])).collect();
    // A single extended point is a square or an octagon, which can face
    // either way.
    if directions.is_empty() {
        directions.push((1, 0));
    }
    let oblique = directions.iter().any(|&(x, y)| x != 0 && y != 0);
    let (first, last) = (vertices[0], vertices[vertices.len() - 1]);
    let (head, tail) = (directions[0], directions[directions.len() - 1]);
    let collapsed = || Error::CollapsedPath { place: place() };

    // The edges right and left of the centreline, each from its start.
    let rail = |side: i128| -> Result<Vec<Vector>, Error> {
        let offset = |d| across(side * half, d);
        let mut rail = vec![add(add(first, along(-begin, head)), offset(head))];
        let mut from = rail[0];
        // Along an oblique outline no edge of a segment may run back.
        let forward = |from, to, d| {
            if oblique && dot(sub(to, from), d) < 0 {
                Err(collapsed())
            } else {
                Ok(())
            }
        };
        for (i, pair) in directions.windows(2).enumerate() {
            let (a, b, at) = (pair[0], pair[1], vertices[i + 1]);
            let (m, n) = (offset(a), offset(b));
            // More than 120 degrees: the cosine is below -1/2.
            let acute = dot(a, b) < 0
                && square(2 * dot(a, b).unsigned_abs())
                    > wide(dot(a, a).unsigned_abs(), dot(b, b).unsigned_abs());
            let outer = cross(a, b).signum() == -side;
            let (ends, starts) = if acute && outer {
                (add(at, m), add(at, n))
            } else {
                let corner = add(at, mitre(a, m, b, n, half).ok_or_else(collapsed)?);
                (corner, corner)
            };
            forward(from, ends, a)?;
            rail.push(ends);
            if starts != ends {
                rail.push(starts);
            }
            from = starts;
        }
        let finish = add(add(last, along(end, tail)), offset(tail));
        forward(from, finish, tail)?;
        rail.push(finish);
        Ok(rail)
    };
    let (mut outline, left) = (rail(-1)?, rail(1)?);
    if pathtype == 1 {
        // The two further corners of a round end at `at`, facing `d`,
        // from the right of `d` to its left.
        let cap = |at, d| {
            let tip = add(at, along(half, d));
            [-end, end].map(|side| add(tip, across(side, d)))
        };
        outline.extend(cap(last, tail));
        outline.extend(left.into_iter().rev());
        outline.extend(cap(first, (-head.0, -head.1)));
    } else {
        outline.extend(left.into_iter().rev());
    }

    let mut outline = outline
        .into_iter()
        .map(|(x, y)| match (i64::try_from(x), i64::try_from(y)) {
            (Ok(x), Ok(y)) => Ok(Point::new(x, y)),
            _ => Err(Error::CoordinateOutOfRange {
                place: place(),
                value: x.abs().max(y.abs()),
            }),
        })
        .collect::<Result<Vec<_>, _>>()?;
    // A leg no longer than the half width has an offset edge that runs
    // back along the flush end.
    drop_straight_vertices(&mut outline);
    validate_region(&outline, &[]).map_err(|source| Error::InvalidPolygon {
        place: place(),
        source,
    })?;
    let (start, _) = outline
        .iter()
        .enumerate()
        .min_by_key(|(_, p)| (p.x, p.y))
        .expect("a validated outline");
    outline.rotate_left(start);
    Ok(outline)
}
