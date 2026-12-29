//! Point lists, repetitions and trapezoid outlines in integer database units.

use super::encoding::{directed, Cursor};
use super::{Error, Result, POINT_LIMIT, REPETITION_LIMIT};
use crate::resistance::COORDINATE_LIMIT;

pub(super) type Point = (i64, i64);

pub(super) fn coord(n: i128, offset: usize) -> Result<i64> {
    if n.abs() > i128::from(COORDINATE_LIMIT) {
        Err(Error::Limit {
            offset,
            what: "coordinate magnitude",
            limit: COORDINATE_LIMIT as u64,
        })
    } else {
        Ok(n as i64)
    }
}

pub(super) fn add(a: Point, b: Point, offset: usize) -> Result<Point> {
    Ok((
        coord(i128::from(a.0) + i128::from(b.0), offset)?,
        coord(i128::from(a.1) + i128::from(b.1), offset)?,
    ))
}

pub(super) fn point_list(c: &mut Cursor, polygon: bool) -> Result<Vec<Point>> {
    let offset = c.offset();
    let kind = c.uint()?;
    let n = c.size()?;
    if n > POINT_LIMIT {
        return Err(Error::Limit {
            offset,
            what: "points in a list",
            limit: POINT_LIMIT as u64,
        });
    }
    if kind > 5 || n == 0 || (polygon && kind <= 1 && !n.is_multiple_of(2)) {
        return Err(Error::Invalid {
            offset,
            what: "polygon or path point list",
        });
    }
    let mut points = vec![(0, 0)];
    let mut at = (0, 0);
    let mut previous = (0, 0);
    for i in 0..n {
        let step = match kind {
            0 | 1 if (i + kind as usize).is_multiple_of(2) => (c.sint()?, 0),
            0 | 1 => (0, c.sint()?),
            2 | 3 => directed(c.uint()?, kind as u32),
            4 => c.gdelta()?,
            _ => {
                previous = add(previous, c.gdelta()?, offset)?;
                previous
            }
        };
        at = add(at, step, offset)?;
        points.push(at);
    }
    if polygon {
        if kind <= 1 {
            points.push(if kind == 0 { (0, at.1) } else { (at.0, 0) });
        }
        points.push((0, 0));
    }
    Ok(points)
}

fn count(c: &mut Cursor) -> Result<usize> {
    let offset = c.offset();
    let n = c.size()?;
    if n > REPETITION_LIMIT - 2 {
        return Err(Error::Limit {
            offset,
            what: "repetition members",
            limit: REPETITION_LIMIT as u64,
        });
    }
    Ok(n + 2)
}

/// Member locations relative to the element's position, including the first.
pub(super) fn repetition(c: &mut Cursor, kind: u64) -> Result<Vec<Point>> {
    let offset = c.offset();
    let dim = |c: &mut Cursor| coord(i128::from(c.uint()?), offset);
    match kind {
        1 | 2 | 3 | 8 | 9 => {
            let columns = count(c)?;
            let rows = if matches!(kind, 1 | 8) { count(c)? } else { 1 };
            if columns > REPETITION_LIMIT / rows {
                return Err(Error::Limit {
                    offset,
                    what: "repetition members",
                    limit: REPETITION_LIMIT as u64,
                });
            }
            let u = match kind {
                1 | 2 => (dim(c)?, 0),
                3 => (0, dim(c)?),
                _ => c.gdelta()?,
            };
            let v = match kind {
                1 => (0, dim(c)?),
                8 => c.gdelta()?,
                _ => (0, 0),
            };
            let mut offsets = Vec::with_capacity(columns * rows);
            for row in 0..rows as i128 {
                for col in 0..columns as i128 {
                    offsets.push((
                        coord(col * i128::from(u.0) + row * i128::from(v.0), offset)?,
                        coord(col * i128::from(u.1) + row * i128::from(v.1), offset)?,
                    ));
                }
            }
            Ok(offsets)
        }
        4..=7 | 10 | 11 => {
            let n = count(c)?;
            let grid = if matches!(kind, 5 | 7 | 11) {
                i128::from(c.uint()?)
            } else {
                1
            };
            let mut points = vec![(0, 0)];
            let mut at = (0, 0);
            for _ in 1..n {
                let (dx, dy) = match kind {
                    4 | 5 => (dim(c)?, 0),
                    6 | 7 => (0, dim(c)?),
                    _ => c.gdelta()?,
                };
                let delta = (
                    coord(grid * i128::from(dx), offset)?,
                    coord(grid * i128::from(dy), offset)?,
                );
                at = add(at, delta, offset)?;
                points.push(at);
            }
            Ok(points)
        }
        _ => Err(Error::Invalid {
            offset,
            what: "unknown repetition type",
        }),
    }
}

/// `1 - √((4 - π) / 2)`: the half length of an axis-aligned side, over
/// the radius, of the octagon with the area of the disk.
const CIRCLE_SIDE: f64 = 0.344_863_622_437_966_4;

/// The closed counter-clockwise octagon of a circle of positive radius
/// about the origin, as the [`pex::oasis`](super) module docs define it.
pub(super) fn circle(r: i64) -> Vec<Point> {
    let a = (r as f64 * CIRCLE_SIDE).round() as i64;
    let mut points = vec![
        (r, -a),
        (r, a),
        (a, r),
        (-a, r),
        (-r, a),
        (-r, -a),
        (-a, -r),
        (a, -r),
    ];
    // A side of length zero, at small radii, is one vertex.
    points.dedup();
    points.push(points[0]);
    points
}

/// Positive deltas tilt both nonparallel sides toward larger x at the
/// top (horizontal trapezoid), or larger y at the left (vertical).
pub(super) fn trapezoid(
    vertical: bool,
    w: i64,
    h: i64,
    a: i64,
    b: i64,
    offset: usize,
) -> Result<Vec<Point>> {
    let (extent, span) = if vertical { (h, w) } else { (w, h) };
    let (lo0, lo1) = ((-a).max(0), a.max(0));
    let (hi0, hi1) = (extent - b.max(0), extent - (-b).max(0));
    if lo0 > hi0 || lo1 > hi1 {
        return Err(Error::Invalid {
            offset,
            what: "crossed trapezoid edges",
        });
    }
    let mut pts = vec![(lo0, 0), (hi0, 0), (hi1, span), (lo1, span)];
    if vertical {
        for (along, across) in &mut pts {
            (*along, *across) = (span - *across, *along);
        }
    }
    pts.dedup();
    if pts.last() != pts.first() {
        pts.push(pts[0]);
    }
    Ok(pts)
}

/// SEMI P39 CTRAPEZOID types 0–7 and 8–15 use the same eight pairs
/// of slopes, along x and y respectively. Types 16–23 are triangles.
pub(super) fn compact_trapezoid(kind: u64, w: i64, h: i64, offset: usize) -> Result<Vec<Point>> {
    match kind {
        0..=15 => {
            let vertical = kind >= 8;
            let d = if vertical { w } else { h };
            let (a, b) = match kind % 8 {
                0 => (0, -d),
                1 => (0, d),
                2 => (d, 0),
                3 => (-d, 0),
                4 => (d, -d),
                5 => (-d, d),
                6 => (d, d),
                _ => (-d, -d),
            };
            if vertical {
                trapezoid(true, w, h, -a, -b, offset)
            } else {
                trapezoid(false, w, h, a, b, offset)
            }
        }
        16..=19 => {
            let (a, b) = match kind {
                16 => (0, -w),
                17 => (0, w),
                18 => (w, 0),
                _ => (-w, 0),
            };
            trapezoid(false, w, h, a, b, offset)
        }
        20 => trapezoid(false, w, h, h, -h, offset),
        21 => trapezoid(false, w, h, -h, h, offset),
        22 => trapezoid(true, w, h, -w, w, offset),
        23 => trapezoid(true, w, h, w, -w, offset),
        24 | 25 => trapezoid(false, w, h, 0, 0, offset),
        _ => Err(Error::Invalid {
            offset,
            what: "unknown CTRAPEZOID type",
        }),
    }
}
