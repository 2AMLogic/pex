//! Whether a via footprint or a pin patch meets a merged region in
//! positive area. Private to [`pex::layout`](super).
//!
//! The region is cut into its vertical slabs and each band of a slab is a
//! convex trapezoid. The patch and a trapezoid overlap in positive area
//! exactly when no axis separates them: the two axes of the drawing and
//! the normals of the two slanted edges, the vertical sides of a band
//! having the normals of the drawing. On each axis the projections of the
//! two convex figures must overlap with positive length, so touching
//! along an edge or at a point does not count. Every comparison is exact.
//! A gap is a rational of the integer geometry, and for a cut it is set
//! against the half-width of its footprint by the product
//! [`footprint_reaches`] takes exactly, as the landing of a cut on a cell
//! of the resistance mesh is.

use std::collections::BTreeSet;

use crate::resistance::{footprint_reaches, Point, Segment};

/// An exact rational, `num / den` with `den > 0`.
#[derive(Debug, Clone, Copy)]
struct Fraction {
    num: i128,
    den: i128,
}

impl Fraction {
    fn new(num: i128, den: i128) -> Self {
        debug_assert!(den > 0);
        Self { num, den }
    }

    fn of(x: i64) -> Self {
        Self::new(i128::from(x), 1)
    }

    /// Height of `segment` at the integer `x`, which lies between its
    /// endpoints: a numerator below `2^83` over a denominator below
    /// `2^41`, so two of them compare exactly.
    fn at(segment: Segment, x: i64) -> Self {
        let dx = i128::from(segment.b.x - segment.a.x);
        let dy = i128::from(segment.b.y - segment.a.y);
        let num = i128::from(segment.a.y) * dx + dy * i128::from(x - segment.a.x);
        if dx > 0 {
            Self::new(num, dx)
        } else {
            Self::new(-num, -dx)
        }
    }

    /// `n . (x, height)`, for an integer axis `n` and an integer `x`.
    fn dot(n: (i128, i128), x: &Self, height: &Self) -> Self {
        Self::new(
            n.0 * x.num * height.den + n.1 * height.num * x.den,
            x.den * height.den,
        )
    }

    fn minus(self, other: Self) -> Self {
        Self::new(
            self.num * other.den - other.num * self.den,
            self.den * other.den,
        )
    }

    /// The smaller of two heights.
    fn lower(self, other: Self) -> Self {
        if self.num * other.den <= other.num * self.den {
            self
        } else {
            other
        }
    }

    /// The larger of two heights.
    fn higher(self, other: Self) -> Self {
        if self.num * other.den >= other.num * self.den {
            self
        } else {
            other
        }
    }

    /// The larger of two projections that share a denominator, as the two
    /// ends of one edge on an axis do.
    fn farther(self, other: Self) -> Self {
        debug_assert_eq!(self.den, other.den);
        if self.num >= other.num {
            self
        } else {
            other
        }
    }

    /// The smaller of two projections that share a denominator.
    fn nearer(self, other: Self) -> Self {
        debug_assert_eq!(self.den, other.den);
        if self.num <= other.num {
            self
        } else {
            other
        }
    }
}

/// An axis-aligned patch of the layout.
pub(crate) enum Patch {
    /// A rectangle of integer vertices: the patch of a pin.
    Rect { min: Point, max: Point },
    /// A square of side `width_um` micrometres about `centre`, on a
    /// database unit of `dbu_um` micrometres: the footprint of a via cut.
    Cut {
        centre: Point,
        width_um: f64,
        dbu_um: f64,
    },
}

impl Patch {
    /// The centre of the patch, by axis.
    fn centre(&self) -> [Fraction; 2] {
        match *self {
            Self::Rect { min, max } => [
                Fraction::new(i128::from(min.x + max.x), 2),
                Fraction::new(i128::from(min.y + max.y), 2),
            ],
            Self::Cut { centre, .. } => [Fraction::of(centre.x), Fraction::of(centre.y)],
        }
    }

    /// Whether the gap `gap` along the axis `n` is shorter than the
    /// half-extent of the patch along that axis. A gap that is not
    /// positive is: the patch reaches past the line the gap measures to.
    fn reaches(&self, gap: Fraction, n: (i128, i128)) -> bool {
        match *self {
            Self::Rect { min, max } => {
                let extent =
                    i128::from(max.x - min.x) * n.0.abs() + i128::from(max.y - min.y) * n.1.abs();
                2 * gap.num < extent * gap.den
            }
            Self::Cut {
                width_um, dbu_um, ..
            } => footprint_reaches(gap.num, gap.den * (n.0.abs() + n.1.abs()), dbu_um, width_um),
        }
    }

    /// Whether the axis `n` separates the patch, projected on `centre`,
    /// from the band it projects on `low..high`: unless the patch reaches
    /// past both ends of the band by a positive length, they do not
    /// overlap on that axis.
    fn separates(&self, n: (i128, i128), low: Fraction, high: Fraction, centre: Fraction) -> bool {
        !self.reaches(centre.minus(high), n) || !self.reaches(low.minus(centre), n)
    }

    /// Whether the patch and the validated region meet in positive area;
    /// touching along an edge or at a point does not.
    pub(crate) fn overlaps(&self, outline: &[Segment], holes: &[Vec<Segment>]) -> bool {
        let xs: Vec<i64> = outline
            .iter()
            .chain(holes.iter().flatten())
            .flat_map(|s| [s.a.x, s.b.x])
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        for slab in xs.windows(2) {
            let (x0, x1) = (slab[0], slab[1]);
            // A slab holds no vertex, so the rings cross a vertical line
            // inside it an even number of times, and the crossings pair
            // from the bottom into the bands of metal.
            let mut crossing: Vec<(Fraction, Fraction, Segment)> = outline
                .iter()
                .chain(holes.iter().flatten())
                .filter(|s| s.a.x != s.b.x && s.a.x.min(s.b.x) <= x0 && x1 <= s.a.x.max(s.b.x))
                .map(|s| (Fraction::at(*s, x0), Fraction::at(*s, x1), *s))
                .collect();
            crossing.sort_by(|a, b| {
                (a.0.num * b.0.den)
                    .cmp(&(b.0.num * a.0.den))
                    .then_with(|| (a.1.num * b.1.den).cmp(&(b.1.num * a.1.den)))
            });
            let (pairs, rest) = crossing.as_chunks::<2>();
            debug_assert!(
                rest.is_empty(),
                "edges cross a slab an even number of times"
            );
            for pair in pairs {
                if self.band(x0, x1, pair[0].2, pair[1].2) {
                    return true;
                }
            }
        }
        false
    }

    /// Whether the patch meets the band of the slab `x0..x1` between the
    /// edges `lower` and `upper` in positive area.
    fn band(&self, x0: i64, x1: i64, lower: Segment, upper: Segment) -> bool {
        let (a, b) = (Fraction::of(x0), Fraction::of(x1));
        let (l0, l1, u0, u1) = (
            Fraction::at(lower, x0),
            Fraction::at(lower, x1),
            Fraction::at(upper, x0),
            Fraction::at(upper, x1),
        );
        let centre = self.centre();
        let separates = |n: (i128, i128), low, high| {
            self.separates(n, low, high, Fraction::dot(n, &centre[0], &centre[1]))
        };
        // The slab bounds the band on x, its corners bound it on y, and
        // along the upward normal of either edge, the line of that edge
        // bounds it on one side and the far ends of the other edge on the
        // other: a line projects on its own normal to one point.
        if separates((1, 0), a, b)
            || separates(
                (0, 1),
                l0.lower(l1).lower(u0.lower(u1)),
                l0.higher(l1).higher(u0.higher(u1)),
            )
        {
            return false;
        }
        let (n, m) = (upward(lower), upward(upper));
        let (lower_line, upper_line) = (Fraction::dot(n, &a, &l0), Fraction::dot(m, &a, &u0));
        let far_above_lower = Fraction::dot(n, &a, &u0).farther(Fraction::dot(n, &b, &u1));
        let far_below_upper = Fraction::dot(m, &a, &l0).nearer(Fraction::dot(m, &b, &l1));
        !(separates(n, lower_line, far_above_lower) || separates(m, far_below_upper, upper_line))
    }
}

/// The normal of `segment` that points up from it, in the units of the
/// segment: `(-dy, dx)` for an edge drawn eastward, the other way for one
/// drawn westward.
fn upward(segment: Segment) -> (i128, i128) {
    let sign = i128::from((segment.b.x - segment.a.x).signum());
    (
        -i128::from(segment.b.y - segment.a.y) * sign,
        i128::from(segment.b.x - segment.a.x) * sign,
    )
}
