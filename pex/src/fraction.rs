//! The exact rational of the integer geometry: the height of an edge on the
//! boundary of a vertical slab. The merge, the landing test and the mesh of
//! the capacitance all order heights here, and none rounds one except
//! through [`Fraction::to_f64`].

use std::cmp::Ordering;

use crate::resistance::Segment;

/// An exact rational height, `num / den` with `den > 0`. A coordinate is
/// bounded by `2^40`, so the height of a segment at an integer `x` has a
/// numerator below `2^83` and a denominator of at most `2^41`, and at a
/// half-integer `x` twice both: the product of a numerator and a denominator
/// that orders two of them is below `2^126` and fits an `i128`. Differences
/// and projections can have larger terms. Ordering compares their full
/// cross-products so equality and order depend only on the value.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Fraction {
    pub(crate) num: i128,
    pub(crate) den: i128,
}

impl Fraction {
    /// The rational `num / den`, whose denominator `den` is positive.
    pub(crate) fn new(num: i128, den: i128) -> Self {
        debug_assert!(den > 0);
        Self { num, den }
    }

    /// The integer `x`.
    pub(crate) fn of(x: i64) -> Self {
        Self::new(i128::from(x), 1)
    }

    /// The height of `segment` at the integer `x`, which lies between its
    /// endpoints.
    pub(crate) fn at(segment: Segment, x: i64) -> Self {
        let dx = i128::from(segment.b.x - segment.a.x);
        let dy = i128::from(segment.b.y - segment.a.y);
        let num = i128::from(segment.a.y) * dx + dy * i128::from(x - segment.a.x);
        if dx > 0 {
            Self::new(num, dx)
        } else {
            Self::new(-num, -dx)
        }
    }

    /// The height of `segment` at `twice_x / 2`, which lies between its
    /// endpoints: twice the terms of [`Fraction::at`] at an integer, so for
    /// the merge alone, which only orders its heights. An integer `x` goes
    /// through [`Fraction::at`], which keeps the headroom of the `i128` for
    /// the differences the capacitance takes of two heights.
    pub(crate) fn at_half(segment: Segment, twice_x: i128) -> Self {
        let dx = i128::from(segment.b.x - segment.a.x);
        let dy = i128::from(segment.b.y - segment.a.y);
        let num = 2 * i128::from(segment.a.y) * dx + dy * (twice_x - 2 * i128::from(segment.a.x));
        if dx > 0 {
            Self::new(num, 2 * dx)
        } else {
            Self::new(-num, -2 * dx)
        }
    }

    /// Half the integer `twice`.
    pub(crate) fn half(twice: i64) -> Self {
        Self::new(i128::from(twice), 2)
    }

    /// `self - other`. The denominator product, numerator cross-products,
    /// and their difference must fit in `i128`.
    pub(crate) fn minus(self, other: Self) -> Self {
        Self::new(
            self.num * other.den - other.num * self.den,
            self.den * other.den,
        )
    }

    /// The height as `f64`, rounded.
    pub(crate) fn to_f64(self) -> f64 {
        self.num as f64 / self.den as f64
    }
}

impl Ord for Fraction {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.den == other.den || self.num.is_negative() != other.num.is_negative() {
            return self.num.cmp(&other.num);
        }

        // Each denominator is positive. Compare the 256-bit magnitudes
        // high word first, reversing the result when both values are negative.
        let magnitude = |num: i128, den: i128| {
            let (low, high) = num.unsigned_abs().carrying_mul(den as u128, 0);
            (high, low)
        };
        let order = magnitude(self.num, other.den).cmp(&magnitude(other.num, self.den));
        if self.num.is_negative() {
            order.reverse()
        } else {
            order
        }
    }
}

impl PartialOrd for Fraction {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Fraction {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Fraction {}

#[cfg(test)]
mod tests {
    use std::cmp::Ordering;

    use super::*;
    use crate::resistance::{Point, COORDINATE_LIMIT};

    fn segment(a: (i64, i64), b: (i64, i64)) -> Segment {
        Segment {
            a: Point::new(a.0, a.1),
            b: Point::new(b.0, b.1),
        }
    }

    #[test]
    fn heights_are_equal_and_ordered_by_value_whatever_their_terms() {
        let (half, same) = (Fraction::new(1, 2), Fraction::new(2, 4));
        assert_eq!(half, same);
        assert_eq!(half.cmp(&same), Ordering::Equal);
        let low = Fraction::of(-1);
        assert!(low < half && half < Fraction::new(2, 3));
        assert_eq!(low.max(half), half);
        assert_eq!(low.min(half), low);
    }

    #[test]
    fn a_segment_has_one_height_whichever_way_it_is_drawn() {
        let (east, west) = (segment((0, 0), (4, 2)), segment((4, 2), (0, 0)));
        assert_eq!(Fraction::at(east, 1), Fraction::new(1, 2));
        assert_eq!(Fraction::at(west, 1), Fraction::at(east, 1));
        assert_eq!(Fraction::at(east, 4), Fraction::of(2));
        assert_eq!(Fraction::at(west, 0), Fraction::of(0));
    }

    #[test]
    fn an_integer_x_keeps_the_terms_that_a_half_integer_doubles() {
        let edge = segment((0, 0), (4, 2));
        let at = Fraction::at(edge, 1);
        let at_half = Fraction::at_half(edge, 2);
        assert_eq!((at.num, at.den), (2, 4));
        assert_eq!((at_half.num, at_half.den), (2 * at.num, 2 * at.den));
        assert_eq!(at_half, Fraction::new(1, 2));
        assert_eq!(Fraction::at_half(edge, 3), Fraction::new(3, 4));
        assert_eq!(Fraction::half(5), Fraction::new(5, 2));
    }

    #[test]
    fn a_difference_is_exact_and_converts_to_its_value() {
        let (half, third) = (Fraction::new(1, 2), Fraction::new(1, 3));
        assert_eq!(half.minus(third), Fraction::new(1, 6));
        assert_eq!(third.minus(half), Fraction::new(-1, 6));
        assert_eq!(half.to_f64(), 0.5);
        assert_eq!(third.minus(half).to_f64(), -1.0 / 6.0);
    }

    #[test]
    fn heights_at_the_coordinate_limit_order_exactly() {
        let limit = COORDINATE_LIMIT;
        let twice_x = 2 * i128::from(limit) - 2;
        let rising = segment((-limit, -limit), (limit, limit));
        let falling = segment((-limit, limit), (limit, -limit));
        assert!(Fraction::at(falling, limit - 1) < Fraction::at(rising, limit - 1));
        assert!(Fraction::at_half(falling, twice_x) < Fraction::at_half(rising, twice_x));
    }

    #[test]
    fn a_height_difference_orders_exactly_at_the_coordinate_limit() {
        let limit = COORDINATE_LIMIT;
        let height = |y| Fraction::at(segment((-limit, y), (limit, y)), 0);
        let gap = height(32).minus(height(0));

        assert!(gap > height(0));
        assert_ne!(gap, height(0));
        assert!(gap > height(1));
        assert_eq!(gap, height(32));
    }

    #[test]
    fn wide_cross_products_preserve_unit_differences_and_signed_equality() {
        let n = i128::MAX;
        // These cross-products differ by one. Negating both values reverses the order.
        assert!(Fraction::new(n, n - 1) < Fraction::new(n - 1, n - 2));
        assert!(Fraction::new(-n, n - 1) > Fraction::new(1 - n, n - 2));
        assert_eq!(
            Fraction::new(i128::MIN, 1 << 126),
            Fraction::new(i128::MIN / 2, 1 << 125)
        );
    }
}
