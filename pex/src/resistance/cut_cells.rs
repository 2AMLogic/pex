//! Finite-volume assembly for polygons with edges of any slope.

use std::cell::Cell;
use std::cmp::{Ord, Ordering, PartialEq, PartialOrd};
use std::ops::{Add, Div, Mul, Sub};

use super::{
    divisions, Conductor, Contact, Error, Mesh, MeshControl, Point, PortCell, Segment,
    TerminalShape, EAST, MAX_CELLS, NORTH, SOUTH, WEST,
};

#[derive(Debug, Clone, Copy)]
pub(super) struct Interval {
    pub(super) lo: i64,
    pub(super) hi: i64,
    pub(super) parts: usize,
}

/// Every input coordinate is a base grid line, even when it lies outside metal.
fn grid_axes(
    conductor: &Conductor,
    mesh: &MeshControl,
    split: usize,
) -> Result<[Vec<Interval>; 2], Error> {
    let mut xs = std::collections::BTreeSet::new();
    let mut ys = std::collections::BTreeSet::new();
    for p in &conductor.outline {
        xs.insert(p.x);
        ys.insert(p.y);
    }
    for hole in &conductor.holes {
        for p in hole {
            xs.insert(p.x);
            ys.insert(p.y);
        }
    }
    for region in &mesh.regions {
        xs.insert(region.min.x);
        xs.insert(region.max.x);
        ys.insert(region.min.y);
        ys.insert(region.max.y);
    }
    for terminal in &conductor.terminals {
        match terminal.shape {
            TerminalShape::Edge { start, end } => {
                xs.insert(start.x);
                ys.insert(start.y);
                xs.insert(end.x);
                ys.insert(end.y);
            }
            TerminalShape::Rect { min, max } => {
                xs.insert(min.x);
                xs.insert(max.x);
                ys.insert(min.y);
                ys.insert(max.y);
            }
        }
    }
    let (xs, ys): (Vec<i64>, Vec<i64>) = (xs.into_iter().collect(), ys.into_iter().collect());
    let mut div_x: Vec<usize> = xs
        .windows(2)
        .map(|w| divisions(w[1] - w[0], mesh.max_cell))
        .collect();
    let mut div_y: Vec<usize> = ys
        .windows(2)
        .map(|w| divisions(w[1] - w[0], mesh.max_cell))
        .collect();
    for region in &mesh.regions {
        for i in base_intervals(&xs, region.min.x, region.max.x) {
            div_x[i] = div_x[i].max(divisions(xs[i + 1] - xs[i], region.max_cell));
        }
        for j in base_intervals(&ys, region.min.y, region.max.y) {
            div_y[j] = div_y[j].max(divisions(ys[j + 1] - ys[j], region.max_cell));
        }
    }
    // A finer mesh of the same control: every interval in `split` as many.
    for div in div_x.iter_mut().chain(&mut div_y) {
        *div = div.saturating_mul(split).min(MAX_CELLS);
    }
    let cells = div_x
        .iter()
        .sum::<usize>()
        .saturating_mul(div_y.iter().sum());
    if cells > MAX_CELLS {
        return Err(Error::MeshTooLarge(cells));
    }
    let axis = |lines: Vec<i64>, div: Vec<usize>| {
        lines
            .windows(2)
            .zip(div)
            .map(|(w, parts)| Interval {
                lo: w[0],
                hi: w[1],
                parts,
            })
            .collect()
    };
    Ok([axis(xs, div_x), axis(ys, div_y)])
}

fn base_intervals(lines: &[i64], lo: i64, hi: i64) -> std::ops::Range<usize> {
    lines.partition_point(|l| *l < lo)..lines.partition_point(|l| *l < hi)
}

/// Refined interval with both endpoints expressed over the same denominator.
#[derive(Clone, Copy)]
struct Step {
    lo: i128,
    width: i128,
    den: i128,
}

impl Interval {
    fn steps(&self) -> impl Iterator<Item = Step> + '_ {
        let first = self.first();
        (0..self.parts).map(move |k| Step {
            lo: first.lo + first.width * k as i128,
            ..first
        })
    }

    /// The first of the equal steps, which gives the width and denominator
    /// of all of them.
    fn first(&self) -> Step {
        let den = self.parts as i128;
        Step {
            lo: i128::from(self.lo) * den,
            width: i128::from(self.hi - self.lo),
            den,
        }
    }

    /// The whole interval as one step.
    fn whole(&self) -> Step {
        Step {
            lo: i128::from(self.lo),
            width: i128::from(self.hi - self.lo),
            den: 1,
        }
    }
}

/// Exact rational `num / den` with `den > 0`, in lowest terms.
///
/// A boundary meets the grid lines of its column at a rational height and
/// clipping a band to a cell row cuts its edges at rational points. Keeping
/// both exact makes every comparison in the assembly exact, whatever the
/// slope: a vertex on a face, a band that just fills a row and the openings
/// on the two sides of a face are all decided without rounding. For
/// horizontal, vertical and 45 degree edges every value is an integer, and
/// the arithmetic on integers is the plain `i128` one.
///
/// Otherwise the arithmetic divides common factors out before multiplying,
/// which keeps every product as small as the reduced result, and checks the
/// `i128` range: a value that does not fit notes an overflow for
/// [`build_mesh`] to report, never a rounded or wrapped geometry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Rational {
    num: i128,
    den: i128,
}

impl Rational {
    const ZERO: Self = Self { num: 0, den: 1 };

    const fn integer(num: i128) -> Self {
        Self { num, den: 1 }
    }

    /// `num / den`, reduced to lowest terms with a positive denominator.
    /// A zero `den` is the sign of an overflowed product, already noted.
    fn new(num: i128, den: i128) -> Self {
        debug_assert!(den != 0 || overflowed(), "zero denominator");
        if den == 1 {
            return Self { num, den };
        }
        if den == 0 {
            return Self::ZERO;
        }
        let negative = (num < 0) != (den < 0);
        let (num, den) = (num.unsigned_abs(), den.unsigned_abs());
        let common = gcd(num, den);
        let num = (num / common) as i128;
        Self {
            num: if negative { -num } else { num },
            den: (den / common) as i128,
        }
    }

    fn to_f64(self) -> f64 {
        if self.den == 1 {
            float(self.num)
        } else {
            float(self.num) / float(self.den)
        }
    }
}

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

thread_local! {
    /// Set when the exact geometry of an edge exceeds `i128`. An edge whose
    /// direction has two large coprime components meets a fine grid at
    /// fractions with numerators of the order of the cell size times both.
    /// One assembly, [`build_mesh`], reads it and reports the error.
    static OVERFLOWED: Cell<bool> = const { Cell::new(false) };
}

fn overflowed() -> bool {
    OVERFLOWED.with(|flag| flag.get())
}

fn note_overflow() -> i128 {
    OVERFLOWED.with(|flag| flag.set(true));
    0
}

/// The exact result, or zero once it does not fit in `i128`.
fn product(a: i128, b: i128) -> i128 {
    a.checked_mul(b).unwrap_or_else(note_overflow)
}

/// The exact result, or zero once it does not fit in `i128`.
fn total(a: i128, b: i128) -> i128 {
    a.checked_add(b).unwrap_or_else(note_overflow)
}

/// The exact result, or zero once it does not fit in `i128`.
fn difference(a: i128, b: i128) -> i128 {
    a.checked_sub(b).unwrap_or_else(note_overflow)
}

/// Greatest common divisor of the magnitudes of `a` and `b`, at least 1.
fn common(a: i128, b: i128) -> i128 {
    gcd(a.unsigned_abs(), b.unsigned_abs()).max(1) as i128
}

impl Add for Rational {
    type Output = Self;

    /// Over the least common denominator, which keeps each product as small
    /// as the reduced sum allows.
    fn add(self, rhs: Self) -> Self {
        if self.den == 1 && rhs.den == 1 {
            return Self::integer(self.num + rhs.num);
        }
        let shared = common(self.den, rhs.den);
        let (own, other) = (self.den / shared, rhs.den / shared);
        Self::new(
            total(product(self.num, other), product(rhs.num, own)),
            product(self.den, other),
        )
    }
}

impl Sub for Rational {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        if self.den == 1 && rhs.den == 1 {
            return Self::integer(self.num - rhs.num);
        }
        let shared = common(self.den, rhs.den);
        let (own, other) = (self.den / shared, rhs.den / shared);
        Self::new(
            difference(product(self.num, other), product(rhs.num, own)),
            product(self.den, other),
        )
    }
}

impl Mul for Rational {
    type Output = Self;

    /// Factors shared across the fraction line are divided out first, so
    /// the products are those of the reduced result.
    fn mul(self, rhs: Self) -> Self {
        if self.den == 1 && rhs.den == 1 {
            return Self::integer(self.num * rhs.num);
        }
        let (num, own_den) = (common(self.num, rhs.den), common(rhs.num, self.den));
        Self::new(
            product(self.num / num, rhs.num / own_den),
            product(self.den / own_den, rhs.den / num),
        )
    }
}

impl Div for Rational {
    type Output = Self;

    /// `rhs` is nonzero: a clipped edge crosses the row strictly. Factors
    /// shared on either side of the fraction line are divided out first.
    fn div(self, rhs: Self) -> Self {
        let (num, den) = (common(self.num, rhs.num), common(self.den, rhs.den));
        Self::new(
            product(self.num / num, rhs.den / den),
            product(self.den / den, rhs.num / num),
        )
    }
}

impl PartialOrd for Rational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Rational {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.den == other.den {
            return self.num.cmp(&other.num);
        }
        product(self.num, other.den).cmp(&product(other.num, self.den))
    }
}

impl PartialEq<i128> for Rational {
    fn eq(&self, other: &i128) -> bool {
        self.den == 1 && self.num == *other
    }
}

impl PartialOrd<i128> for Rational {
    fn partial_cmp(&self, other: &i128) -> Option<Ordering> {
        self.partial_cmp(&Self::integer(*other))
    }
}

/// A point of a clipped control volume, in scaled cell units.
type Vertex = [Rational; 2];

/// Both axes in units of 1/(x.den * y.den). A boundary of any slope meets a
/// grid line at a rational height in these units, kept exact, so a vertex
/// on a face has exactly zero opening, even on a fractional mesh.
struct GridCell {
    origin: [i128; 2],
    size: [i128; 2],
    scale: i128,
    /// Column and row of the cell in the refined grid.
    index: [u32; 2],
}

/// Height after a horizontal displacement of `run` from `y` along a
/// nonvertical edge. Slopes 0 and ±1 stay integral in any grid scale.
fn height(y: i128, run: i128, dx: i128, dy: i128) -> Rational {
    if dy == 0 {
        Rational::integer(y)
    } else if dy == dx {
        Rational::integer(y + run)
    } else if dy == -dx {
        Rational::integer(y - run)
    } else {
        Rational::new(total(product(y, dx), product(dy, run)), dx)
    }
}

/// Twice the height of `s` at the slab midpoint `x / 2`. Doubling both
/// coordinates keeps the sort key integral for slopes 0 and ±1.
fn twice_midpoint_height(s: Segment, x: i128) -> Rational {
    let (dx, dy) = s.direction();
    height(2 * i128::from(s.a.y), x - 2 * i128::from(s.a.x), dx, dy)
}

/// Heights of the two boundaries of a band at the left and right column
/// edges of a cell, in cell units.
#[derive(Clone, Copy)]
struct Heights {
    bl: Rational,
    br: Rational,
    tl: Rational,
    tr: Rational,
}

impl Heights {
    /// Whether the whole band lies at or below `y`.
    fn under(&self, y: i128) -> bool {
        self.tl.max(self.tr) <= y
    }

    /// Whether the whole band lies at or above `y`.
    fn over(&self, y: i128) -> bool {
        self.bl.min(self.br) >= y
    }

    /// Whether the band covers the whole cell row `0..h`.
    fn fills(&self, h: i128) -> bool {
        self.bl.max(self.br) <= 0 && self.tl.min(self.tr) >= h
    }

    /// Whether the band and the cell row `0..h` are disjoint.
    fn misses(&self, h: i128) -> bool {
        self.under(0) || self.over(h)
    }
}

impl GridCell {
    fn new(x: Step, y: Step) -> Self {
        Self {
            origin: [x.lo * y.den, y.lo * x.den],
            size: [x.width * y.den, y.width * x.den],
            scale: x.den * y.den,
            index: [0, 0],
        }
    }

    /// The same cell, placed at the grid cell `index`.
    fn at(mut self, index: [u32; 2]) -> Self {
        self.index = index;
        self
    }

    /// The next cell east, in the same row and slab.
    fn east(&self) -> Self {
        Self {
            origin: [self.origin[0] + self.size[0], self.origin[1]],
            size: self.size,
            scale: self.scale,
            index: [self.index[0] + 1, self.index[1]],
        }
    }

    fn local(&self, p: Point) -> [i128; 2] {
        [
            i128::from(p.x) * self.scale - self.origin[0],
            i128::from(p.y) * self.scale - self.origin[1],
        ]
    }

    /// Heights of a nonvertical boundary at the left and right column edges,
    /// in cell units. The line through `s.a` with direction `(dx, dy)` is at
    /// `y_a + (dy / dx) (x - x_a)`, a rational number for any slope.
    fn heights(&self, s: Segment) -> (Rational, Rational) {
        let [x, y] = self.local(s.a);
        let (dx, dy) = s.direction();
        (height(y, -x, dx, dy), height(y, self.size[0] - x, dx, dy))
    }

    /// A straight boundary reaches its maximum at the right column edge
    /// when it rises, and its minimum there when it falls.
    fn extreme_height(&self, s: Segment, maximum: bool) -> Rational {
        let [x, y] = self.local(s.a);
        let (dx, dy) = s.direction();
        let rises = (dx > 0) == (dy > 0);
        let line = if rises == maximum { self.size[0] } else { 0 };
        height(y, line - x, dx, dy)
    }

    /// Heights of `band` in this cell.
    fn heights_of(&self, band: &[Segment; 2]) -> Heights {
        let (bl, br) = self.heights(band[0]);
        let (tl, tr) = self.heights(band[1]);
        Heights { bl, br, tl, tr }
    }

    /// The bands of a slab that can reach this row. Boundaries of a slab do not
    /// cross, so their heights at each column edge are nondecreasing in band
    /// order and so are the min and max over the two edges. Bands whose top is
    /// at or below the row come first, those whose bottom is at or above it last.
    fn reachable<'a>(&self, bands: &'a [[Segment; 2]]) -> &'a [[Segment; 2]] {
        let h = self.size[1];
        let first = bands.partition_point(|b| self.extreme_height(b[1], true) <= 0);
        let bands = &bands[first..];
        let end = bands.partition_point(|b| self.extreme_height(b[0], false) < h);
        &bands[..end]
    }

    /// The metal of a band that reaches this cell but does not
    /// [`fill`](Heights::fills) it, clipped to the row.
    fn polygon(&self, band: Heights, polygon: &mut Vec<Vertex>, scratch: &mut Vec<Vertex>) {
        let [width, h] = self.size;
        let Heights { bl, br, tl, tr } = band;
        let (zero, width) = (Rational::ZERO, Rational::integer(width));
        polygon.clear();
        if band.misses(h) {
            return;
        }
        polygon.extend([[zero, bl], [width, br], [width, tr], [zero, tl]]);
        clip_row(polygon, scratch, 0, true);
        clip_row(scratch, polygon, h, false);
    }
}

fn clip_row(input: &[Vertex], output: &mut Vec<Vertex>, y: i128, above: bool) {
    output.clear();
    let Some(mut a) = input.last().copied() else {
        return;
    };
    let y = Rational::integer(y);
    for &b in input {
        if (a[1] < y && y < b[1]) || (b[1] < y && y < a[1]) {
            // The crossing of a straight edge with the row line, exact for
            // any slope.
            output.push([a[0] + (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1]), y]);
        }
        let inside = if above { b[1] >= y } else { b[1] <= y };
        if inside {
            output.push(b);
        }
        a = b;
    }
}

/// `v` as `f64`. A value that fits in 64 bits takes the hardware conversion,
/// which is as exact as the wide one.
fn float(v: i128) -> f64 {
    match i64::try_from(v) {
        Ok(small) => small as f64,
        Err(_) => wide(v),
    }
}

/// Out of line, since inlined the compiler would also run it for the values
/// that fit in 64 bits.
#[inline(never)]
fn wide(v: i128) -> f64 {
    v as f64
}

/// Length of the side whose outward normal times that length is `normal`.
fn side_length(normal: [f64; 2]) -> f64 {
    if normal[0] == 0.0 {
        normal[1].abs()
    } else if normal[1] == 0.0 {
        normal[0].abs()
    } else {
        normal[0].hypot(normal[1])
    }
}

/// Barycentric weights of the area centroid. A four-vertex band clipped by
/// two row boundaries gains at most one vertex per cut.
struct Centroid {
    weights: [f64; 6],
}

fn displacement(a: Vertex, b: Vertex) -> Vertex {
    [b[0] - a[0], b[1] - a[1]]
}

fn cross(a: Vertex, b: Vertex) -> Rational {
    a[0] * b[1] - a[1] * b[0]
}

impl Centroid {
    fn of(polygon: &[Vertex]) -> Option<Self> {
        let &a = polygon.first()?;
        let mut total_twice_area = 0.0;
        let mut weights = [0.0; 6];
        for (i, pair) in polygon[1..].windows(2).enumerate() {
            let twice_area = cross(displacement(a, pair[0]), displacement(a, pair[1])).to_f64();
            // Each triangle puts one third of its area on each vertex.
            total_twice_area += twice_area;
            weights[i + 1] += twice_area;
            weights[i + 2] += twice_area;
        }
        weights[0] = total_twice_area;
        (total_twice_area > 0.0).then(|| Self {
            weights: weights.map(|w| w / (3.0 * total_twice_area)),
        })
    }

    /// An affine function at the centroid is its weighted sum over the vertices.
    fn mean(&self, polygon: &[Vertex], value: impl Fn(Vertex) -> f64) -> f64 {
        polygon
            .iter()
            .zip(self.weights)
            .map(|(&p, w)| w * value(p))
            .sum()
    }
}

struct EdgePort {
    terminal: usize,
    segment: Segment,
}

impl EdgePort {
    /// A whole cell has only axis-aligned faces. Test the fixed coordinate
    /// and the span directly in grid units.
    fn covers_whole_face(&self, grid: &GridCell, face: usize) -> bool {
        let Segment { a, b } = self.segment;
        let (axis, fixed, start, end) = match face {
            WEST | EAST if a.x == b.x => (0, a.x, a.y, b.y),
            SOUTH | NORTH if a.y == b.y => (1, a.y, a.x, b.x),
            _ => return false,
        };
        let mut line = grid.origin[axis];
        if face == EAST || face == NORTH {
            line += grid.size[axis];
        }
        let along = 1 - axis;
        i128::from(fixed) * grid.scale == line
            && i128::from(start.min(end)) * grid.scale <= grid.origin[along]
            && grid.origin[along] + grid.size[along] <= i128::from(start.max(end)) * grid.scale
    }

    /// All terminal endpoints are grid vertices, so a positive-length face
    /// with its midpoint on this segment lies entirely on the contact.
    fn covers(&self, grid: &GridCell, a: Vertex, b: Vertex) -> bool {
        let (start, end) = (grid.local(self.segment.a), grid.local(self.segment.b));
        for d in 0..2 {
            let mid = a[d] + b[d];
            if mid < 2 * start[d].min(end[d]) || mid > 2 * start[d].max(end[d]) {
                return false;
            }
        }
        if start[0] == end[0] {
            return a[0] == start[0] && b[0] == start[0];
        }
        // On the line of the contact: the cross product with its direction
        // vanishes at both ends of the face.
        let (dx, dy) = self.segment.direction();
        let (start, dx, dy) = (
            start.map(Rational::integer),
            Rational::integer(dx),
            Rational::integer(dy),
        );
        [a, b]
            .iter()
            .all(|p| ((p[0] - start[0]) * dy - (p[1] - start[1]) * dx).num == 0)
    }
}

fn edge_ports(conductor: &Conductor, boundaries: &[Segment]) -> Result<Vec<EdgePort>, Error> {
    let mut ports: Vec<EdgePort> = Vec::new();
    for (t, terminal) in conductor.terminals.iter().enumerate() {
        let TerminalShape::Edge { start: a, end: b } = terminal.shape else {
            continue;
        };
        let segment = Segment { a, b };
        if a == b {
            return Err(Error::DegenerateTerminal(t));
        }
        let covered: i64 = boundaries.iter().map(|&s| segment.overlap(s)).sum();
        if covered != segment.overlap(segment) {
            return Err(Error::TerminalOffBoundary(t));
        }
        if let Some(other) = ports.iter().find(|p| segment.overlap(p.segment) > 0) {
            return Err(Error::OverlappingTerminals(other.terminal, t));
        }
        ports.push(EdgePort {
            terminal: t,
            segment,
        });
    }
    Ok(ports)
}

#[derive(Clone, Copy)]
pub(super) enum Node {
    Unknown(usize),
    Port(usize),
}

/// Mesh nodes touched by one side of a square via cut.
pub(super) struct Landing {
    pub endpoint: usize,
    pub centre: Point,
    pub width_um: f64,
    pub dbu_um: f64,
    pub nodes: Vec<Node>,
}

/// Whether a gap of `num / den` layout units, `den > 0`, is shorter than
/// half the `width_um` square footprint of a cut on a database unit of
/// `dbu_um`: exactly `2 * num * dbu_um < den * width_um`, both factors of
/// each product taken exactly. A gap that is not positive is inside.
pub(crate) fn footprint_reaches(num: i128, den: i128, dbu_um: f64, width_um: f64) -> bool {
    num <= 0 || scaled_length(2 * num as u128, dbu_um) < scaled_length(den as u128, width_um)
}

/// Exact `units * um` as a lexicographically ordered (exponent, high, low)
/// key. Both factors are positive and `um` is finite. All keys omit the
/// same binary64 exponent bias and mantissa scale.
fn scaled_length(units: u128, um: f64) -> (i32, u128, u128) {
    let bits = um.to_bits();
    let exponent = (bits >> 52) as i32;
    let fraction = bits & ((1 << 52) - 1);
    // Subnormals have the minimum normal exponent and no implicit leading 1.
    let significand = u128::from(fraction | (u64::from(exponent != 0) << 52));
    let unit_shift = units.leading_zeros();
    let um_shift = significand.leading_zeros();
    let exponent = exponent.max(1) - (unit_shift + um_shift) as i32;

    // Each factor now has its top bit set, so their full product needs at
    // most one more left shift to normalize it for comparison.
    let (low, high) = (units << unit_shift).carrying_mul(significand << um_shift, 0);
    if high.leading_zeros() == 0 {
        (exponent, high, low)
    } else {
        (exponent - 1, (high << 1) | (low >> 127), low << 1)
    }
}

impl Landing {
    /// A positive gap `num / den` in layout units is inside the footprint
    /// exactly when `2 * num * dbu_um < den * width_um`. Equality is tangency.
    fn reaches(&self, num: i128, den: i128) -> bool {
        footprint_reaches(num, den, self.dbu_um, self.width_um)
    }

    fn overlaps_box(&self, grid: &GridCell) -> bool {
        let centre = grid.local(self.centre);
        (0..2).all(|d| self.reaches((-centre[d]).max(centre[d] - grid.size[d]), grid.scale))
    }

    /// Separating axes of the clipped convex fragment and square: x, y
    /// and the normals of the two band boundaries. Use the input segments
    /// for the oblique normals so their equations stay in layout units.
    fn overlaps_polygon(&self, grid: &GridCell, polygon: &[Vertex], band: &[Segment; 2]) -> bool {
        let centre = grid.local(self.centre).map(Rational::integer);
        for d in 0..2 {
            let (mut lo, mut hi) = (polygon[0][d], polygon[0][d]);
            for p in &polygon[1..] {
                lo = lo.min(p[d]);
                hi = hi.max(p[d]);
            }
            let gap = (lo - centre[d]).max(centre[d] - hi) / Rational::integer(grid.scale);
            if !self.reaches(gap.num, gap.den) {
                return false;
            }
        }
        band.iter().enumerate().all(|(i, boundary)| {
            let (dx, dy) = boundary.direction();
            // For an eastward segment, positive side is above the line.
            // Metal lies above the lower boundary and below the upper one.
            let above = dx.signum() * boundary.side(self.centre);
            let outside = if i == 0 { -above } else { above };
            self.reaches(outside, dx.abs() + dy.abs())
        })
    }
}

#[derive(Clone, Copy)]
struct Opening {
    node: Node,
    length: f64,
    depth: f64,
}

/// A cell that one band fills completely. Each face has the length of its
/// side and the distance from the cell centre to it, in coordinate units.
#[derive(Clone, Copy)]
struct Whole {
    sides: [[f64; 2]; 4],
}

impl Whole {
    fn new(grid: &GridCell) -> Self {
        let units = float(grid.scale);
        let half = grid.size.map(|v| float(v) / units / 2.0);
        let (west, south) = ([2.0 * half[1], half[0]], [2.0 * half[0], half[1]]);
        let mut sides = [[0.0; 2]; 4];
        sides[WEST] = west;
        sides[EAST] = west;
        sides[SOUTH] = south;
        sides[NORTH] = south;
        Self { sides }
    }
}

/// The conflict of terminals `a` and `b`. Once the exact geometry has
/// overflowed the cells are arbitrary, so that is reported instead of a
/// conflict their garbage may fake.
fn conflict(a: usize, b: usize) -> Error {
    if overflowed() {
        Error::GeometryOverflow
    } else {
        Error::OverlappingTerminals(a.min(b), a.max(b))
    }
}

impl Mesh {
    fn unknown(&mut self, centre: (f64, f64)) -> Node {
        let k = self.centres.len();
        self.centres.push(centre);
        self.nbr.push([u32::MAX; 4]);
        self.nbr_g.push([0.0; 4]);
        self.openings.push([0.0; 4]);
        self.metric.push([0.0; 3]);
        self.diag.push(0.0);
        Node::Unknown(k)
    }

    fn contact(
        &mut self,
        node: Node,
        terminal: usize,
        g: f64,
        normal: [f64; 2],
    ) -> Result<(), Error> {
        let cell = match node {
            Node::Unknown(k) => k,
            Node::Port(other) => return Err(conflict(other, terminal)),
        };
        self.contacts.push(Contact {
            cell,
            terminal,
            g,
            normal,
        });
        self.diag[cell] += g;
        Ok(())
    }

    /// Keeps the place of the piece of metal `node` in the grid cell
    /// `cell`, so that a point of the conductor can be found in the mesh.
    /// `outline` is empty for a piece that fills its grid cell, whose
    /// outline the grid gives.
    fn record(&mut self, node: Node, cell: [u32; 2], outline: Vec<[f64; 2]>) {
        match node {
            Node::Unknown(k) => {
                debug_assert_eq!(k, self.grid_cells.len());
                self.grid_cells.push(cell);
                self.starts.push(self.outlines.len() as u32);
                self.outlines.extend(outline);
            }
            Node::Port(terminal) => self.ports.push(PortCell {
                terminal,
                cell,
                outline,
            }),
        }
    }

    /// Across a grid face the band openings occur in the same order on
    /// both sides. No polygon vertex can end in the interior of the face:
    /// either it is insulated on one side, or its open intervals coincide.
    #[inline]
    fn stitch(
        &mut self,
        previous: &[Opening],
        current: &[Opening],
        side: usize,
    ) -> Result<(), Error> {
        if previous.is_empty() || current.is_empty() {
            return Ok(());
        }
        debug_assert_eq!(previous.len(), current.len());
        for (&a, &b) in previous.iter().zip(current) {
            let f = a.length;
            match (a.node, b.node) {
                (Node::Port(s), Node::Port(t)) if s != t => return Err(conflict(s, t)),
                (Node::Unknown(k), Node::Unknown(m)) => {
                    let g = f / (a.depth + b.depth);
                    for (cell, other, face, extra) in
                        [(k, m, side, b.depth), (m, k, side ^ 1, a.depth)]
                    {
                        self.nbr[cell][face] = other as u32;
                        self.nbr_g[cell][face] = g;
                        self.diag[cell] += g;
                        self.openings[cell][face] = f;
                        self.metric[cell][if side == EAST { 0 } else { 2 }] += f * extra;
                    }
                }
                (Node::Unknown(k), Node::Port(t)) | (Node::Port(t), Node::Unknown(k)) => {
                    let (sign, depth) = if matches!(a.node, Node::Unknown(_)) {
                        (1.0, a.depth)
                    } else {
                        (-1.0, b.depth)
                    };
                    let normal = if side == EAST {
                        [sign * f, 0.0]
                    } else {
                        [0.0, sign * f]
                    };
                    self.contact(Node::Unknown(k), t, f / depth, normal)?;
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// Counts a piece of metal in `grid` and returns its node: the rectangle
    /// port, or a new unknown at the centroid `centre()` gives from the anchor
    /// vertex, in scaled cell units.
    fn node(
        &mut self,
        grid: &GridCell,
        anchor: Vertex,
        port: Option<usize>,
        centre: impl FnOnce() -> [f64; 2],
    ) -> Result<Node, Error> {
        self.cells += 1;
        if self.cells > MAX_CELLS {
            return Err(Error::MeshTooLarge(self.cells));
        }
        Ok(match port {
            Some(t) => Node::Port(t),
            None => {
                let centre = centre();
                let units = float(grid.scale);
                self.unknown((
                    ((Rational::integer(grid.origin[0]) + anchor[0]).to_f64() + centre[0]) / units,
                    ((Rational::integer(grid.origin[1]) + anchor[1]).to_f64() + centre[1]) / units,
                ))
            }
        })
    }

    /// A cell that one band fills completely: a rectangle about its centre,
    /// whose four sides are whole grid faces.
    fn add_whole_cell(
        &mut self,
        grid: &GridCell,
        whole: Whole,
        port: Option<usize>,
        edges: &[EdgePort],
        faces: &mut [Vec<Opening>; 4],
    ) -> Result<Node, Error> {
        let [w, h] = grid.size;
        let anchor = [Rational::ZERO; 2];
        let node = self.node(grid, anchor, port, || [float(w) / 2.0, float(h) / 2.0])?;
        if let Node::Unknown(k) = node {
            let (west, south) = (whole.sides[WEST], whole.sides[SOUTH]);
            let (xx, yy) = (west[0] * west[1], south[0] * south[1]);
            self.metric[k] = [xx + xx, 0.0, yy + yy];
        }
        self.record(node, grid.index, Vec::new());
        for face in [WEST, SOUTH, EAST, NORTH] {
            let [length, depth] = whole.sides[face];
            if let Some(p) = edges.iter().find(|p| p.covers_whole_face(grid, face)) {
                let unit = match face {
                    WEST => [-1.0, 0.0],
                    EAST => [1.0, 0.0],
                    SOUTH => [0.0, -1.0],
                    _ => [0.0, 1.0],
                };
                self.contact(node, p.terminal, length / depth, unit.map(|v| v * length))?;
            } else {
                faces[face].push(Opening {
                    node,
                    length,
                    depth,
                });
            }
        }
        Ok(node)
    }

    fn add_polygon(
        &mut self,
        polygon: &[Vertex],
        grid: &GridCell,
        centroid: Centroid,
        port: Option<usize>,
        edges: &[EdgePort],
        faces: &mut [Vec<Opening>; 4],
    ) -> Result<Node, Error> {
        let anchor = polygon[0];
        let node = self.node(grid, anchor, port, || {
            [0, 1].map(|d| centroid.mean(polygon, |p| (p[d] - anchor[d]).to_f64()))
        })?;
        let units = float(grid.scale);
        let base = [0, 1].map(|d| (Rational::integer(grid.origin[d]) + anchor[d]).to_f64());
        self.record(
            node,
            grid.index,
            polygon
                .iter()
                .map(|p| [0, 1].map(|d| (base[d] + (p[d] - anchor[d]).to_f64()) / units))
                .collect(),
        );
        let mut a = *polygon.last().unwrap();
        for &b in polygon {
            if a != b {
                let edge = displacement(a, b);
                let normal = [edge[1].to_f64() / units, -edge[0].to_f64() / units];
                let length = side_length(normal);
                let unit = normal.map(|v| v / length);
                // For a CCW convex cell each cross product is nonnegative and
                // equals face length times the vertex's inward distance.
                // Project exactly before averaging to retain thin dimensions.
                let weight = centroid.mean(polygon, |p| cross(edge, displacement(a, p)).to_f64())
                    / (units * units);
                let depth = weight / length;
                if let Node::Unknown(k) = node {
                    self.metric[k][0] += weight * unit[0] * unit[0];
                    self.metric[k][1] += weight * unit[0] * unit[1];
                    self.metric[k][2] += weight * unit[1] * unit[1];
                }
                if let Some(p) = edges.iter().find(|p| p.covers(grid, a, b)) {
                    self.contact(node, p.terminal, length / depth, normal)?;
                } else {
                    let face = if a[0] == b[0] {
                        Some(if a[0] == 0 { WEST } else { EAST })
                    } else if a[1] == b[1] && a[1] == 0 {
                        Some(SOUTH)
                    } else if a[1] == b[1] && a[1] == grid.size[1] {
                        Some(NORTH)
                    } else {
                        None
                    };
                    if let Some(face) = face {
                        faces[face].push(Opening {
                            node,
                            length,
                            depth,
                        });
                    }
                }
            }
            a = b;
        }
        Ok(node)
    }

    /// Fit the two components of the gradient to face-normal voltage
    /// differences, weighting by face length and sampling distance. An
    /// insulated face contributes a zero normal derivative. On rectangular
    /// cells this recovers the centred two-sided differences on each axis.
    pub(super) fn current_density(&self, x: &[f64], v: &[f64]) -> Vec<[f64; 2]> {
        let mut density = vec![[0.0; 2]; self.centres.len()];
        for c in &self.contacts {
            let drop = x[c.cell] - v[c.terminal];
            for (dst, &norm) in density[c.cell].iter_mut().zip(&c.normal) {
                *dst += norm * drop;
            }
        }
        for (k, j) in density.iter_mut().enumerate() {
            for side in WEST..=NORTH {
                let m = self.nbr[k][side];
                if m != u32::MAX {
                    let sign = if side == WEST || side == SOUTH {
                        -1.0
                    } else {
                        1.0
                    };
                    j[side / 2] += sign * self.openings[k][side] * (x[k] - x[m as usize]);
                }
            }
            let [xx, xy, yy] = self.metric[k];
            let scale = self.sheet_conductance / (xx * yy - xy * xy);
            *j = [
                scale * (yy * j[0] - xy * j[1]),
                scale * (xx * j[1] - xy * j[0]),
            ];
        }
        density
    }
}

pub(super) fn build_mesh(
    conductor: &Conductor,
    boundaries: &[Segment],
    control: &MeshControl,
    split: usize,
    landings: &mut [Landing],
) -> Result<Mesh, Error> {
    OVERFLOWED.with(|flag| flag.set(false));
    let [xs, ys] = grid_axes(conductor, control, split)?;
    let edges = edge_ports(conductor, boundaries)?;
    // A slab contains no input vertex. From bottom to top, alternate
    // crossings enter and leave metal, independent of winding and holes.
    let bands: Vec<_> = xs
        .iter()
        .map(|x| {
            let mut cuts: Vec<_> = boundaries
                .iter()
                .copied()
                .filter(|s| s.a.x.min(s.b.x) <= x.lo && s.a.x.max(s.b.x) >= x.hi)
                .collect();
            let middle = i128::from(x.lo + x.hi);
            cuts.sort_unstable_by_key(|s| twice_midpoint_height(*s, middle));
            cuts
        })
        .collect();
    let mut mesh = Mesh {
        sheet_conductance: 1.0 / conductor.sheet_resistance,
        axes: [xs.clone(), ys.clone()],
        ..Mesh::default()
    };
    let mut touched = vec![false; conductor.terminals.len()];
    let mut north = vec![Vec::new(); xs.iter().map(|x| x.parts).sum()];
    let mut faces: [Vec<Opening>; 4] = Default::default();
    let (mut polygon, mut scratch) = (Vec::new(), Vec::new());
    let mut east = Vec::new();
    let mut candidates = Vec::new();
    let mut j = 0;
    for y in ys {
        for row in y.steps() {
            east.clear();
            let mut i = 0;
            for (x, cuts) in xs.iter().zip(&bands) {
                let mut rects = conductor
                    .terminals
                    .iter()
                    .enumerate()
                    .filter_map(|(t, p)| match p.shape {
                        TerminalShape::Rect { min, max }
                            if min.x <= x.lo && x.hi <= max.x && min.y <= y.lo && y.hi <= max.y =>
                        {
                            Some(t)
                        }
                        _ => None,
                    });
                let (port, overlap) = (rects.next(), rects.next());
                // A boundary is straight within a slab, so a band that misses
                // this row at both ends of the slab misses every cell of the
                // row, and one that spans the slab on this row fills every
                // cell of it. One search over the whole slab bounds the
                // searches of its cells.
                let span = GridCell::new(x.whole(), row);
                let range = span.reachable(cuts.as_chunks::<2>().0);
                if range.is_empty() {
                    for _ in 0..x.parts {
                        north[i].clear();
                        i += 1;
                    }
                    // The next slab must not stitch against the one before the gap.
                    east.clear();
                    continue;
                }
                candidates.clear();
                candidates.extend(
                    landings
                        .iter()
                        .enumerate()
                        .filter_map(|(i, l)| l.overlaps_box(&span).then_some(i)),
                );
                let solid = match range {
                    [band] => span.heights_of(band).fills(span.size[1]),
                    _ => false,
                };
                let mut grid = GridCell::new(x.first(), row).at([i as u32, j]);
                let whole = Whole::new(&grid);
                for _ in 0..x.parts {
                    for f in &mut faces {
                        f.clear();
                    }
                    for band in if solid { range } else { grid.reachable(range) } {
                        if let (Some(t), Some(other)) = (port, overlap) {
                            return Err(conflict(t, other));
                        }
                        if let Some(t) = port {
                            touched[t] = true;
                        }
                        let clipped = (!solid).then(|| grid.heights_of(band));
                        let (node, partial) = match clipped {
                            Some(band) if !band.fills(grid.size[1]) => {
                                grid.polygon(band, &mut polygon, &mut scratch);
                                if overflowed() {
                                    return Err(Error::GeometryOverflow);
                                }
                                let Some(c) = Centroid::of(&polygon) else {
                                    continue;
                                };
                                (
                                    mesh.add_polygon(&polygon, &grid, c, port, &edges, &mut faces)?,
                                    true,
                                )
                            }
                            _ => (
                                mesh.add_whole_cell(&grid, whole, port, &edges, &mut faces)?,
                                false,
                            ),
                        };
                        for &i in &candidates {
                            let landing = &mut landings[i];
                            if landing.overlaps_box(&grid)
                                && (!partial || landing.overlaps_polygon(&grid, &polygon, band))
                            {
                                landing.nodes.push(node);
                            }
                        }
                    }
                    // An overflowed cell is arbitrary: stop before stitching it.
                    if overflowed() {
                        return Err(Error::GeometryOverflow);
                    }
                    mesh.stitch(&east, &faces[WEST], EAST)?;
                    mesh.stitch(&north[i], &faces[SOUTH], NORTH)?;
                    std::mem::swap(&mut east, &mut faces[EAST]);
                    std::mem::swap(&mut north[i], &mut faces[NORTH]);
                    grid = grid.east();
                    i += 1;
                }
            }
            j += 1;
        }
    }
    mesh.starts.push(mesh.outlines.len() as u32);
    if overflowed() {
        return Err(Error::GeometryOverflow);
    }
    for (t, p) in conductor.terminals.iter().enumerate() {
        if matches!(p.shape, TerminalShape::Rect { .. }) && !touched[t] {
            return Err(Error::TerminalOutsideConductor(t));
        }
    }
    Ok(mesh)
}
