//! The exact union of the rings drawn on one layer, and the connectivity of
//! their shapes. Private to [`pex::layout`](super), whose documentation
//! states the rules; the steps are those of the [Merge](super#merge) section of its documentation.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use crate::bias::Region;
use crate::resistance::{validate_polygon, validate_region, Point, RegionError, Segment};

use super::Error;

/// An exact rational height, `num / den` with `den > 0`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Fraction {
    num: i128,
    den: i128,
}

impl Fraction {
    fn new(num: i128, den: i128) -> Self {
        debug_assert!(den > 0);
        Self { num, den }
    }

    /// Height of `segment` at `twice_x / 2`, which lies between its
    /// endpoints.
    fn at(segment: Segment, twice_x: i128) -> Self {
        let dx = i128::from(segment.b.x - segment.a.x);
        let dy = i128::from(segment.b.y - segment.a.y);
        let num = 2 * i128::from(segment.a.y) * dx + dy * (twice_x - 2 * i128::from(segment.a.x));
        if dx > 0 {
            Self::new(num, 2 * dx)
        } else {
            Self::new(-num, -2 * dx)
        }
    }

    /// Half the integer `twice`, as a height.
    fn half(twice: i64) -> Self {
        Self::new(i128::from(twice), 2)
    }

    fn is_below(self, other: Self) -> bool {
        self.num * other.den < other.num * self.den
    }
}

impl Ord for Fraction {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.num * other.den).cmp(&(other.num * self.den))
    }
}

impl PartialOrd for Fraction {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

type Key = (i64, i64);

fn key(p: Point) -> Key {
    (p.x, p.y)
}

/// Twice the cross product `(b - a) x (p - a)`, exactly.
fn side(a: Point, b: Point, p: Point) -> i128 {
    i128::from(b.x - a.x) * i128::from(p.y - a.y) - i128::from(b.y - a.y) * i128::from(p.x - a.x)
}

/// Whether `p` lies on the segment `ab`, its endpoints included.
fn on_segment(p: Point, a: Point, b: Point) -> bool {
    side(a, b, p) == 0
        && p.x >= a.x.min(b.x)
        && p.x <= a.x.max(b.x)
        && p.y >= a.y.min(b.y)
        && p.y <= a.y.max(b.y)
}

/// The point where the properly crossing segments `e` and `f` meet, `None`
/// unless it is a database point. Both are in range for the arithmetic:
/// a numerator is below `2^122`.
fn crossing(e: Segment, f: Segment) -> Option<Point> {
    let (dx, dy) = (i128::from(e.b.x - e.a.x), i128::from(e.b.y - e.a.y));
    let (ex, ey) = (i128::from(f.b.x - f.a.x), i128::from(f.b.y - f.a.y));
    let den = dx * ey - dy * ex;
    let t = i128::from(f.a.x - e.a.x) * ey - i128::from(f.a.y - e.a.y) * ex;
    let whole = |num: i128| (num % den == 0).then(|| (num / den) as i64);
    Some(Point::new(
        whole(i128::from(e.a.x) * den + t * dx)?,
        whole(i128::from(e.a.y) * den + t * dy)?,
    ))
}

/// Twice the signed area of `ring`, exactly.
fn twice_area(ring: &[Point]) -> i128 {
    ring.windows(2)
        .map(|w| i128::from(w[0].x) * i128::from(w[1].y) - i128::from(w[1].x) * i128::from(w[0].y))
        .sum::<i128>()
        + i128::from(ring[ring.len() - 1].x) * i128::from(ring[0].y)
        - i128::from(ring[0].x) * i128::from(ring[ring.len() - 1].y)
}

/// One ring of an input shape, as [`merge`] is given it.
pub(crate) struct Ring<'a> {
    /// Index of the shape among those of the layer.
    pub shape: usize,
    /// Index of the hole in its shape, `None` for the outline.
    pub hole: Option<usize>,
    pub points: &'a [Point],
}

/// One piece of an edge, between two consecutive points where another
/// edge meets it.
#[derive(Debug, Clone)]
struct Atom {
    a: Point,
    b: Point,
    /// The shapes whose rings run along the atom, ascending.
    shapes: Vec<usize>,
    /// The first slab the atom spans and the one after the last; equal for
    /// a vertical atom, which lies on a slab boundary.
    slabs: (usize, usize),
    /// Covering counts below and above the atom in its first slab.
    faces: (usize, usize),
    /// An atom of another shape runs along it the other way, so metal lies
    /// on both sides.
    buried: bool,
    /// The atom on the boundary of the union, the metal on its left.
    boundary: Option<Segment>,
}

impl Atom {
    fn segment(&self) -> Segment {
        Segment {
            a: self.a,
            b: self.b,
        }
    }

    /// The slab the atom starts in, `None` for a vertical atom.
    fn first_slab(&self) -> Option<usize> {
        (self.slabs.0 < self.slabs.1).then_some(self.slabs.0)
    }

    /// Covering count on the right of the atom, in the direction it runs.
    fn right(&self) -> usize {
        if self.b.x > self.a.x {
            self.faces.0
        } else {
            self.faces.1
        }
    }
}

/// Atoms that coincide, undirected.
#[derive(Default)]
struct Shared {
    shapes: Vec<usize>,
    forward: Option<usize>,
    backward: Option<usize>,
}

/// The union of the shapes of one layer.
pub(crate) struct Merged {
    /// The regions, in canonical order: by the outline read from its lowest
    /// vertex, the leftmost of those.
    pub regions: Vec<Region>,
    /// The shapes of each region, ascending.
    pub shapes_of: Vec<Vec<usize>>,
}

/// Groups of shapes joined through metal they share.
#[derive(Default)]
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

    /// Joins every shape of `shapes`.
    fn join_all(&mut self, shapes: impl IntoIterator<Item = usize>) {
        let mut roots: Vec<usize> = shapes.into_iter().collect();
        roots.sort_unstable();
        roots.dedup();
        if let Some(first) = roots.first().copied() {
            for other in roots {
                let (a, b) = (self.root(first), self.root(other));
                if a != b {
                    self.0[a.max(b)] = a.min(b);
                }
            }
        }
    }
}

/// A vertical slab: no vertex of any ring and no crossing lies strictly
/// inside it, so every atom that spans it is straight and meets no other
/// there.
struct Slab {
    /// The spanning atoms, bottom to top.
    atoms: Vec<usize>,
    /// The shapes covering the band above each atom of `atoms`, in that
    /// order; none covers below the first.
    covering: Vec<Vec<usize>>,
    /// The atoms' heights on the left and on the right boundary of the
    /// slab, in the order of `atoms`.
    height: [Vec<Fraction>; 2],
}

impl Slab {
    fn new() -> Self {
        Self {
            atoms: Vec::new(),
            covering: Vec::new(),
            height: [Vec::new(), Vec::new()],
        }
    }

    /// The shapes covering the band that holds the height `y` just inside
    /// the slab at its boundary `side`, 0 for the left and 1 for the
    /// right: the shapes above the last atom lower than `y`. No atom
    /// spans the slab at `y` itself.
    fn covering_at(&self, y: Fraction, side: usize) -> &[usize] {
        let below = self.height[side]
            .iter()
            .take_while(|&&h| h.is_below(y))
            .count();
        below
            .checked_sub(1)
            .and_then(|i| self.covering.get(i))
            .map_or(&[][..], Vec::as_slice)
    }
}

/// Merges the rings of the shapes of one layer, named `layer`, and finds
/// which of their shapes connect.
///
/// # Errors
///
/// [`Error::InvalidRing`] for a ring that is not simple or has a
/// coordinate beyond the limit; [`Error::OffGridCrossing`] where edges of
/// two shapes cross off the database grid; [`Error::PinchPoint`] where the
/// boundary of the union passes a vertex twice, so it is not one outline
/// with holes apart from each other; and [`Error::InvalidRegion`] for a
/// merged region the engines would not take, which the steps rule out.
pub(crate) fn merge(rings: &[Ring<'_>], layer: &str) -> Result<Merged, Error> {
    let shapes = rings.iter().map(|ring| ring.shape + 1).max().unwrap_or(0);
    let mut groups = Groups::with_count(shapes);

    // Every ring simple, and drawn with the metal of its shape on the left
    // of each of its edges: counter-clockwise outlines, clockwise holes.
    let mut edges: Vec<(Segment, usize)> = Vec::new();
    for ring in rings {
        let segments =
            validate_polygon(ring.points, ring.hole).map_err(|source| Error::InvalidRing {
                layer: layer.to_owned(),
                shape: ring.shape,
                hole: ring.hole,
                source,
            })?;
        let mut vertices: Vec<Point> = segments.iter().map(|s| s.a).collect();
        if (twice_area(&vertices) < 0) != ring.hole.is_some() {
            vertices.reverse();
        }
        edges.extend(vertices.iter().enumerate().map(|(i, &a)| {
            (
                Segment {
                    a,
                    b: vertices[(i + 1) % vertices.len()],
                },
                ring.shape,
            )
        }));
    }

    // Where each edge is cut: at every endpoint of another edge on it and
    // at every crossing, which is a database point or refused.
    let mut splits: Vec<Vec<Point>> = edges.iter().map(|(s, _)| vec![s.a, s.b]).collect();
    let mut off_grid: Option<(usize, usize)> = None;
    for first in 0..edges.len() {
        for second in first + 1..edges.len() {
            let (e, f) = (edges[first].0, edges[second].0);
            if e.a.x.min(e.b.x) > f.a.x.max(f.b.x)
                || f.a.x.min(f.b.x) > e.a.x.max(e.b.x)
                || e.a.y.min(e.b.y) > f.a.y.max(f.b.y)
                || f.a.y.min(f.b.y) > e.a.y.max(e.b.y)
            {
                continue;
            }
            for p in [f.a, f.b] {
                if on_segment(p, e.a, e.b) {
                    splits[first].push(p);
                }
            }
            for p in [e.a, e.b] {
                if on_segment(p, f.a, f.b) {
                    splits[second].push(p);
                }
            }
            if side(e.a, e.b, f.a) * side(e.a, e.b, f.b) < 0
                && side(f.a, f.b, e.a) * side(f.a, f.b, e.b) < 0
            {
                match crossing(e, f) {
                    Some(p) => {
                        splits[first].push(p);
                        splits[second].push(p);
                    }
                    None => {
                        let pair = (edges[first].1, edges[second].1);
                        off_grid = Some(off_grid.map_or(pair, |best| best.min(pair)));
                    }
                }
            }
        }
    }
    if let Some((first, second)) = off_grid {
        return Err(Error::OffGridCrossing {
            layer: layer.to_owned(),
            first,
            second,
        });
    }

    // Atoms: the pieces of the edges between consecutive cuts.
    let mut atoms: Vec<Atom> = Vec::new();
    for ((segment, shape), points) in edges.iter().zip(splits) {
        let mut points = points;
        points.sort_by_key(|p| (p.x, p.y));
        points.dedup();
        if key(segment.b) < key(segment.a) {
            points.reverse();
        }
        atoms.extend(points.windows(2).map(|w| Atom {
            a: w[0],
            b: w[1],
            shapes: vec![*shape],
            slabs: (0, 0),
            faces: (0, 0),
            buried: false,
            boundary: None,
        }));
    }
    let mut unique: Vec<Atom> = Vec::new();
    let mut seen: HashMap<(Key, Key), usize> = HashMap::new();
    let mut shared: HashMap<(Key, Key), Shared> = HashMap::new();
    for atom in atoms {
        let (a, b, shape) = (atom.a, atom.b, atom.shapes[0]);
        let index = if let Some(&index) = seen.get(&(key(a), key(b))) {
            unique[index].shapes.push(shape);
            index
        } else {
            seen.insert((key(a), key(b)), unique.len());
            unique.push(atom);
            unique.len() - 1
        };
        let (low, high) = if key(a) < key(b) {
            (key(a), key(b))
        } else {
            (key(b), key(a))
        };
        let entry = shared.entry((low, high)).or_default();
        if !entry.shapes.contains(&shape) {
            entry.shapes.push(shape);
        }
        if key(a) == low {
            entry.forward = Some(index);
        } else {
            entry.backward = Some(index);
        }
    }
    // Shapes that share an atom connect: they overlap, or abut along it.
    // An atom two rings traverse in opposite directions has metal on both
    // sides and is inside the union.
    for entry in shared.into_values() {
        groups.join_all(entry.shapes);
        if let (Some(forward), Some(backward)) = (entry.forward, entry.backward) {
            unique[forward].buried = true;
            unique[backward].buried = true;
        }
    }

    // Slabs between consecutive x coordinates; every non-vertical atom
    // spans whole slabs.
    let xs: Vec<i64> = unique
        .iter()
        .flat_map(|a| [a.a.x, a.b.x])
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let position: HashMap<i64, usize> = xs.iter().enumerate().map(|(i, &x)| (x, i)).collect();
    let mut slabs: Vec<Slab> = xs.iter().skip(1).map(|_| Slab::new()).collect();
    for (i, atom) in unique.iter_mut().enumerate() {
        if atom.a.x != atom.b.x {
            let (lo, hi) = (
                position[&atom.a.x.min(atom.b.x)],
                position[&atom.a.x.max(atom.b.x)],
            );
            atom.slabs = (lo, hi);
            for slab in &mut slabs[lo..hi] {
                slab.atoms.push(i);
            }
        }
    }

    // Within a slab the atoms do not meet, so their order bottom to top is
    // that of their heights anywhere strictly inside it. Crossing an atom
    // upwards enters or leaves the metal of one shape; the shapes covering
    // each band are the running count.
    let mut counts = vec![0u32; shapes];
    for (k, slab) in slabs.iter_mut().enumerate() {
        let (left, right) = (i128::from(xs[k]), i128::from(xs[k + 1]));
        let middle = left + right;
        slab.atoms.sort_by(|&a, &b| {
            Fraction::at(unique[a].segment(), middle)
                .cmp(&Fraction::at(unique[b].segment(), middle))
                .then(a.cmp(&b))
        });
        counts.fill(0);
        let mut members: Vec<usize> = Vec::new();
        for (pos, &i) in slab.atoms.iter().enumerate() {
            if pos > 0 {
                let (previous, atom) = (&unique[slab.atoms[pos - 1]], &unique[i]);
                let band = &slab.covering[pos - 1];
                let apart = Fraction::at(previous.segment(), middle)
                    .is_below(Fraction::at(atom.segment(), middle));
                // The band of metal above the previous atom joins the
                // shapes covering it, its own and this atom's.
                if apart && !band.is_empty() {
                    let mut joined = band.clone();
                    joined.extend(&previous.shapes);
                    joined.extend(&atom.shapes);
                    groups.join_all(joined);
                }
            }
            let (first, below) = (unique[i].first_slab() == Some(k), members.len());
            // Drawn eastward, the atom enters the metal of each of its
            // shapes walking up, drawn westward it leaves it: the
            // orientation of the ring is in the direction of its edges.
            let east = unique[i].b.x > unique[i].a.x;
            for &shape in unique[i].shapes.iter() {
                let count = &mut counts[shape];
                if east {
                    *count += 1;
                    if *count == 1 {
                        members.push(shape);
                    }
                } else {
                    *count -= 1;
                    if *count == 0 {
                        let at = members.iter().position(|&s| s == shape);
                        members.swap_remove(at.expect("a covering shape"));
                    }
                }
            }
            if first {
                unique[i].faces = (below, members.len());
            }
            slab.covering.push(members.clone());
            let segment = unique[i].segment();
            slab.height[0].push(Fraction::at(segment, 2 * left));
            slab.height[1].push(Fraction::at(segment, 2 * right));
        }
    }

    // An atom is on the boundary of the union where nothing covers the
    // band on its right: there the metal on its left is the union's, and
    // nothing of it lies beyond.
    for atom in &mut unique {
        if !atom.buried && atom.a.x != atom.b.x && atom.right() == 0 {
            atom.boundary = Some(atom.segment());
        }
    }
    // A vertical atom lies between two slabs; it is on the boundary where
    // metal covers the band beside it on one side alone, and runs with
    // that side on its left.
    for atom in &mut unique {
        if atom.a.x != atom.b.x {
            continue;
        }
        let x = position[&atom.a.x];
        let middle = Fraction::half(atom.a.y + atom.b.y);
        let (low, high) = (atom.a.y.min(atom.b.y), atom.a.y.max(atom.b.y));
        let west = x
            .checked_sub(1)
            .is_some_and(|k| !slabs[k].covering_at(middle, 1).is_empty());
        let east = x < slabs.len() && !slabs[x].covering_at(middle, 0).is_empty();
        if west && east {
            let mut joined = atom.shapes.clone();
            joined.extend(slabs[x - 1].covering_at(middle, 1));
            joined.extend(slabs[x].covering_at(middle, 0));
            groups.join_all(joined);
            continue;
        }
        let (a, b) = if west {
            (Point::new(atom.a.x, low), Point::new(atom.a.x, high))
        } else if east {
            (Point::new(atom.a.x, high), Point::new(atom.a.x, low))
        } else {
            continue;
        };
        atom.boundary = Some(Segment { a, b });
    }

    // The boundary atoms of one group of shapes, each with the union on
    // its left, close into rings. A vertex of the group two of them
    // leave, or two reach, is passed twice: a pinch point, where two
    // parts of the group's union meet at the point alone. A vertex two
    // groups share is a corner contact of two regions, which the caller
    // reports.
    let mut leaving: BTreeMap<(usize, Key), Vec<Key>> = BTreeMap::new();
    let mut reaching: BTreeMap<(usize, Key), usize> = BTreeMap::new();
    let mut atoms: Vec<(usize, Key, Key)> = Vec::new();
    for atom in &unique {
        if let Some(segment) = atom.boundary {
            let root = groups.root(atom.shapes[0]);
            atoms.push((root, key(segment.a), key(segment.b)));
        }
    }
    for &(root, a, b) in &atoms {
        leaving.entry((root, a)).or_default().push(b);
        *reaching.entry((root, b)).or_default() += 1;
    }
    let pinched = leaving
        .iter()
        .filter_map(|(v, out)| (out.len() > 1).then_some(*v))
        .chain(reaching.iter().filter_map(|(v, n)| (*n > 1).then_some(*v)))
        .map(|(_, v)| v)
        .min();
    if let Some(v) = pinched {
        return Err(Error::PinchPoint {
            layer: layer.to_owned(),
            at: Point::new(v.0, v.1),
        });
    }
    let mut visited: HashSet<(usize, Key, Key)> = HashSet::new();
    let mut outlines: BTreeMap<usize, Vec<Point>> = BTreeMap::new();
    let mut holes: BTreeMap<usize, Vec<Vec<Point>>> = BTreeMap::new();
    for &(root, start, first) in &atoms {
        if !visited.insert((root, start, first)) {
            continue;
        }
        let mut ring = vec![start];
        let mut current = first;
        while current != start {
            ring.push(current);
            let next = leaving[&(root, current)][0];
            visited.insert((root, current, next));
            current = next;
        }
        let ring: Vec<Point> = straight(ring.iter().map(|&k| Point::new(k.0, k.1)).collect());
        if ring.len() < 3 {
            return Err(Error::InvalidRegion {
                layer: layer.to_owned(),
                source: RegionError::DegeneratePolygon {
                    hole: None,
                    index: ring.len(),
                },
            });
        }
        if twice_area(&ring) > 0 {
            if outlines.contains_key(&root) {
                return Err(Error::PinchPoint {
                    layer: layer.to_owned(),
                    at: ring[0],
                });
            }
            outlines.insert(root, ring);
        } else {
            holes.entry(root).or_default().push(ring);
        }
    }

    // One region per group of shapes, checked as the engines check it, in
    // canonical order.
    let mut regions: Vec<Region> = Vec::with_capacity(outlines.len());
    let mut shapes_of: Vec<Vec<usize>> = vec![Vec::new(); outlines.len()];
    let mut index_of: HashMap<usize, usize> = HashMap::new();
    for (root, outline) in outlines {
        let mut holes = holes.remove(&root).unwrap_or_default();
        holes.sort_by_key(|hole| canonical(hole));
        let holes: Vec<Vec<Point>> = holes.iter().map(|hole| turn(hole)).collect();
        if let Err(source) = validate_region(&outline, &holes) {
            return Err(Error::InvalidRegion {
                layer: layer.to_owned(),
                source,
            });
        }
        index_of.insert(root, regions.len());
        regions.push(Region {
            outline: turn(&outline),
            holes,
        });
    }
    for shape in 0..shapes {
        let root = groups.root(shape);
        if let Some(&index) = index_of.get(&root) {
            shapes_of[index].push(shape);
        }
    }
    let mut order: Vec<usize> = (0..regions.len()).collect();
    order.sort_by_key(|&i| canonical(&regions[i].outline));
    Ok(Merged {
        regions: order.iter().map(|&i| regions[i].clone()).collect(),
        shapes_of: order.iter().map(|&i| shapes_of[i].clone()).collect(),
    })
}

/// The vertices of `ring` from its lowest one, the leftmost of those.
fn canonical(ring: &[Point]) -> Vec<Key> {
    let start = ring
        .iter()
        .enumerate()
        .min_by_key(|&(i, p)| (p.y, p.x, i))
        .map_or(0, |(i, _)| i);
    ring[start..]
        .iter()
        .chain(ring[..start].iter())
        .map(|p| key(*p))
        .collect()
}

/// `ring` turned to start at its lowest vertex, the leftmost of those.
fn turn(ring: &[Point]) -> Vec<Point> {
    let start = ring
        .iter()
        .enumerate()
        .min_by_key(|&(i, p)| (p.y, p.x, i))
        .map_or(0, |(i, _)| i);
    ring[start..]
        .iter()
        .chain(ring[..start].iter())
        .copied()
        .collect()
}

/// `ring` without the vertices it runs straight through.
fn straight(ring: Vec<Point>) -> Vec<Point> {
    let count = ring.len();
    (0..count)
        .filter(|&i| {
            side(
                ring[(i + count - 1) % count],
                ring[i],
                ring[(i + 1) % count],
            ) != 0
        })
        .map(|i| ring[i])
        .collect()
}
