//! Finite-volume assembly for polygons with horizontal, vertical and 45° edges.

use super::{
    divisions, Conductor, Contact, Error, Mesh, MeshControl, Point, Segment, TerminalShape, EAST,
    MAX_CELLS, NORTH, SOUTH, WEST,
};

struct Interval {
    lo: i64,
    hi: i64,
    parts: usize,
}

/// Every input coordinate is a base grid line, even when it lies outside metal.
fn grid_axes(conductor: &Conductor, mesh: &MeshControl) -> Result<[Vec<Interval>; 2], Error> {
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
        let width = i128::from(self.hi - self.lo);
        let den = self.parts as i128;
        (0..self.parts).map(move |k| Step {
            lo: i128::from(self.lo) * den + width * k as i128,
            width,
            den,
        })
    }
}

type Vertex = [i128; 2];

/// Both axes in units of 1/(x.den * y.den). With allowed slopes every
/// intersection with a grid line is integral in these units. In particular a
/// vertex on a face has exactly zero opening, even on a fractional mesh.
struct GridCell {
    origin: Vertex,
    size: Vertex,
    scale: i128,
}

impl GridCell {
    fn new(x: Step, y: Step) -> Self {
        Self {
            origin: [x.lo * y.den, y.lo * x.den],
            size: [x.width * y.den, y.width * x.den],
            scale: x.den * y.den,
        }
    }

    fn local(&self, p: Point) -> Vertex {
        [
            i128::from(p.x) * self.scale - self.origin[0],
            i128::from(p.y) * self.scale - self.origin[1],
        ]
    }

    /// Heights of a boundary at the left and right column edges, in cell units.
    fn heights(&self, s: Segment) -> (i128, i128) {
        let [x, y] = self.local(s.a);
        let left = y - s.slope() * x;
        (left, left + s.slope() * self.size[0])
    }

    /// The bands of a slab that can reach this row. Boundaries of a slab do not
    /// cross, so their heights at each column edge are nondecreasing in band
    /// order and so are the min and max over the two edges. Bands whose top is
    /// at or below the row come first, those whose bottom is at or above it last.
    fn reachable<'a>(&self, bands: &'a [[Segment; 2]]) -> &'a [[Segment; 2]] {
        let h = self.size[1];
        let first = bands.partition_point(|b| {
            let (l, r) = self.heights(b[1]);
            l.max(r) <= 0
        });
        let bands = &bands[first..];
        let end = bands.partition_point(|b| {
            let (l, r) = self.heights(b[0]);
            l.min(r) < h
        });
        &bands[..end]
    }

    /// The metal between two successive ray crossings, clipped to this row.
    fn polygon(&self, band: &[Segment; 2], polygon: &mut Vec<Vertex>, scratch: &mut Vec<Vertex>) {
        let [w, h] = self.size;
        let (bl, br) = self.heights(band[0]);
        let (tl, tr) = self.heights(band[1]);
        polygon.clear();
        if bl.min(br) >= h || tl.max(tr) <= 0 {
            return;
        }
        if bl.max(br) <= 0 && tl.min(tr) >= h {
            polygon.extend([[0, 0], [w, 0], [w, h], [0, h]]);
            return;
        }
        polygon.extend([[0, bl], [w, br], [w, tr], [0, tl]]);
        clip_row(polygon, scratch, 0, true);
        clip_row(scratch, polygon, h, false);
    }
}

fn clip_row(input: &[Vertex], output: &mut Vec<Vertex>, y: i128, above: bool) {
    output.clear();
    let Some(mut a) = input.last().copied() else {
        return;
    };
    for &b in input {
        if (a[1] < y && y < b[1]) || (b[1] < y && y < a[1]) {
            // A crossing edge here is vertical or at 45 degrees.
            let slope = (b[0] - a[0]) / (b[1] - a[1]);
            output.push([a[0] + slope * (y - a[1]), y]);
        }
        let inside = if above { b[1] >= y } else { b[1] <= y };
        if inside {
            output.push(b);
        }
        a = b;
    }
}

/// Area centroid relative to the first vertex, in scaled coordinates.
/// Triangulating about a vertex keeps the moments local even for slivers.
fn centroid(polygon: &[Vertex]) -> Option<[f64; 2]> {
    let &a = polygon.first()?;
    let mut area = 0.0;
    let mut moment = [0.0; 2];
    for pair in polygon[1..].windows(2) {
        let [b, c] = [pair[0], pair[1]].map(|p| [p[0] - a[0], p[1] - a[1]]);
        let cross = (b[0] * c[1] - b[1] * c[0]) as f64;
        area += cross;
        for d in 0..2 {
            moment[d] += cross * (b[d] + c[d]) as f64;
        }
    }
    (area > 0.0).then(|| moment.map(|v| v / (3.0 * area)))
}

struct EdgePort {
    terminal: usize,
    segment: Segment,
}

impl EdgePort {
    /// All terminal endpoints are grid vertices, so a positive-length face
    /// with its midpoint on this segment lies entirely on the contact.
    fn covers(&self, grid: &GridCell, a: Vertex, b: Vertex) -> bool {
        let start = grid.local(self.segment.a);
        let end = grid.local(self.segment.b);
        for d in 0..2 {
            let mid = a[d] + b[d];
            if mid < 2 * start[d].min(end[d]) || mid > 2 * start[d].max(end[d]) {
                return false;
            }
        }
        if start[0] == end[0] {
            return a[0] == start[0] && b[0] == start[0];
        }
        let slope = self.segment.slope();
        [a, b]
            .iter()
            .all(|p| p[1] - start[1] == slope * (p[0] - start[0]))
    }
}

fn edge_ports(conductor: &Conductor, boundaries: &[Segment]) -> Result<Vec<EdgePort>, Error> {
    let mut ports: Vec<EdgePort> = Vec::new();
    for (t, terminal) in conductor.terminals.iter().enumerate() {
        let TerminalShape::Edge { start: a, end: b } = terminal.shape else {
            continue;
        };
        let segment = Segment { a, b };
        if !segment.supported() {
            return Err(Error::NonManhattanTerminal(t));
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
enum Node {
    Unknown(usize),
    Port(usize),
}

#[derive(Clone, Copy)]
struct Opening {
    node: Node,
    length: f64,
    depth: f64,
}

fn conflict(a: usize, b: usize) -> Error {
    Error::OverlappingTerminals(a.min(b), a.max(b))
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

    /// Across a grid face the band openings occur in the same order on
    /// both sides. No polygon vertex can end in the interior of the face:
    /// either it is insulated on one side, or its open intervals coincide.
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

    fn add_polygon(
        &mut self,
        polygon: &[Vertex],
        grid: &GridCell,
        centre: [f64; 2],
        port: Option<usize>,
        edges: &[EdgePort],
        faces: &mut [Vec<Opening>; 4],
    ) -> Result<(), Error> {
        self.cells += 1;
        if self.cells > MAX_CELLS {
            return Err(Error::MeshTooLarge(self.cells));
        }
        let units = grid.scale as f64;
        let anchor = polygon[0];
        let node = match port {
            Some(t) => Node::Port(t),
            None => self.unknown((
                ((grid.origin[0] + anchor[0]) as f64 + centre[0]) / units,
                ((grid.origin[1] + anchor[1]) as f64 + centre[1]) / units,
            )),
        };
        let mut a = *polygon.last().unwrap();
        for &b in polygon {
            if a != b {
                let normal = [(b[1] - a[1]) as f64 / units, (a[0] - b[0]) as f64 / units];
                let length = normal[0].hypot(normal[1]);
                let unit = normal.map(|v| v / length);
                let offset = [
                    (a[0] - anchor[0]) as f64 - centre[0],
                    (a[1] - anchor[1]) as f64 - centre[1],
                ];
                let depth = (offset[0] * unit[0] + offset[1] * unit[1]) / units;
                if let Node::Unknown(k) = node {
                    let weight = length * depth;
                    self.metric[k][0] += weight * unit[0] * unit[0];
                    self.metric[k][1] += weight * unit[0] * unit[1];
                    self.metric[k][2] += weight * unit[1] * unit[1];
                }
                if let Some(p) = edges.iter().find(|p| p.covers(grid, a, b)) {
                    self.contact(node, p.terminal, length / depth, normal)?;
                } else {
                    let side = if a[0] == b[0] {
                        Some(if a[0] == 0 { WEST } else { EAST })
                    } else if a[1] == b[1] && a[1] == 0 {
                        Some(SOUTH)
                    } else if a[1] == b[1] && a[1] == grid.size[1] {
                        Some(NORTH)
                    } else {
                        None
                    };
                    if let Some(side) = side {
                        faces[side].push(Opening {
                            node,
                            length,
                            depth,
                        });
                    }
                }
            }
            a = b;
        }
        Ok(())
    }

    /// Fit the two components of the gradient to face-normal voltage
    /// differences, weighting by face length and sampling distance. An
    /// insulated face contributes a zero normal derivative. On rectangular
    /// cells this recovers the centred two-sided differences on each axis.
    pub(super) fn current_density(&self, x: &[f64], v: &[f64]) -> Vec<[f64; 2]> {
        let mut density = vec![[0.0; 2]; self.centres.len()];
        for c in &self.contacts {
            let drop = x[c.cell] - v[c.terminal];
            for d in 0..2 {
                density[c.cell][d] += c.normal[d] * drop;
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
) -> Result<Mesh, Error> {
    let [xs, ys] = grid_axes(conductor, control)?;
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
            cuts.sort_unstable_by_key(|s| {
                2 * i128::from(s.a.y) + s.slope() * i128::from(x.lo + x.hi - 2 * s.a.x)
            });
            cuts
        })
        .collect();
    let mut mesh = Mesh {
        sheet_conductance: 1.0 / conductor.sheet_resistance,
        ..Mesh::default()
    };
    let mut touched = vec![false; conductor.terminals.len()];
    let mut north = vec![Vec::new(); xs.iter().map(|x| x.parts).sum()];
    let mut faces: [Vec<Opening>; 4] = Default::default();
    let (mut polygon, mut scratch) = (Vec::new(), Vec::new());
    let mut east = Vec::new();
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
                for column in x.steps() {
                    let grid = GridCell::new(column, row);
                    for f in &mut faces {
                        f.clear();
                    }
                    for band in grid.reachable(cuts.as_chunks::<2>().0) {
                        grid.polygon(band, &mut polygon, &mut scratch);
                        let Some(c) = centroid(&polygon) else {
                            continue;
                        };
                        if let (Some(t), Some(other)) = (port, overlap) {
                            return Err(conflict(t, other));
                        }
                        if let Some(t) = port {
                            touched[t] = true;
                        }
                        mesh.add_polygon(&polygon, &grid, c, port, &edges, &mut faces)?;
                    }
                    mesh.stitch(&east, &faces[WEST], EAST)?;
                    mesh.stitch(&north[i], &faces[SOUTH], NORTH)?;
                    std::mem::swap(&mut east, &mut faces[EAST]);
                    std::mem::swap(&mut north[i], &mut faces[NORTH]);
                    i += 1;
                }
            }
        }
    }
    for (t, p) in conductor.terminals.iter().enumerate() {
        if matches!(p.shape, TerminalShape::Rect { .. }) && !touched[t] {
            return Err(Error::TerminalOutsideConductor(t));
        }
    }
    Ok(mesh)
}
