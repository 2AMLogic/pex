//! Multi-terminal sheet resistance of one Manhattan conductor layer.
//!
//! # Physics
//!
//! A thin conductor of sheet resistance `R_sq` (ohms per square) carrying a
//! direct current obeys the two-dimensional Laplace equation
//!
//! ```text
//!   div( grad V ) = 0,        J = -(1 / R_sq) grad V        (sheet current, A/m)
//! ```
//!
//! with `V` prescribed on every terminal (equipotential contact) and
//! `J . n = 0` on every insulated edge, the outer boundary and every slot.
//! The sheet conductance `1 / R_sq` is a constant factor, so the solve runs
//! with `R_sq = 1` and every conductance is scaled by `1 / R_sq` at the end.
//!
//! Coordinates are integers in any unit the caller keeps consistent; the
//! extracted resistances depend on coordinate ratios alone, and the sheet
//! current density of a [`Field`] is per coordinate unit of width.
//!
//! # Discretisation
//!
//! The conductor is covered by a rectilinear finite-volume mesh: every
//! x coordinate and y coordinate of an outline, hole or contact edge is a
//! grid line, and a cell conducts when its centre lies in the outline and in
//! no hole. The grid lines of the input never move under refinement, only new
//! ones are inserted, so holes and contacts are reproduced exactly on every
//! mesh. Each conducting cell is one node of a resistor network (the
//! cell-centred finite-volume scheme, Patankar, *Numerical Heat Transfer and
//! Fluid Flow*, Hemisphere 1980, chapter 3): two cells sharing a face of
//! length `f`, with depths `d_a` and `d_b` normal to the face, are joined
//! through their two half cells in series,
//!
//! ```text
//!   g = 2 f / ((d_a + d_b) R_sq).                    (1)
//! ```
//!
//! and an edge terminal is joined to each cell touching it through the half
//! cell between the cell centre and the contact,
//!
//! ```text
//!   g_contact = (contact length) / (d / 2) / R_sq.   (2)
//! ```
//!
//! A rectangle terminal is a patch of contact metal: its cells are one
//! equipotential node, and (2) joins it to the cells across its edge. Two
//! patches that touch are one node as well, so rectangle terminals whose
//! cells share a face are an [`Error::OverlappingTerminals`], never two
//! nodes joined by a finite conductance. With (2) a bar of length `L` and
//! width `W` between two full-width edge terminals is an exact series chain
//! worth `R_sq * L / W`, whatever the mesh.
//!
//! # Solve
//!
//! For each terminal `t` the others are held at 0 V and `t` at 1 V. The
//! interior potentials solve the SPD system `G x = -B e_t`, where `G` is the
//! conductance matrix of the interior cells and `B` their coupling to the
//! terminals, by the Jacobi-preconditioned conjugate gradient method
//! (Hestenes and Stiefel, *Methods of conjugate gradients for solving linear
//! systems*, J. Res. NBS 49 (1952) 409-436). The terminal currents of that
//! excitation are column `t` of the nodal conductance matrix
//!
//! ```text
//!   Y = D - B^T G^-1 B                               (3)
//! ```
//!
//! the Schur complement of the discretised network, in siemens. A branch
//! conductance between terminals `i` and `j` is `-Y[i][j]`, which is
//! non-negative for a resistor network. Raw solver noise is removed within
//! `passivity_tolerance` (relative to the largest diagonal): the matrix is
//! symmetrised, off-diagonal entries are clamped at zero and each diagonal is
//! recomputed as the negative row sum, so the returned matrix is exactly a
//! nodal conductance matrix (symmetric, zero row sums, non-negative branch
//! conductances). A larger violation, or a nonconverged solve, is an error.
//!
//! With the other terminals floating, the pairwise effective resistance is
//!
//! ```text
//!   R[i][j] = (e_i - e_j)^T Y^+ (e_i - e_j),          (4)
//! ```
//!
//! evaluated as the SPD system `(Y + a * 1 1^T) v = e_i - e_j` with
//! `a` the mean diagonal, whose solution has zero mean and so is `Y^+`
//! applied to the right-hand side.
//!
//! # Benchmarks
//!
//! The 90 degree bend of equal-width legs `w` has resistance
//! `R_sq * (l1 + l2 + 0.559 w) / w`, where `l1` and `l2` are the straight
//! legs measured from the terminals to the reference planes through the inner
//! corner: the corner square left over contributes 0.559 squares rather than
//! one, because the current cuts the inside of the bend. The conformal
//! mapping treatment of bends in thin-film patterns is P. M. Hall,
//! *Resistance calculations for thin film patterns*, Thin Solid Films 1(4)
//! (1968) 277-295, doi:10.1016/0040-6090(68)90046-1. `pex/tests/resistance.rs`
//! cites the geometry, the terminal placement and the measured values.
//!
//! With the default solver (relative residual 1e-12, Jacobi preconditioning)
//! and `R_sq = 0.03` ohm per square, `cargo test --test resistance --
//! --nocapture` reproduces:
//!
//! | Case | Geometry (µm) | Mesh (µm) | Result |
//! |------|---------------|-----------|--------|
//! | Bar | 100 by 5, full-width edge ends | any | `R_sq * 20` to 1e-9 |
//! | Bend | legs 50 by 10, see the tests | 1, 0.5, 0.25 | 0.5749, 0.5651, 0.5612 squares |
//! | Slotted strap | 40 by 10, two 20 by 1 slots | 1, tips 1/2, 1/4, 1/8 | 4.5455, 4.5332, 4.5281, 4.5261 squares |
//!
//! The slotted strap lies between the slot-free strap (4 squares) and the
//! strap with through slots (5 squares), and its peak sheet current density
//! sits in the cells touching the slot tips, 1.23 and 1.49 times the largest
//! density elsewhere on the last two meshes.

use std::fmt;

const COORDINATE_LIMIT: i64 = 1 << 40;

/// Largest refined mesh this build assembles.
const MAX_CELLS: usize = 8_000_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Point {
    pub x: i64,
    pub y: i64,
}

impl Point {
    pub const fn new(x: i64, y: i64) -> Self {
        Self { x, y }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TerminalShape {
    /// A segment lying on the conductor boundary, held at the terminal
    /// potential through the half cell next to it.
    Edge { start: Point, end: Point },
    /// An axis-aligned rectangle. The conducting cells inside it are one
    /// equipotential node. Two rectangle terminals may not touch: patches
    /// of contact metal whose cells share a face are one node, so that is
    /// an [`Error::OverlappingTerminals`], whatever the mesh.
    Rect { min: Point, max: Point },
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Terminal {
    pub name: String,
    pub shape: TerminalShape,
}

impl Terminal {
    pub fn edge(name: impl Into<String>, start: Point, end: Point) -> Self {
        Self {
            name: name.into(),
            shape: TerminalShape::Edge { start, end },
        }
    }

    pub fn rect(name: impl Into<String>, min: Point, max: Point) -> Self {
        Self {
            name: name.into(),
            shape: TerminalShape::Rect { min, max },
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Conductor {
    /// Sheet resistance in ohms per square.
    pub sheet_resistance: f64,
    /// Closed Manhattan polygon of the conductor, either orientation.
    pub outline: Vec<Point>,
    /// Manhattan polygons strictly inside the outline, cut out of it.
    pub holes: Vec<Vec<Point>>,
    /// At least two, in the order the results are indexed by.
    pub terminals: Vec<Terminal>,
}

/// How finely one window of the conductor is meshed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RefineRegion {
    pub min: Point,
    pub max: Point,
    /// No refined cell over a base interval that overlaps this window is
    /// wider than this, in coordinate units.
    pub max_cell: f64,
}

impl RefineRegion {
    pub const fn new(min: Point, max: Point, max_cell: f64) -> Self {
        Self { min, max, max_cell }
    }
}

/// Mesh refinement. The base intervals are those between consecutive grid
/// lines of the input, the edges of the refinement windows included; each is
/// cut into `ceil(span / max_cell)` equal parts, the smallest `max_cell` of
/// the windows it lies in winning.
#[derive(Debug, Clone, PartialEq)]
pub struct MeshControl {
    /// Largest refined cell edge anywhere, in coordinate units; infinite
    /// leaves the base mesh alone.
    pub max_cell: f64,
    /// Windows meshed further.
    pub regions: Vec<RefineRegion>,
}

impl Default for MeshControl {
    fn default() -> Self {
        Self {
            max_cell: f64::INFINITY,
            regions: Vec::new(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Solver {
    /// Conjugate gradient stop: relative residual norm, against the initial
    /// residual.
    pub tolerance: f64,
    /// Iteration cap; `None` allows 100 plus twenty per unknown cell.
    pub max_iterations: Option<usize>,
    /// Largest positive off-diagonal entry accepted as solver noise and
    /// clamped, relative to the largest diagonal of the nodal matrix.
    pub passivity_tolerance: f64,
}

impl Default for Solver {
    fn default() -> Self {
        Self {
            tolerance: 1e-12,
            max_iterations: None,
            passivity_tolerance: 1e-9,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `sheet_resistance` is not finite and strictly positive.
    SheetResistance(f64),
    /// A coordinate exceeds `2^40` in magnitude, at vertex `index`.
    CoordinateOutOfRange {
        index: usize,
        value: i64,
    },
    /// Fewer than four vertices, a repeated vertex or a zero-length edge, at
    /// vertex `index`; `hole` names the hole for a hole polygon.
    DegeneratePolygon {
        hole: Option<usize>,
        index: usize,
    },
    /// Edge `index` of the outline, or of hole `hole`, is not axis-aligned.
    NonManhattanEdge {
        hole: Option<usize>,
        index: usize,
    },
    /// Two outline edges that are not neighbours meet; `first` and `second`
    /// are their indices.
    SelfIntersecting {
        first: usize,
        second: usize,
    },
    /// Hole `hole` touches the outline or another hole.
    HoleTouchesBoundary {
        hole: usize,
    },
    BlankTerminalName(usize),
    DuplicateTerminal {
        index: usize,
    },
    TooFewTerminals(usize),
    /// The edge of terminal `0` is not a horizontal or vertical segment of
    /// positive length.
    NonManhattanTerminal(usize),
    /// The edge of terminal `0` is not on the conductor boundary.
    TerminalOffBoundary(usize),
    /// The rectangle of terminal `0` contains no conducting cell.
    TerminalOutsideConductor(usize),
    /// Terminals `0` and `1` impose two potentials on one node: they share
    /// a cell or a cell face, an edge face of one lies in the rectangle of
    /// the other, or conducting cells of their two rectangles share a face,
    /// since touching patches of contact metal are one node. The indices
    /// are in ascending order.
    OverlappingTerminals(usize, usize),
    /// A `max_cell` is not positive, a window is empty or a coordinate is
    /// out of range.
    InvalidMesh,
    /// The refined mesh has `0` cells, above what this build assembles.
    MeshTooLarge(usize),
    /// Conjugate gradient used `iterations` for terminal `terminal` and
    /// stopped at relative residual `residual`.
    NoConvergence {
        terminal: String,
        iterations: usize,
        residual: f64,
    },
    /// No conducting cell joins two groups of terminals, so the nodal
    /// conductance matrix has no inverse on the terminals. Rectangle
    /// terminals that touch are an [`Error::OverlappingTerminals`] instead,
    /// reported before the solve.
    UncoupledTerminals,
    /// The raw Schur complement has `G[row][column] = value` positive,
    /// beyond the solver `tolerance`.
    PassivityViolation {
        row: usize,
        column: usize,
        value: f64,
        tolerance: f64,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SheetResistance(r) => {
                write!(f, "sheet resistance must be finite and positive, got {r}")
            }
            Self::CoordinateOutOfRange { index, value } => write!(
                f,
                "coordinate {value} at index {index} exceeds the +/-2^40 limit"
            ),
            Self::DegeneratePolygon { hole, index } => write!(
                f,
                "polygon {} has a degenerate vertex at index {index}",
                hole.map(|h| format!("of hole {h}"))
                    .unwrap_or_else(|| "outline".into())
            ),
            Self::NonManhattanEdge { hole, index } => write!(
                f,
                "edge {index} of the {} is not axis-aligned",
                hole.map(|h| format!("hole {h}"))
                    .unwrap_or_else(|| "outline".into())
            ),
            Self::SelfIntersecting { first, second } => {
                write!(f, "outline edges {first} and {second} cross or touch")
            }
            Self::HoleTouchesBoundary { hole } => {
                write!(f, "hole {hole} touches the outline or another hole")
            }
            Self::BlankTerminalName(i) => write!(f, "terminal {i} has an empty name"),
            Self::DuplicateTerminal { index } => {
                write!(f, "terminal {index} repeats an earlier name")
            }
            Self::TooFewTerminals(n) => write!(f, "{n} terminals, at least two are needed"),
            Self::NonManhattanTerminal(i) => {
                write!(f, "edge of terminal {i} is not horizontal or vertical")
            }
            Self::TerminalOffBoundary(i) => {
                write!(f, "edge of terminal {i} is not on the conductor boundary")
            }
            Self::TerminalOutsideConductor(i) => {
                write!(f, "rectangle of terminal {i} contains no conducting cell")
            }
            Self::OverlappingTerminals(a, b) => {
                write!(
                    f,
                    "terminals {a} and {b} touch the same cell or cells sharing a face"
                )
            }
            Self::InvalidMesh => write!(
                f,
                "a max_cell is not positive, a refinement window is empty or a coordinate \
                 is out of range"
            ),
            Self::MeshTooLarge(cells) => {
                write!(
                    f,
                    "the refined mesh has {cells} cells, above the limit of {MAX_CELLS}"
                )
            }
            Self::NoConvergence {
                terminal,
                iterations,
                residual,
            } => write!(
                f,
                "conjugate gradient stopped after {iterations} iterations for terminal \
                 `{terminal}` with relative residual {residual:e}"
            ),
            Self::UncoupledTerminals => {
                write!(f, "no conducting cell joins the terminals")
            }
            Self::PassivityViolation {
                row,
                column,
                value,
                tolerance,
            } => write!(
                f,
                "G[{row}][{column}] = {value:e} is positive beyond the solver tolerance \
                 {tolerance:e}"
            ),
        }
    }
}

impl std::error::Error for Error {}

/// One branch of the SPICE resistor network equivalent to the nodal
/// conductance matrix, between terminals `a` and `b`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResistorEdge {
    pub a: usize,
    pub b: usize,
    /// `-Y[a][b]`, in siemens; always positive.
    pub conductance: f64,
    /// `1 / conductance`, in ohms.
    pub resistance: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Diagnostics {
    /// Conducting cells of the refined mesh.
    pub cells: usize,
    /// Conducting cells outside every rectangle terminal, one potential each.
    pub unknowns: usize,
    /// Conjugate gradient iterations, one per terminal excitation.
    pub iterations: Vec<usize>,
    /// Final relative residual, one per terminal excitation.
    pub residuals: Vec<f64>,
    /// Largest `|Y[i][j] - Y[j][i]|` of the raw Schur complement, in siemens.
    pub symmetry_error: f64,
    /// Largest change the passivity enforcement made to an off-diagonal
    /// entry, in siemens.
    pub passivity_correction: f64,
    /// Largest absolute row sum of the raw Schur complement, in siemens.
    pub row_sum_error: f64,
}

/// The solved potentials and sheet currents for one set of terminal voltages.
#[derive(Debug, Clone, PartialEq)]
pub struct Field {
    /// Potential of each unknown cell, in volts.
    pub potential: Vec<f64>,
    /// Sheet current density `-(1 / R_sq) grad V` at each unknown cell, as
    /// `(x, y)` amperes per coordinate unit of width.
    pub current_density: Vec<[f64; 2]>,
    /// Current entering each terminal, in amperes.
    pub terminal_current: Vec<f64>,
}

/// Result of [`extract`].
#[derive(Debug, Clone)]
pub struct Extraction {
    /// Terminal names, the order of every matrix and vector below.
    pub terminals: Vec<String>,
    /// Terminal nodal conductance matrix, row-major, in siemens.
    pub conductance: Vec<f64>,
    /// Effective resistance between each pair of terminals with the others
    /// floating, row-major, in ohms; the diagonal is zero.
    pub effective_resistance: Vec<f64>,
    /// SPICE resistor network, one edge per positive branch conductance.
    pub edges: Vec<ResistorEdge>,
    pub diagnostics: Diagnostics,
    mesh: Mesh,
    solver: Solver,
}

impl Extraction {
    pub fn terminal_count(&self) -> usize {
        self.terminals.len()
    }

    pub fn conductance_at(&self, row: usize, column: usize) -> f64 {
        self.conductance[row * self.terminal_count() + column]
    }

    pub fn effective_resistance_at(&self, row: usize, column: usize) -> f64 {
        self.effective_resistance[row * self.terminal_count() + column]
    }

    /// Centre of unknown cell `unknown`, in coordinate units.
    pub fn cell_centre(&self, unknown: usize) -> (f64, f64) {
        let i = self.mesh.ci[unknown] as usize;
        let j = self.mesh.cj[unknown] as usize;
        (
            self.mesh.xs[i] + self.mesh.dx[i] / 2.0,
            self.mesh.ys[j] + self.mesh.dy[j] / 2.0,
        )
    }

    /// The potentials and currents under the given terminal voltages, by
    /// linearity of the problem: one more conjugate gradient solve with the
    /// terminal voltages as the excitation.
    ///
    /// # Errors
    ///
    /// [`Error::NoConvergence`] if that solve does not converge.
    ///
    /// # Panics
    ///
    /// Panics if `terminal_voltages` does not have one entry per terminal.
    pub fn field(&self, terminal_voltages: &[f64]) -> Result<Field, Error> {
        assert_eq!(
            terminal_voltages.len(),
            self.terminal_count(),
            "one voltage per terminal"
        );
        let mesh = &self.mesh;
        let mut b = vec![0.0; mesh.unknowns];
        for c in 0..mesh.dir_t.len() {
            b[mesh.dir_k[c] as usize] += mesh.dir_g[c] * terminal_voltages[mesh.dir_t[c] as usize];
        }
        let label: Vec<&str> = self
            .terminals
            .iter()
            .zip(terminal_voltages)
            .filter(|(_, v)| **v != 0.0)
            .map(|(name, _)| name.as_str())
            .collect();
        let potential = solve_interior(&self.mesh, &self.solver, &b, &label.join(","))?.x;
        Ok(Field {
            terminal_current: self.currents(&potential, terminal_voltages),
            current_density: mesh.current_density(&potential, terminal_voltages),
            potential,
        })
    }

    /// Current entering each terminal: `Y v` for terminal voltages `v`.
    fn currents(&self, potential: &[f64], voltages: &[f64]) -> Vec<f64> {
        let mut current = vec![0.0; voltages.len()];
        for (p, k) in potential.iter().zip(0..self.mesh.unknowns) {
            for c in self.mesh.contacts(k) {
                current[c.0 as usize] +=
                    self.mesh.sheet_conductance * c.1 * (voltages[c.0 as usize] - p);
            }
        }
        current
    }
}

impl Field {
    /// The unknown cell with the largest current density, as
    /// `(unknown index, magnitude)`; `(0, 0)` when the field is identically
    /// zero.
    pub fn peak_current_density(&self) -> (usize, f64) {
        let mut peak = (0usize, 0.0f64);
        for (k, j) in self.current_density.iter().enumerate() {
            let magnitude = (j[0] * j[0] + j[1] * j[1]).sqrt();
            if magnitude > peak.1 {
                peak = (k, magnitude);
            }
        }
        peak
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Segment {
    x_lo: i64,
    x_hi: i64,
    y_lo: i64,
    y_hi: i64,
}

impl Segment {
    fn new(a: Point, b: Point) -> Self {
        Self {
            x_lo: a.x.min(b.x),
            x_hi: a.x.max(b.x),
            y_lo: a.y.min(b.y),
            y_hi: a.y.max(b.y),
        }
    }

    fn is_horizontal(&self) -> bool {
        self.y_lo == self.y_hi
    }

    fn contains_point(&self, x: i64, y: i64) -> bool {
        self.x_lo <= x && x <= self.x_hi && self.y_lo <= y && y <= self.y_hi
    }

    /// Whether two axis-aligned segments share at least one point.
    fn meets(&self, other: &Self) -> bool {
        let (h, v) = if self.is_horizontal() {
            (self, other)
        } else {
            (other, self)
        };
        if h.is_horizontal() == v.is_horizontal() {
            return false;
        }
        h.contains_point(v.x_lo, h.y_lo) && v.contains_point(v.x_lo, h.y_lo)
    }
}

fn in_range(x: i64, y: i64) -> bool {
    x.unsigned_abs() <= COORDINATE_LIMIT as u64 && y.unsigned_abs() <= COORDINATE_LIMIT as u64
}

fn check_coordinate(p: Point, index: usize) -> Result<(), Error> {
    if !in_range(p.x, p.y) {
        return Err(Error::CoordinateOutOfRange {
            index,
            value: p.x.wrapping_abs().max(p.y.wrapping_abs()),
        });
    }
    Ok(())
}

fn validate_polygon(points: &[Point], hole: Option<usize>) -> Result<Vec<Segment>, Error> {
    let degenerate = |index| Err(Error::DegeneratePolygon { hole, index });
    if points.len() < 4 {
        return degenerate(points.len());
    }
    let mut vertices = points.to_vec();
    if vertices.first() == vertices.last() {
        vertices.pop();
    }
    if vertices.len() < 4 {
        return degenerate(vertices.len());
    }
    let mut segments = Vec::with_capacity(vertices.len());
    for index in 0..vertices.len() {
        let (a, b) = (vertices[index], vertices[(index + 1) % vertices.len()]);
        check_coordinate(a, index)?;
        if a == b {
            return degenerate(index);
        }
        let segment = Segment::new(a, b);
        if !segment.is_horizontal() && segment.x_lo != segment.x_hi {
            return Err(Error::NonManhattanEdge { hole, index });
        }
        segments.push(segment);
    }
    let count = segments.len();
    for first in 0..count {
        for second in first + 2..count {
            if first == 0 && second == count - 1 {
                continue;
            }
            if segments[first].meets(&segments[second]) {
                return Err(Error::SelfIntersecting { first, second });
            }
        }
    }
    Ok(segments)
}

/// Whether a point is strictly inside a Manhattan polygon. The point is
/// given with both coordinates doubled, `(2 x, 2 y)`, so that a cell centre
/// between two grid lines is an exact integer, and it must not lie on an
/// edge. A ray towards positive x counts the vertical edges it crosses.
fn contains(segments: &[Segment], x2: i64, y2: i64) -> bool {
    segments
        .iter()
        .filter(|s| !s.is_horizontal() && 2 * s.x_lo > x2 && 2 * s.y_lo < y2 && y2 < 2 * s.y_hi)
        .count()
        % 2
        == 1
}

const WEST: usize = 0;
const EAST: usize = 1;
const SOUTH: usize = 2;
const NORTH: usize = 3;

#[derive(Debug, Clone)]
struct Mesh {
    /// Refined grid line coordinates, then the refined cell sizes.
    xs: Vec<f64>,
    ys: Vec<f64>,
    dx: Vec<f64>,
    dy: Vec<f64>,
    ci: Vec<u32>,
    cj: Vec<u32>,
    /// Unknown -> unknown index across each face, `u32::MAX` at an
    /// insulated boundary.
    nbr: Vec<[u32; 4]>,
    /// Conductance across each face, west, east, south, north.
    nbr_g: Vec<[f64; 4]>,
    /// Terminal contacts of each unknown in compressed form: terminals
    /// `dir_t[off[k]..off[k + 1]]` through conductances `dir_g`, across side
    /// `dir_side`, at distance `dir_dist` from the cell centre. A contact is
    /// an edge terminal on the cell boundary or a neighbouring cell of a
    /// rectangle terminal.
    dir_off: Vec<u32>,
    dir_k: Vec<u32>,
    dir_t: Vec<u32>,
    dir_g: Vec<f64>,
    dir_side: Vec<u8>,
    dir_dist: Vec<f64>,
    /// Sum of every conductance at each unknown.
    diag: Vec<f64>,
    unknowns: usize,
    /// Conducting cells of the refined mesh, rectangle terminals included.
    cells: usize,
    sheet_conductance: f64,
}

impl Mesh {
    fn contacts(&self, k: usize) -> impl Iterator<Item = (u32, f64)> + '_ {
        let range = self.dir_off[k] as usize..self.dir_off[k + 1] as usize;
        self.dir_t[range.clone()]
            .iter()
            .copied()
            .zip(self.dir_g[range].iter().copied())
    }

    /// `(Ax)_k`: the current leaving unknown `k` towards every neighbour and
    /// terminal, with unit sheet conductance.
    fn apply(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.unknowns];
        for k in 0..self.unknowns {
            let mut acc = self.diag[k] * x[k];
            for side in WEST..=NORTH {
                let n = self.nbr[k][side];
                if n != u32::MAX {
                    acc -= self.nbr_g[k][side] * x[n as usize];
                }
            }
            y[k] = acc;
        }
        y
    }
}

type Face = (usize, usize, usize);

struct BaseGrid {
    xs: Vec<i64>,
    ys: Vec<i64>,
    /// Base cell -> divisions of its column and its row.
    div_x: Vec<usize>,
    div_y: Vec<usize>,
    inside: Vec<bool>,
    rect: Vec<Option<u32>>,
}

impl BaseGrid {
    fn columns(&self) -> usize {
        self.xs.len() - 1
    }

    fn rows(&self) -> usize {
        self.ys.len() - 1
    }

    fn cell(&self, i: usize, j: usize) -> usize {
        j * self.columns() + i
    }

    /// Base intervals along an axis (`x` when `horizontal`) that tile the
    /// span `lo..hi` of two grid lines.
    fn intervals(&self, horizontal: bool, lo: i64, hi: i64) -> std::ops::Range<usize> {
        let lines = if horizontal { &self.xs } else { &self.ys };
        lines.partition_point(|l| *l < lo)..lines.partition_point(|l| *l <= hi).saturating_sub(1)
    }
}

fn validate_conductor(conductor: &Conductor) -> Result<(Vec<Segment>, Vec<Vec<Segment>>), Error> {
    if !(conductor.sheet_resistance.is_finite() && conductor.sheet_resistance > 0.0) {
        return Err(Error::SheetResistance(conductor.sheet_resistance));
    }
    let outline = validate_polygon(&conductor.outline, None)?;
    let mut holes: Vec<Vec<Segment>> = Vec::with_capacity(conductor.holes.len());
    for (h, hole) in conductor.holes.iter().enumerate() {
        let segments = validate_polygon(hole, Some(h))?;
        for vertex in hole {
            if !contains(&outline, 2 * vertex.x, 2 * vertex.y) {
                return Err(Error::HoleTouchesBoundary { hole: h });
            }
        }
        if outline.iter().any(|o| segments.iter().any(|s| o.meets(s))) {
            return Err(Error::HoleTouchesBoundary { hole: h });
        }
        for (o, other) in holes.iter().enumerate() {
            let outer = &conductor.holes[o];
            if segments.iter().any(|s| other.iter().any(|t| s.meets(t)))
                || outer.iter().any(|p| contains(&segments, 2 * p.x, 2 * p.y))
                || contains(other, 2 * hole[0].x, 2 * hole[0].y)
            {
                return Err(Error::HoleTouchesBoundary { hole: h });
            }
        }
        holes.push(segments);
    }
    Ok((outline, holes))
}

fn is_max_cell(max_cell: f64) -> bool {
    max_cell > 0.0 && !max_cell.is_nan()
}

fn check_mesh_control(mesh: &MeshControl) -> Result<(), Error> {
    let bad_region = mesh.regions.iter().any(|r| {
        !is_max_cell(r.max_cell)
            || r.min.x >= r.max.x
            || r.min.y >= r.max.y
            || !in_range(r.min.x, r.min.y)
            || !in_range(r.max.x, r.max.y)
    });
    if !is_max_cell(mesh.max_cell) || bad_region {
        return Err(Error::InvalidMesh);
    }
    Ok(())
}

/// Parts into which a base interval of `span` is cut for a largest cell
/// `max_cell`, never more than [`MAX_CELLS`].
fn divisions(span: i64, max_cell: f64) -> usize {
    if !max_cell.is_finite() {
        return 1;
    }
    let ratio = span as f64 / max_cell;
    ((ratio - 1e-9 * ratio.max(1.0)).ceil().max(1.0) as usize).min(MAX_CELLS)
}

fn check_terminals(terminals: &[Terminal]) -> Result<(), Error> {
    if terminals.len() < 2 {
        return Err(Error::TooFewTerminals(terminals.len()));
    }
    for (t, terminal) in terminals.iter().enumerate() {
        if terminal.name.trim().is_empty() {
            return Err(Error::BlankTerminalName(t));
        }
        if terminals[..t].iter().any(|o| o.name == terminal.name) {
            return Err(Error::DuplicateTerminal { index: t });
        }
        match terminal.shape {
            TerminalShape::Edge { start, end } => {
                check_coordinate(start, t)?;
                check_coordinate(end, t)?;
            }
            TerminalShape::Rect { min, max } => {
                check_coordinate(min, t)?;
                check_coordinate(max, t)?;
            }
        }
    }
    Ok(())
}

/// The span of a terminal edge along its axis, `None` unless the two points
/// differ in exactly one coordinate.
fn edge_span(terminal: &Terminal) -> Option<(bool, i64, i64, i64)> {
    let TerminalShape::Edge { start, end } = terminal.shape else {
        return None;
    };
    let horizontal = start.y == end.y && start.x != end.x;
    let vertical = start.x == end.x && start.y != end.y;
    if horizontal {
        Some((true, start.y, start.x.min(end.x), start.x.max(end.x)))
    } else if vertical {
        Some((false, start.x, start.y.min(end.y), start.y.max(end.y)))
    } else {
        None
    }
}

fn build_base(
    conductor: &Conductor,
    outline: &[Segment],
    holes: &[Vec<Segment>],
    mesh: &MeshControl,
) -> Result<(BaseGrid, Vec<Vec<Face>>), Error> {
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
    let columns = xs.len() - 1;
    let rows = ys.len() - 1;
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
    let mut inside = vec![false; columns * rows];
    for j in 0..rows {
        for i in 0..columns {
            let (x2, y2) = (xs[i] + xs[i + 1], ys[j] + ys[j + 1]);
            inside[j * columns + i] =
                contains(outline, x2, y2) && !holes.iter().any(|h| contains(h, x2, y2));
        }
    }
    let mut base = BaseGrid {
        xs,
        ys,
        div_x,
        div_y,
        inside,
        rect: vec![None; columns * rows],
    };
    let faces = assign_terminals(conductor, &mut base)?;
    Ok((base, faces))
}

fn base_intervals(lines: &[i64], lo: i64, hi: i64) -> std::ops::Range<usize> {
    lines.partition_point(|l| *l < lo)..lines.partition_point(|l| *l <= hi).saturating_sub(1)
}

/// Registers the cells and faces of every terminal. Returns, per terminal,
/// the base faces `(column, row, side)` through which an edge terminal
/// touches the conductor; empty for a rectangle terminal.
///
/// Two terminals conflict when they impose two potentials on one place: the
/// same cell face, an edge face of a cell inside the other's rectangle, or
/// two cells of different rectangles sharing a face, since touching
/// patches of contact metal are one node. The shared-face rule runs on the
/// base grid, whose lines include every rectangle edge, so refinement
/// never changes its verdict. Two edge terminals on different faces of one
/// cell are a valid direct coupling and are kept.
fn assign_terminals(conductor: &Conductor, base: &mut BaseGrid) -> Result<Vec<Vec<Face>>, Error> {
    let conflict = |s: u32, t: u32| {
        Err(Error::OverlappingTerminals(
            s.min(t) as usize,
            s.max(t) as usize,
        ))
    };
    let mut face_of: std::collections::HashMap<(usize, usize), u32> =
        std::collections::HashMap::new();
    let mut edge_cells: std::collections::HashMap<usize, Vec<u32>> =
        std::collections::HashMap::new();
    let mut faces = vec![Vec::new(); conductor.terminals.len()];
    for (index, terminal) in conductor.terminals.iter().enumerate() {
        let t = index as u32;
        let TerminalShape::Edge { .. } = terminal.shape else {
            continue;
        };
        let Some((horizontal, fixed, lo, hi)) = edge_span(terminal) else {
            return Err(Error::NonManhattanTerminal(index));
        };
        let across = if horizontal { &base.ys } else { &base.xs };
        let at = across.partition_point(|l| *l < fixed);
        let on_grid = at < across.len() && across[at] == fixed;
        let span = if horizontal {
            base.intervals(true, lo, hi)
        } else {
            base.intervals(false, lo, hi)
        };
        let count = span.clone().count();
        for a in span {
            let cell = |o: usize| {
                base.cell(
                    if horizontal { a } else { o },
                    if horizontal { o } else { a },
                )
            };
            let (c, side) = match (
                at >= 1 && base.inside[cell(at - 1)],
                on_grid && at < across.len() - 1 && base.inside[cell(at)],
            ) {
                (true, false) => (cell(at - 1), if horizontal { NORTH } else { EAST }),
                (false, true) => (cell(at), if horizontal { SOUTH } else { WEST }),
                _ => return Err(Error::TerminalOffBoundary(index)),
            };
            let (i, j) = (c % base.columns(), c / base.columns());
            let key = (c, side);
            match face_of.get(&key) {
                Some(&s) if s != t => return conflict(s, t),
                Some(_) => {}
                None => {
                    face_of.insert(key, t);
                    edge_cells.entry(c).or_default().push(t);
                }
            }
            faces[index].push((i, j, side));
        }
        if count == 0 {
            return Err(Error::TerminalOffBoundary(index));
        }
    }
    for (index, terminal) in conductor.terminals.iter().enumerate() {
        let TerminalShape::Rect { min, max } = terminal.shape else {
            continue;
        };
        let t = index as u32;
        let mut count = 0usize;
        for i in base.intervals(true, min.x, max.x) {
            for j in base.intervals(false, min.y, max.y) {
                let cell = base.cell(i, j);
                if !base.inside[cell] {
                    continue;
                }
                if let Some(s) = base.rect[cell] {
                    return conflict(s, t);
                }
                if let Some(s) = edge_cells.get(&cell).and_then(|v| v.first()) {
                    return conflict(*s, t);
                }
                base.rect[cell] = Some(t);
                count += 1;
            }
        }
        if count == 0 {
            return Err(Error::TerminalOutsideConductor(index));
        }
    }
    let (columns, rows) = (base.columns(), base.rows());
    for j in 0..rows {
        for i in 0..columns {
            let Some(s) = base.rect[base.cell(i, j)] else {
                continue;
            };
            for (u, v) in [(i + 1, j), (i, j + 1)] {
                if u == columns || v == rows {
                    continue;
                }
                match base.rect[base.cell(u, v)] {
                    Some(t) if t != s => return conflict(s, t),
                    _ => {}
                }
            }
        }
    }
    Ok(faces)
}

/// Refined lines of one axis: the coordinates, the cell sizes, the base
/// interval of each cell and the first refined cell of each base interval.
fn refined_lines(lines: &[i64], divisions: &[usize]) -> (Vec<f64>, Vec<f64>, Vec<u32>, Vec<u32>) {
    let cells: usize = divisions.iter().sum();
    let mut coordinates = Vec::with_capacity(cells + 1);
    let mut sizes = Vec::with_capacity(cells);
    let mut owner = Vec::with_capacity(cells);
    let mut first = Vec::with_capacity(divisions.len() + 1);
    for (i, &d) in divisions.iter().enumerate() {
        first.push(coordinates.len() as u32);
        let span = (lines[i + 1] - lines[i]) as f64;
        for k in 0..d {
            coordinates.push(lines[i] as f64 + span * k as f64 / d as f64);
            sizes.push(span / d as f64);
            owner.push(i as u32);
        }
    }
    coordinates.push(lines[lines.len() - 1] as f64);
    first.push(coordinates.len() as u32 - 1);
    (coordinates, sizes, owner, first)
}

/// A terminal `1` joined to unknown `0` through conductance `2` across
/// side `3`, sampled `4` from the cell centre.
type Contact = (usize, u32, f64, u8, f64);

fn build_mesh(base: &BaseGrid, faces: &[Vec<Face>], sheet_resistance: f64) -> Result<Mesh, Error> {
    let (xs, dx, base_i, first_i) = refined_lines(&base.xs, &base.div_x);
    let (ys, dy, base_j, first_j) = refined_lines(&base.ys, &base.div_y);
    let (nx, ny) = (dx.len(), dy.len());
    let mut state = vec![-1i32; nx * ny];
    let mut unknowns = 0usize;
    let mut cells = 0usize;
    for j in 0..ny {
        for i in 0..nx {
            let b = base.cell(base_i[i] as usize, base_j[j] as usize);
            if base.inside[b] {
                cells += 1;
                state[j * nx + i] = match base.rect[b] {
                    None => {
                        unknowns += 1;
                        (unknowns - 1) as i32
                    }
                    Some(t) => -2 - t as i32,
                };
            }
        }
    }

    let mut ci = vec![0u32; unknowns];
    let mut cj = vec![0u32; unknowns];
    let mut nbr = vec![[u32::MAX; 4]; unknowns];
    let mut nbr_g = vec![[0.0; 4]; unknowns];
    let mut contacts: Vec<Contact> = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            if state[j * nx + i] < 0 {
                continue;
            }
            let k = state[j * nx + i] as usize;
            ci[k] = i as u32;
            cj[k] = j as u32;
            for (side, (di, dj)) in [(-1i64, 0i64), (1, 0), (0, -1), (0, 1)]
                .into_iter()
                .enumerate()
            {
                let (u, v) = (i as i64 + di, j as i64 + dj);
                if !(0..nx as i64).contains(&u) || !(0..ny as i64).contains(&v) {
                    continue;
                }
                let (u, v) = (u as usize, v as usize);
                let other = state[v * nx + u];
                if other == -1 {
                    continue;
                }
                let (f, d_a, d_b) = if dj == 0 {
                    (dy[j], dx[i], dx[u])
                } else {
                    (dx[i], dy[j], dy[v])
                };
                if other >= 0 {
                    nbr[k][side] = other as u32;
                    nbr_g[k][side] = 2.0 * f / (d_a + d_b);
                } else {
                    contacts.push((k, (-2 - other) as u32, 2.0 * f / d_a, side as u8, d_a / 2.0));
                }
            }
        }
    }
    for (t, mine) in faces.iter().enumerate() {
        for &(i, j, side) in mine {
            let (columns, rows) = match side {
                WEST => (first_i[i]..first_i[i] + 1, first_j[j]..first_j[j + 1]),
                EAST => (
                    first_i[i + 1] - 1..first_i[i + 1],
                    first_j[j]..first_j[j + 1],
                ),
                SOUTH => (first_i[i]..first_i[i + 1], first_j[j]..first_j[j] + 1),
                _ => (
                    first_i[i]..first_i[i + 1],
                    first_j[j + 1] - 1..first_j[j + 1],
                ),
            };
            for v in rows {
                for u in columns.clone() {
                    let k = state[v as usize * nx + u as usize];
                    debug_assert!(k >= 0);
                    let (g, half) = match side {
                        WEST | EAST => (
                            dy[v as usize] / (dx[u as usize] / 2.0),
                            dx[u as usize] / 2.0,
                        ),
                        _ => (
                            dx[u as usize] / (dy[v as usize] / 2.0),
                            dy[v as usize] / 2.0,
                        ),
                    };
                    contacts.push((k as usize, t as u32, g, side as u8, half));
                }
            }
        }
    }
    contacts.sort_unstable_by_key(|c| c.0);
    let mut dir_off = vec![0u32; unknowns + 1];
    for c in &contacts {
        dir_off[c.0 + 1] += 1;
    }
    for k in 0..unknowns {
        dir_off[k + 1] += dir_off[k];
    }
    let mut diag: Vec<f64> = nbr_g.iter().map(|g| g.iter().sum()).collect();
    for (k, g) in contacts.iter().map(|c| (c.0, c.2)) {
        diag[k] += g;
    }
    Ok(Mesh {
        xs,
        ys,
        dx,
        dy,
        ci,
        cj,
        nbr,
        nbr_g,
        dir_off,
        dir_k: contacts.iter().map(|c| c.0 as u32).collect(),
        dir_t: contacts.iter().map(|c| c.1).collect(),
        dir_g: contacts.iter().map(|c| c.2).collect(),
        dir_side: contacts.iter().map(|c| c.3).collect(),
        dir_dist: contacts.iter().map(|c| c.4).collect(),
        diag,
        unknowns,
        cells,
        sheet_conductance: 1.0 / sheet_resistance,
    })
}

impl Mesh {
    /// Sheet current density of every unknown for cell potentials `x` and
    /// terminal voltages `v`, in amperes per coordinate unit. Each side of a
    /// cell samples the neighbouring cell centre, the terminal across a
    /// contact, or the cell itself across an insulated boundary.
    fn current_density(&self, x: &[f64], v: &[f64]) -> Vec<[f64; 2]> {
        let mut density = vec![[0.0; 2]; self.unknowns];
        for k in 0..self.unknowns {
            let (i, j) = (self.ci[k] as usize, self.cj[k] as usize);
            let (d_x, d_y) = (self.dx[i] / 2.0, self.dy[j] / 2.0);
            let mut sample = [(x[k], d_x), (x[k], d_x), (x[k], d_y), (x[k], d_y)];
            for side in WEST..=NORTH {
                let n = self.nbr[k][side];
                if n != u32::MAX {
                    let m = n as usize;
                    let d = match side {
                        WEST | EAST => (self.dx[i] + self.dx[self.ci[m] as usize]) / 2.0,
                        _ => (self.dy[j] + self.dy[self.cj[m] as usize]) / 2.0,
                    };
                    sample[side] = (x[m], d);
                }
            }
            for c in self.dir_off[k] as usize..self.dir_off[k + 1] as usize {
                sample[self.dir_side[c] as usize] = (v[self.dir_t[c] as usize], self.dir_dist[c]);
            }
            density[k] = [
                self.sheet_conductance * (sample[WEST].0 - sample[EAST].0)
                    / (sample[WEST].1 + sample[EAST].1),
                self.sheet_conductance * (sample[SOUTH].0 - sample[NORTH].0)
                    / (sample[SOUTH].1 + sample[NORTH].1),
            ];
        }
        density
    }
}

struct Converged {
    x: Vec<f64>,
    iterations: usize,
    residual: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

/// Jacobi-preconditioned conjugate gradient for the SPD system given by
/// `apply`, starting from zero. `inverse` holds the reciprocals of the
/// diagonal. Stops when the residual norm is within `tolerance` of the
/// initial one; the error is `(iterations, relative residual)` otherwise.
fn pcg(
    tolerance: f64,
    max_iterations: usize,
    inverse: &[f64],
    b: &[f64],
    apply: impl Fn(&[f64]) -> Vec<f64>,
) -> Result<Converged, (usize, f64)> {
    let n = b.len();
    let mut x = vec![0.0; n];
    let b_norm = norm(b);
    if b_norm == 0.0 {
        return Ok(Converged {
            x,
            iterations: 0,
            residual: 0.0,
        });
    }
    let mut r = b.to_vec();
    let mut z: Vec<f64> = r.iter().zip(inverse).map(|(r, d)| r * d).collect();
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    let mut iterations = 0;
    loop {
        let residual = norm(&r) / b_norm;
        if residual <= tolerance {
            return Ok(Converged {
                x,
                iterations,
                residual,
            });
        }
        if iterations >= max_iterations {
            return Err((iterations, residual));
        }
        let ap = apply(&p);
        let p_ap = dot(&p, &ap);
        if p_ap.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
            return Err((iterations, residual));
        }
        let alpha = rz / p_ap;
        for k in 0..n {
            x[k] += alpha * p[k];
            r[k] -= alpha * ap[k];
        }
        let rz_new = r.iter().zip(inverse).map(|(r, d)| r * r * d).sum::<f64>();
        let beta = rz_new / rz;
        for k in 0..n {
            z[k] = r[k] * inverse[k];
            p[k] = z[k] + beta * p[k];
        }
        rz = rz_new;
        iterations += 1;
    }
}

/// In-place Cholesky factorisation `A = L L^T` of the row-major `n` by `n`
/// matrix `a`, the lower triangle of `L` replacing it; `false` unless `A` is
/// positive definite.
fn cholesky(a: &mut [f64], n: usize) -> bool {
    for j in 0..n {
        let mut d = a[j * n + j];
        for k in 0..j {
            d -= a[j * n + k] * a[j * n + k];
        }
        if d.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
            return false;
        }
        let d = d.sqrt();
        a[j * n + j] = d;
        for i in j + 1..n {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= a[i * n + k] * a[j * n + k];
            }
            a[i * n + j] = s / d;
        }
    }
    true
}

/// Solves `L L^T b = b` in place with the factorisation of [`cholesky`].
fn cholesky_solve(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i * n + k] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for k in i + 1..n {
            s -= l[k * n + i] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
}

/// Solves the interior potentials `G x = b` of `mesh`, where `b` is `-B v`
/// for a terminal excitation `v` described by `label`.
fn solve_interior(
    mesh: &Mesh,
    solver: &Solver,
    b: &[f64],
    label: &str,
) -> Result<Converged, Error> {
    let inverse: Vec<f64> = mesh.diag.iter().map(|d| 1.0 / d).collect();
    let max_iterations = solver
        .max_iterations
        .unwrap_or_else(|| 100 + 20 * mesh.unknowns);
    pcg(solver.tolerance, max_iterations, &inverse, b, |p| {
        mesh.apply(p)
    })
    .map_err(|(done, residual)| Error::NoConvergence {
        terminal: label.to_string(),
        iterations: done,
        residual,
    })
}

/// Extracts the terminal conductance matrix of `conductor`.
///
/// # Errors
///
/// Every geometric, mesh and solver fault is an [`Error`]; nothing is
/// returned for a conductor that is not one connected region, a terminal off
/// its boundary or a solve that does not converge.
pub fn extract(
    conductor: &Conductor,
    mesh: &MeshControl,
    solver: &Solver,
) -> Result<Extraction, Error> {
    check_mesh_control(mesh)?;
    check_terminals(&conductor.terminals)?;
    let (outline, holes) = validate_conductor(conductor)?;
    let (base, faces) = build_base(conductor, &outline, &holes, mesh)?;
    let mesh = build_mesh(&base, &faces, conductor.sheet_resistance)?;

    let n_t = faces.len();
    let mut raw = vec![0.0; n_t * n_t];
    let mut iterations = Vec::with_capacity(n_t);
    let mut residuals = Vec::with_capacity(n_t);
    for (t, terminal) in conductor.terminals.iter().enumerate() {
        let mut b = vec![0.0; mesh.unknowns];
        for c in 0..mesh.dir_t.len() {
            if mesh.dir_t[c] as usize == t {
                b[mesh.dir_k[c] as usize] += mesh.dir_g[c];
            }
        }
        let solved = solve_interior(&mesh, solver, &b, &terminal.name)?;
        for c in 0..mesh.dir_t.len() {
            let s = mesh.dir_t[c] as usize;
            let v = if s == t { 1.0 } else { 0.0 };
            raw[s * n_t + t] += mesh.dir_g[c] * (v - solved.x[mesh.dir_k[c] as usize]);
        }
        iterations.push(solved.iterations);
        residuals.push(solved.residual);
    }

    let mut symmetry_error = 0.0f64;
    let mut row_sum_error = 0.0f64;
    for s in 0..n_t {
        for t in 0..n_t {
            symmetry_error = symmetry_error.max((raw[s * n_t + t] - raw[t * n_t + s]).abs());
        }
        let row: f64 = raw[s * n_t..s * n_t + n_t].iter().sum();
        row_sum_error = row_sum_error.max(row.abs());
    }
    let scale = (0..n_t).map(|s| raw[s * n_t + s]).fold(0.0, f64::max);
    let tolerance = solver.passivity_tolerance * scale;
    let mut conductance = vec![0.0; n_t * n_t];
    let mut passivity_correction = 0.0f64;
    for s in 0..n_t {
        for t in s + 1..n_t {
            let mean = 0.5 * (raw[s * n_t + t] + raw[t * n_t + s]);
            if mean > tolerance {
                return Err(Error::PassivityViolation {
                    row: s,
                    column: t,
                    value: mean,
                    tolerance,
                });
            }
            let clamped = mean.min(0.0);
            passivity_correction = passivity_correction.max((clamped - mean).abs());
            conductance[s * n_t + t] = clamped;
            conductance[t * n_t + s] = clamped;
        }
    }
    for s in 0..n_t {
        conductance[s * n_t + s] = -conductance[s * n_t..s * n_t + n_t].iter().sum::<f64>();
    }

    let mut effective_resistance = vec![0.0; n_t * n_t];
    let mut ground = conductance.clone();
    let shift = scale / n_t as f64;
    for v in ground.iter_mut() {
        *v += shift;
    }
    if !cholesky(&mut ground, n_t) {
        return Err(Error::UncoupledTerminals);
    }
    let mut inverse_y = vec![0.0; n_t * n_t];
    for i in 0..n_t {
        let mut e = vec![0.0; n_t];
        e[i] = 1.0;
        cholesky_solve(&ground, n_t, &mut e);
        inverse_y[i * n_t..i * n_t + n_t].copy_from_slice(&e);
    }
    for i in 0..n_t {
        for j in 0..n_t {
            effective_resistance[i * n_t + j] =
                inverse_y[i * n_t + i] + inverse_y[j * n_t + j] - 2.0 * inverse_y[i * n_t + j];
        }
    }
    let sheet_resistance = conductor.sheet_resistance;
    let mut edges = Vec::new();
    for a in 0..n_t {
        for b in a + 1..n_t {
            let g = -conductance[a * n_t + b] / sheet_resistance;
            if g > 0.0 {
                edges.push(ResistorEdge {
                    a,
                    b,
                    conductance: g,
                    resistance: 1.0 / g,
                });
            }
        }
    }
    Ok(Extraction {
        terminals: conductor.terminals.iter().map(|t| t.name.clone()).collect(),
        conductance: conductance.iter().map(|y| y / sheet_resistance).collect(),
        effective_resistance: effective_resistance
            .iter()
            .map(|r| r * sheet_resistance)
            .collect(),
        edges,
        diagnostics: Diagnostics {
            cells: mesh.cells,
            unknowns: mesh.unknowns,
            iterations,
            residuals,
            symmetry_error: symmetry_error / sheet_resistance,
            passivity_correction: passivity_correction / sheet_resistance,
            row_sum_error: row_sum_error / sheet_resistance,
        },
        mesh,
        solver: *solver,
    })
}
