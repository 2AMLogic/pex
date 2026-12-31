//! Multi-terminal sheet resistance of polygonal conductors. [`extract`] solves one
//! layer. [`extract_multilayer`] stitches layers through explicit resistive via cuts.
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
//! In a single layer the sheet conductance `1 / R_sq` is a constant factor, so the solve runs
//! with `R_sq = 1` and every conductance is scaled by `1 / R_sq` at the end.
//!
//! Coordinates are integers in any unit the caller keeps consistent; the
//! extracted resistances depend on coordinate ratios alone, and the sheet
//! current density of a [`Field`] is per coordinate unit of width.
//!
//! # Discretisation
//!
//! Grid lines pass through every vertex and contact endpoint. In each grid
//! column the outline and slots bound disjoint bands of metal. Intersecting
//! each band with a grid cell gives a convex control volume. Each volume
//! has its potential at its area centroid. Separate pieces in the same
//! grid cell remain separate unknowns. The mesh keeps the grid cell of
//! every piece of metal and the outline of every piece a boundary clips,
//! so that a point of the conductor can be found in it, as
//! [`pex::rc`](crate::rc) does to place the charge of a panel.
//!
//! An edge of any slope meets the grid lines of its column at heights that
//! are not integers. The assembly keeps every height and clipped vertex as
//! an exact rational number, so a vertex resting on a cell face still has
//! exactly zero opening, whatever the mesh or the slope. An edge whose
//! fractions outgrow the 128-bit arithmetic is an [`Error::GeometryOverflow`],
//! never a rounded geometry.
//!
//! The cell-centred finite-volume scheme (Patankar, *Numerical Heat Transfer
//! and Fluid Flow*, Hemisphere 1980, chapter 3) joins two volumes across a
//! shared opening of length `f`. With perpendicular centroid-to-face
//! distances `a` and `b`, the two-point flux approximation gives
//!
//! ```text
//!   g = f / ((a + b) R_sq).                          (1)
//! ```
//!
//! A boundary contact uses its physical length and just the distance `a`
//! on the metal side, giving `g_contact = f / (a R_sq)` (2). A rectangle holds every piece of metal in its
//! intersection at one potential. Insulated faces and point contacts carry
//! zero flux. Rectangle ports sharing a positive-length metal face are
//! rejected as [`Error::OverlappingTerminals`]. For an axis-aligned bar, full-width end contacts give exactly
//! `R_sq * L / W`. Where an edge is not a grid line the centroid connections
//! are skew to the face normal and the resistance is approximate under (1);
//! the error falls in proportion to the cell edge (see Convergence near
//! oblique edges).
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
//! | 45° bar | L = 24√2, W = 6√2, full-width ends | 3, 1.5, 0.75, 0.375 | relative errors 7.03%, 3.72%, 1.92%, 0.97% |
//! | 3:4 bar | L = 20, W = 5 along (4, 3), full-width ends | 3, 1.5, 0.75, 0.375, 0.1875 | relative errors 10.45%, 6.32%, 3.38%, 1.77%, 0.90% |
//! | Taper | 24 long, 4 to 10 wide, sides at slope 1/8 | 2, 1, 0.5, 0.25 | 3.6700, 3.6748, 3.6782, 3.6804 squares |
//! | Bend | legs 50 by 10, see the tests | 1, 0.5, 0.25 | 0.5749, 0.5651, 0.5612 squares |
//! | Slotted strap | 40 by 10, two 20 by 1 slots | 1, tips 1/2, 1/4, 1/8 | 4.5455, 4.5332, 4.5281, 4.5261 squares |
//!
//! The slotted strap lies between the slot-free strap (4 squares) and the
//! strap with through slots (5 squares), and its peak sheet current density
//! sits in the cells touching the slot tips, 1.23 and 1.49 times the largest
//! density elsewhere on the last two meshes.
//!
//! Straight, full-width contacts hold each end of the taper at one potential.
//! Uniform bars of length 24 and widths 10 and 4 bound its resistance at
//! 2.4 and 6 squares. The changes between successive meshes shrink from
//! 0.0048 to 0.0035 to 0.0022 squares.
//!
//! # Convergence near oblique edges
//!
//! Along an oblique wall the centroid connections are skew to the openings.
//! The affected layer of cells narrows with the cell edge. The rotated bars
//! show first-order convergence from below to their known aspect ratios.
//! Each mesh halving leaves 0.61, 0.54, 0.52 and 0.51 of the previous
//! error on the 3:4 bar, and 0.53, 0.52 and 0.51 on the 45 degree bar.
//!
//! # Field-solver reference
//!
//! `cargo test --test geode_conduction -- --nocapture` holds the two-terminal
//! resistance of [`extract`] and of [`extract_multilayer`] to the
//! direct-current field solutions of `geode-fem` for the shapes the closed
//! forms above do not settle: an L bend, a slotted plate, the taper, an
//! oblique jog, and two sheets joined by one via or by an array of six cuts.
//! The reference is
//! `pex/tests/fixtures/geode-conduction.json`: a straight bar and the six
//! cases solved with `geode` 0.10.0 (`c41377e32136`) outside the test
//! suite, each on five meshes of linear tetrahedra, 1 to 1/16 µm in the
//! plane of a sheet 0.5 µm thick and one element through it, at `R_sq` 0.03
//! ohm per square. `scripts/geode-conduction-reference.py` writes the meshes
//! and the specs, solves them and regenerates the fixture; the test calls no
//! program and derives the reference and its error from the committed
//! series. Lengths are micrometres and resistances ohms; every terminal is a
//! full-thickness end contact at its potential and every other boundary is
//! insulating. The meshes of the taper and the jog are mapped onto the
//! trace, so their nodes lie on the slanted edges: no edge is meshed as
//! steps. The straight bar reads `R_sq L / W` on every mesh within
//! 1e-9, relative.
//!
//! | Case | Geometry (µm) | Cells | `pex` | `geode-fem` | Difference | `pex` error | Reference error |
//! |------|---------------|-------|-------|-------------|------------|-------------|-----------------|
//! | Bend | legs 60 by 10 | 1100, 4400, 17600, 70400 | 0.3167914 | 0.3167615 | +0.0094 % | 0.029 % | 0.0030 % |
//! | Slotted | 40 by 10, two 20 by 1 slots | 360, 1440, 5760, 23040 | 0.1357818 | 0.1357421 | +0.029 % | 0.090 % | 0.014 % |
//! | Via | two strips 10 wide, one cut of 4 by 4 and 0.1 ohm | 800, 3200, 12800, 51200 | 0.2722028 | 0.2716950 | +0.19 % | 0.36 % | 0.0060 % |
//! | Via array | 2 by 3 cuts of 2 by 2 and 0.05 ohm, lower strip 16 by 10, upper sheet 12 by 16 | 1408, 5632, 22528, 90112 | 0.0436507 | 0.0433219 | +0.76 % | 1.45 % | 0.066 % |
//! | Taper | 24 long, 4 to 10 wide | 192, 720, 2784, 10944 | 0.1104490 | 0.1104891 | -0.036 % | 0.067 % | 0.0003 % |
//! | Oblique jog | 5 tall, 10 lead, 20 by 15 slant (36.87°), 10 lead | 230, 860, 3320, 13040 | 0.3016454 | 0.3032650 | -0.53 % | 1.03 % | 0.0035 % |
//!
//! Every case is held to the sum of the two errors, `abs(R_pex - R_ref) <=
//! error_pex + error_ref` in ohms, and neither error is read off the
//! difference. On cells of 1, 1/2, 1/4 and 1/8 µm (1/2 to 1/16 µm for the
//! array), each resistance change must have the same sign as, and be at
//! least 1.5 times, the next. If this rate continues, the remaining
//! geometric tail is at most twice the last change, the reported `pex` error.
//! The reference extrapolates the finest three meshes at their observed
//! order, 1.2 to 1.4, and 1.7 to 1.8 on the taper and the jog. Its error is the distance that extrapolation travelled
//! plus the change of the extrapolated value under
//! one more step. As found, every case is within the sum. `pex` lies above
//! the reference at 30 % of its bound on the bend, 28 % on the slotted
//! plate, 51 % on the via and 50 % on the array, and below it at 54 % on
//! the taper and 52 % on the jog, where it converges from below as on the
//! rotated bars.
//!
//! The six cuts of the array carry unequal shares of the current, and each
//! share is held to the sum of its own two errors, both taken as for a
//! resistance. The `pex` error uses the three finest meshes: with the 1/2 µm
//! mesh the changes of the last cut shrink by only 1.35 at the first step.
//!
//! | Cut centre (µm) | (24, 3) | (28, 3) | (32, 3) | (24, 7) | (28, 7) | (32, 7) |
//! |-----------------|---------|---------|---------|---------|---------|---------|
//! | `pex` share | 0.1989036 | 0.1304946 | 0.1036062 | 0.2451621 | 0.1746909 | 0.1471427 |
//! | `geode-fem` share | 0.1984908 | 0.1313155 | 0.1047667 | 0.2436158 | 0.1744924 | 0.1473188 |
//! | Difference | +0.0004127 | -0.0008209 | -0.0011605 | +0.0015463 | +0.0001985 | -0.0001761 |
//! | Bound | 0.0007735 | 0.0016070 | 0.0022498 | 0.0030058 | 0.0003957 | 0.0003205 |
//!
//! The via is solved as the three two-terminal problems the landing model
//! of [`extract_multilayer`] is made of: each sheet from its terminal to the
//! walls of the cut footprint, cut out of the oracle's sheet so that the
//! spreading into the landing is solved once in each sheet, and the barrel
//! between equipotential ends, `H / (sigma_v w^2)`, chosen from its own
//! geometry and material. At finite mesh size the stitcher imposes the
//! landing voltage at cell centres inside the cut. Applying it at the
//! footprint walls on the same 1/8 µm mesh changes the path by 0.000469 ohm.
//! The wall-contact path has a refinement error of 0.000120 ohm. The test
//! requires their sum to fit the stitched path's 0.000984 ohm mesh estimate.
//! Each cut of the array has its own landings, and the oracle solves its
//! sheets with each footprint's walls as a separate terminal.
//! Six negative controls are refused: the slotted plate with its slots
//! filled in, the via with a cut of half the width and with the barrel at
//! twice its resistance, the array with every barrel at twice its resistance
//! (its cut shares too), a straight bar of the taper's length and mean
//! width, and the jog rising 12 µm instead of 15. The method is documented in
//! `pex/tests/geode_conduction.rs`.
//!
//! # Resolution
//!
//! Conjugate gradient stops at a relative residual taken against the
//! terminal excitation, so a current smaller than about `tolerance` times
//! that excitation is left in the residual. The needle one unit wide and `k`
//! units long between `y = x` and `y = x - 1`, with unit end contacts, has a
//! base mesh that conducts `1 / (k + 1/3)` siemens between its terminals at
//! one ohm per square, against an excitation of norm 3: at
//! `k = 512 000 000 000` the default solver stops after two iterations with
//! the far end at 0 V and no coupling, where at `k = 200 000 000 000` it
//! takes three and resolves it. Since a terminal no branch reaches has no
//! finite resistance to any other, [`extract`] returns an [`Extraction`]
//! only when the SPICE network joins every terminal, and
//! [`Error::UncoupledTerminals`] otherwise. With `tolerance` 1e-13 the long
//! needle extracts: one edge of 5.120000000003334e11 ohm, the `k + 1/3`
//! squares of its base mesh. `cargo test --test resistance -- --nocapture`
//! runs these cases.
//!
//! # Etch bias
//!
//! A conductor is etched wider or narrower than it was drawn, by the etch
//! bias of its layer, which [`pex::bias`](crate::bias) defines with its
//! sources. [`extract`] solves the conductor it is given.
//! [`extract_biased`] solves `conductor` as an etch bias of `etch_bias_um`
//! micrometres leaves it, on a database unit of `dbu_um` micrometres: the
//! coordinates of a [`Conductor`] are in any consistent unit and the bias
//! is a length, so the unit is needed, as it is by
//! [`extract_multilayer`]. [`Conductor::biased`] moves a conductor for a
//! caller that assembles its own entries, one bias to a layer.
//!
//! *Outline, holes and terminals.* [`bias::apply`] moves the outline and
//! the holes: each edge by the bias along its outward normal, so a bar
//! drawn `W` wide is `W + 2 b` wide as etched. Each endpoint of an edge
//! terminal is a point of the drawn boundary, and the bias takes it where
//! it takes that point. An endpoint inside an edge moves with the edge,
//! along its normal alone; an endpoint at a vertex moves as the vertex
//! does, along the normals of the two edges that meet there. So a contact
//! covering the middle of an edge keeps its length and slides with the
//! edge, and a full-width contact on the end of a bar, drawn from corner
//! to corner, is as long after the bias as the etched end is wide: the
//! contacts of a bar `L` long are `L + 2 b` apart as etched. A rectangle
//! terminal is not moved, the metal under it being what is etched; one
//! the etched conductor no longer enters is the usual
//! [`Error::TerminalOutsideConductor`]. A terminal the rule leaves off the
//! boundary, or of no length, is an [`Error::TerminalOffBoundary`] or an
//! [`Error::DegenerateTerminal`], as a drawn one is. For an endpoint inside
//! an edge, both corners of that edge must lie on its line after the rounded
//! normal translation. Axis-aligned edges and rings with only axis-aligned
//! or 45 degree edges satisfy this condition. If it fails for a sloped edge
//! in a mixed ring, [`Error::EtchBias`] identifies the edge. Windows of
//! refinement are not moved.
//!
//! *What is checked.* The etched conductor alone: that it is one region
//! with the holes drawn, as [`Error::EtchBias`] reports. Nothing is
//! checked between regions. A [`Conductor`] is one region and
//! [`extract_multilayer`] takes its entries one by one, so two shapes of
//! one layer that a positive bias brings together are not seen here;
//! [`capacitance::mesh`](crate::capacitance::mesh), which sees every
//! shape, refuses them. `cargo test --test bias -- --nocapture` runs the
//! checks of the etch bias, on a bar and a slotted strap, against the
//! same conductors drawn at their final size.

use std::collections::HashMap;
use std::fmt;

use crate::bias::{EtchBias, Moved};

pub(crate) const COORDINATE_LIMIT: i64 = 1 << 40;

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
    /// Closed simple polygon of the conductor with integer vertices and
    /// edges of any slope, either orientation.
    pub outline: Vec<Point>,
    /// Simple polygons strictly inside the outline, cut out of it, with
    /// edges of any slope as for the outline.
    pub holes: Vec<Vec<Point>>,
    /// In result order. At least two terminals are required across the
    /// extraction, or one for [`extract_multilayer_mesh`].
    pub terminals: Vec<Terminal>,
}

impl Conductor {
    /// The conductor as its layer etches it: its outline, holes and edge
    /// terminals moved by an etch bias of `etch_bias_um` micrometres, on a
    /// database unit of `dbu_um` micrometres. See [Etch bias](#etch-bias)
    /// for the rule. A bias of zero gives the conductor as it is.
    ///
    /// # Errors
    ///
    /// [`Error::InvalidCoordinateScale`] if `dbu_um` is not finite and
    /// positive; the faults of the drawn outline [`extract`] reports; and
    /// [`Error::EtchBias`] for a bias that cannot be applied: one that is
    /// NaN or infinite, not a whole number of database units, on a corner
    /// that turns by more than 150 degrees, or that would leave the
    /// conductor another shape than the one drawn; and for an edge terminal
    /// within a sloped edge whose biased corners fall off the line the bias
    /// moves it to.
    pub fn biased(&self, etch_bias_um: f64, dbu_um: f64) -> Result<Self, Error> {
        let bias = EtchBias::new(etch_bias_um, dbu_um)?;
        if bias.is_zero() {
            return Ok(self.clone());
        }
        let (outline, holes) = validate_region(&self.outline, &self.holes)?;
        let moved = Moved::of(&bias, &outline, &holes)?;
        let region = moved.region(&outline, &holes, bias.units())?;
        let terminals = self
            .terminals
            .iter()
            .map(|terminal| match terminal.shape {
                TerminalShape::Edge { start, end } => Ok(Terminal {
                    name: terminal.name.clone(),
                    shape: TerminalShape::Edge {
                        start: moved.on_boundary(&outline, &holes, start)?.unwrap_or(start),
                        end: moved.on_boundary(&outline, &holes, end)?.unwrap_or(end),
                    },
                }),
                TerminalShape::Rect { .. } => Ok(terminal.clone()),
            })
            .collect::<Result<Vec<_>, Error>>()?;
        Ok(Self {
            sheet_resistance: self.sheet_resistance,
            outline: region.outline,
            holes: region.holes,
            terminals,
        })
    }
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
    /// residual. A current smaller than about this fraction of the
    /// excitation is left in the residual, so a coupling that weak is an
    /// [`Error::UncoupledTerminals`] until the tolerance is tightened.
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
    /// Fewer than three vertices, a repeated vertex or a zero-length edge, at
    /// vertex `index`; `hole` names the hole for a hole polygon.
    DegeneratePolygon {
        hole: Option<usize>,
        index: usize,
    },
    /// Two nonadjacent edges of a ring meet. `first` and `second`
    /// are their indices.
    SelfIntersecting {
        first: usize,
        second: usize,
    },
    /// Hole `hole` is outside the outline, touches a boundary or overlaps another hole.
    HoleTouchesBoundary {
        hole: usize,
    },
    BlankTerminalName(usize),
    DuplicateTerminal {
        index: usize,
    },
    TooFewTerminals(usize),
    /// A micrometres-per-coordinate-unit scale is not finite and positive:
    /// multilayer geometry and an etch bias need one.
    InvalidCoordinateScale(f64),
    /// The cut width, conductance or layer pair is invalid.
    InvalidViaCut(usize),
    /// No metal has positive-area overlap with this cut on the named layer.
    MissingLanding {
        cut: usize,
        layer: String,
    },
    /// No chain of cuts joins the layer entry `layer` to the first one, in
    /// [`extract_multilayer_mesh`].
    UnjoinedLayer {
        layer: usize,
    },
    /// The edge of terminal `0` has zero length.
    DegenerateTerminal(usize),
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
    /// The exact geometry of an edge exceeded the `i128` rational
    /// arithmetic of the assembly. The fractions of an edge grow with the
    /// components of its reduced direction and the extent of the conductor:
    /// a strip along (16000057, 32000003) extracts up to an extent of 4.8e8
    /// units and overflows at 4.8e9 units on cells of 3e6 units, and of 258
    /// random strips with coprime directions the only six to overflow all
    /// had a component of 1e9 or more. The extraction is refused, not
    /// rounded.
    GeometryOverflow,
    /// Conjugate gradient used `iterations` for terminal `terminal` and
    /// stopped at relative residual `residual`.
    NoConvergence {
        terminal: String,
        iterations: usize,
        residual: f64,
    },
    /// No branch of the extracted network joins two groups of terminals, so
    /// the nodal conductance matrix has no inverse on the terminals and no
    /// pair across the groups has a finite effective resistance. Either no
    /// conducting cell joins them, or the solve stopped before it resolved a
    /// coupling far below the solver `tolerance` times the terminal
    /// excitation, which a smaller `tolerance` resolves; see
    /// [Resolution](#resolution). Rectangle terminals that touch are an
    /// [`Error::OverlappingTerminals`] instead, reported before the solve.
    UncoupledTerminals,
    /// The etch bias could not be applied to the conductor, as
    /// [`Conductor::biased`] reports it: a corner that turns by more than
    /// 150 degrees, an edge terminal within a sloped edge that cannot be
    /// followed on the grid, or a bias that would leave the conductor with
    /// another shape than the one drawn.
    EtchBias(crate::bias::Error),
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
            Self::SelfIntersecting { first, second } => {
                write!(f, "ring edges {first} and {second} cross or touch")
            }
            Self::HoleTouchesBoundary { hole } => write!(
                f,
                "hole {hole} must lie strictly inside the outline and be disjoint from every other hole"
            ),
            Self::BlankTerminalName(i) => write!(f, "terminal {i} has an empty name"),
            Self::DuplicateTerminal { index } => {
                write!(f, "terminal {index} repeats an earlier name")
            }
            Self::TooFewTerminals(0) => write!(f, "no terminal"),
            Self::TooFewTerminals(n) => write!(f, "{n} terminals, at least two are needed"),
            Self::InvalidCoordinateScale(scale) => {
                write!(f, "invalid micrometres per coordinate unit: {scale}")
            }
            Self::InvalidViaCut(cut) => write!(
                f,
                "invalid width, resistance or layer pair for via cut {cut}"
            ),
            Self::MissingLanding { cut, layer } => {
                write!(f, "via cut {cut} has no landing on layer {layer}")
            }
            Self::UnjoinedLayer { layer } => {
                write!(
                    f,
                    "no chain of cuts joins layer entry {layer} to the first one"
                )
            }
            Self::DegenerateTerminal(i) => {
                write!(f, "edge of terminal {i} must have positive length")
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
            Self::GeometryOverflow => write!(
                f,
                "the exact geometry of an oblique edge exceeds the 128-bit arithmetic"
            ),
            Self::NoConvergence {
                terminal,
                iterations,
                residual,
            } => write!(
                f,
                "conjugate gradient stopped after {iterations} iterations for terminal \
                 `{terminal}` with relative residual {residual:e}"
            ),
            Self::UncoupledTerminals => write!(
                f,
                "no branch joins the terminals: no conducting cell does, or the solver \
                 stopped before resolving their coupling"
            ),
            Self::EtchBias(error) => write!(f, "{error}"),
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
    /// Independent interior potentials after imposing terminals and via landings.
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
    /// SPICE resistor network, one edge per positive branch conductance. It
    /// joins every terminal.
    pub edges: Vec<ResistorEdge>,
    pub diagnostics: Diagnostics,
    sheet_resistance: f64,
    mesh: Mesh,
    solver: Solver,
}

impl Extraction {
    pub fn terminal_count(&self) -> usize {
        self.terminals.len()
    }

    /// Sheet resistance of the conductor, in ohms per square, that every
    /// conductance and resistance above is scaled to.
    pub fn sheet_resistance(&self) -> f64 {
        self.sheet_resistance
    }

    pub fn conductance_at(&self, row: usize, column: usize) -> f64 {
        self.conductance[row * self.terminal_count() + column]
    }

    pub fn effective_resistance_at(&self, row: usize, column: usize) -> f64 {
        self.effective_resistance[row * self.terminal_count() + column]
    }

    /// Area centroid of unknown cell `unknown`, in coordinate units.
    pub fn cell_centre(&self, unknown: usize) -> (f64, f64) {
        self.mesh.centres[unknown]
    }

    /// The unknown cells of the mesh.
    pub(crate) fn unknowns(&self) -> usize {
        self.mesh.centres.len()
    }

    /// Every conductance of the mesh in siemens, each once. A `(a, b, g)`
    /// joins the unknown cell `a` to the unknown cell `b`, or to the
    /// terminal `b - unknowns` of the conductor.
    pub(crate) fn links(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        let mesh = &self.mesh;
        let terminals = mesh.centres.len();
        mesh.nbr
            .iter()
            .enumerate()
            .flat_map(move |(k, neighbours)| {
                [EAST, NORTH].into_iter().filter_map(move |face| {
                    let m = neighbours[face];
                    (m != u32::MAX)
                        .then(|| (k, m as usize, mesh.nbr_g[k][face] * mesh.sheet_conductance))
                })
            })
            .chain(
                mesh.contacts
                    .iter()
                    .map(move |c| (c.cell, terminals + c.terminal, c.g * mesh.sheet_conductance)),
            )
    }

    /// Locates the points of the conductor in the cells of the mesh.
    pub(crate) fn locator(&self) -> Locator<'_> {
        Locator::new(&self.mesh)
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
        let mut b = vec![0.0; mesh.centres.len()];
        for c in &mesh.contacts {
            b[c.cell] += c.g * terminal_voltages[c.terminal];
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
        for c in &self.mesh.contacts {
            current[c.terminal] +=
                self.mesh.sheet_conductance * c.g * (voltages[c.terminal] - potential[c.cell]);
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

/// One directed edge of a validated ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Segment {
    pub(crate) a: Point,
    pub(crate) b: Point,
}

impl Segment {
    pub(crate) fn side(self, p: Point) -> i128 {
        i128::from(self.b.x - self.a.x) * i128::from(p.y - self.a.y)
            - i128::from(self.b.y - self.a.y) * i128::from(p.x - self.a.x)
    }

    /// Whether an in-range point lies on this segment, including its endpoints.
    pub(crate) fn contains(self, p: Point) -> bool {
        self.side(p) == 0
            && (self.a.x.min(self.b.x)..=self.a.x.max(self.b.x)).contains(&p.x)
            && (self.a.y.min(self.b.y)..=self.a.y.max(self.b.y)).contains(&p.y)
    }

    /// Crossing for a ray from `p` towards increasing x, with a half-open y interval.
    pub(crate) fn crosses_ray_from(self, p: Point) -> bool {
        (self.a.y > p.y) != (self.b.y > p.y) && (self.side(p) > 0) == (self.b.y > self.a.y)
    }

    pub(crate) fn meets(self, other: Self) -> bool {
        let overlaps =
            |a: i64, b: i64, c: i64, d: i64| a.min(b) <= c.max(d) && c.min(d) <= a.max(b);
        overlaps(self.a.x, self.b.x, other.a.x, other.b.x)
            && overlaps(self.a.y, self.b.y, other.a.y, other.b.y)
            && self.side(other.a).signum() * self.side(other.b).signum() <= 0
            && other.side(self.a).signum() * other.side(self.b).signum() <= 0
    }

    /// Projected overlap of collinear segments, in integer coordinate units.
    fn overlap(self, other: Self) -> i64 {
        if self.side(other.a) != 0 || self.side(other.b) != 0 {
            return 0;
        }
        let project = |p: Point| if self.a.x == self.b.x { p.y } else { p.x };
        let (a, b, c, d) = (
            project(self.a),
            project(self.b),
            project(other.a),
            project(other.b),
        );
        (a.max(b).min(c.max(d)) - a.min(b).max(c.min(d))).max(0)
    }

    /// Integer direction `(dx, dy)` of a validated segment, never `(0, 0)`.
    fn direction(self) -> (i128, i128) {
        (
            i128::from(self.b.x - self.a.x),
            i128::from(self.b.y - self.a.y),
        )
    }
}

/// Twice the signed area of `ring`, exactly.
pub(crate) fn twice_area(ring: &[Segment]) -> i128 {
    ring.iter()
        .map(|s| i128::from(s.a.x) * i128::from(s.b.y) - i128::from(s.b.x) * i128::from(s.a.y))
        .sum()
}

/// Axis-aligned extent of a validated polygon.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Extent {
    pub(crate) min: Point,
    pub(crate) max: Point,
}

impl Extent {
    /// Extent of the validated polygon `segments`.
    pub(crate) fn of(segments: &[Segment]) -> Self {
        let mut extent = Self {
            min: segments[0].a,
            max: segments[0].a,
        };
        for s in segments {
            for p in [s.a, s.b] {
                extent.min = Point::new(extent.min.x.min(p.x), extent.min.y.min(p.y));
                extent.max = Point::new(extent.max.x.max(p.x), extent.max.y.max(p.y));
            }
        }
        extent
    }

    /// Whether polygons of the extents `self` and `other` can meet: neither
    /// extent is strictly to one side of the other on any axis. Extents that
    /// only touch still overlap.
    pub(crate) fn overlaps(self, other: Self) -> bool {
        self.min.x <= other.max.x
            && other.min.x <= self.max.x
            && self.min.y <= other.max.y
            && other.min.y <= self.max.y
    }
}

pub(crate) fn in_range(x: i64, y: i64) -> bool {
    x.unsigned_abs() <= COORDINATE_LIMIT as u64 && y.unsigned_abs() <= COORDINATE_LIMIT as u64
}

fn check_coordinate(p: Point, index: usize) -> Result<(), RegionError> {
    if !in_range(p.x, p.y) {
        return Err(RegionError::CoordinateOutOfRange {
            hole: None,
            index,
            value: p.x.wrapping_abs().max(p.y.wrapping_abs()),
        });
    }
    Ok(())
}

/// A fault of one outline-with-holes region, before any extractor adds
/// its own checks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RegionError {
    /// A coordinate exceeds `2^40` in magnitude, at vertex `index`;
    /// `hole` names the hole for a hole polygon.
    CoordinateOutOfRange {
        hole: Option<usize>,
        index: usize,
        value: i64,
    },
    /// Fewer than three vertices, a repeated vertex or a zero-length
    /// edge, at vertex `index`; `hole` names the hole for a hole
    /// polygon.
    DegeneratePolygon { hole: Option<usize>, index: usize },
    /// Two nonadjacent edges of a ring meet. `first` and
    /// `second` are their indices.
    SelfIntersecting { first: usize, second: usize },
    /// Hole `hole` is outside the outline, touches a boundary or overlaps another hole.
    HoleTouchesBoundary { hole: usize },
}

impl RegionError {
    /// The same fault, reported inside hole `hole`.
    fn in_ring(self, hole: Option<usize>) -> Self {
        match self {
            Self::CoordinateOutOfRange { index, value, .. } => {
                Self::CoordinateOutOfRange { hole, index, value }
            }
            other => other,
        }
    }
}

/// The ring a fault is in, for a message: `the outline` for `None`,
/// `hole N` for `Some(N)`.
pub(crate) fn name_of(hole: Option<usize>) -> String {
    match hole {
        Some(hole) => format!("hole {hole}"),
        None => "the outline".to_owned(),
    }
}

impl From<crate::bias::Error> for Error {
    fn from(error: crate::bias::Error) -> Self {
        match error {
            crate::bias::Error::InvalidDatabaseUnit(scale) => Error::InvalidCoordinateScale(scale),
            crate::bias::Error::InvalidRegion(error) => error.into(),
            error => Error::EtchBias(error),
        }
    }
}

impl From<RegionError> for Error {
    fn from(error: RegionError) -> Self {
        match error {
            RegionError::CoordinateOutOfRange { index, value, .. } => {
                Error::CoordinateOutOfRange { index, value }
            }
            RegionError::DegeneratePolygon { hole, index } => {
                Error::DegeneratePolygon { hole, index }
            }
            RegionError::SelfIntersecting { first, second } => {
                Error::SelfIntersecting { first, second }
            }
            RegionError::HoleTouchesBoundary { hole } => Error::HoleTouchesBoundary { hole },
        }
    }
}

pub(crate) fn validate_polygon(
    points: &[Point],
    hole: Option<usize>,
) -> Result<Vec<Segment>, RegionError> {
    let degenerate = |index| Err(RegionError::DegeneratePolygon { hole, index });
    if points.len() < 3 {
        return degenerate(points.len());
    }
    let mut vertices = points.to_vec();
    if vertices.first() == vertices.last() {
        vertices.pop();
    }
    if vertices.len() < 3 {
        return degenerate(vertices.len());
    }
    for (i, &p) in vertices.iter().enumerate() {
        check_coordinate(p, i).map_err(|error| error.in_ring(hole))?;
    }
    let mut segments = Vec::with_capacity(vertices.len());
    for index in 0..vertices.len() {
        let (a, b) = (vertices[index], vertices[(index + 1) % vertices.len()]);
        if a == b {
            return degenerate(index);
        }
        segments.push(Segment { a, b });
    }
    let count = segments.len();
    for first in 0..count {
        if segments[first].overlap(segments[(first + 1) % count]) > 0 {
            return degenerate((first + 1) % count);
        }
        for second in first + 2..count {
            if first == 0 && second == count - 1 {
                continue;
            }
            if segments[first].meets(segments[second]) {
                return Err(RegionError::SelfIntersecting { first, second });
            }
        }
    }
    Ok(segments)
}

/// Ray crossing with a half-open y interval counts each vertex once.
pub(crate) fn contains(segments: &[Segment], p: Point) -> bool {
    segments.iter().filter(|s| s.crosses_ray_from(p)).count() % 2 == 1
}

const WEST: usize = 0;
const EAST: usize = 1;
const SOUTH: usize = 2;
const NORTH: usize = 3;

#[derive(Debug, Clone)]
struct Contact {
    cell: usize,
    terminal: usize,
    g: f64,
    /// Outward unit normal times contact length.
    normal: [f64; 2],
}

#[derive(Debug, Clone, Default)]
struct Mesh {
    centres: Vec<(f64, f64)>,
    nbr: Vec<[u32; 4]>,
    nbr_g: Vec<[f64; 4]>,
    /// Open lengths to neighbours for reconstructing the current density.
    openings: Vec<[f64; 4]>,
    /// Symmetric normal-equation matrix [xx, xy, yy] of each cell's gradient.
    metric: Vec<[f64; 3]>,
    contacts: Vec<Contact>,
    diag: Vec<f64>,
    cells: usize,
    sheet_conductance: f64,
    /// The refined grid, by axis: each base interval and its equal parts.
    axes: [Vec<cut_cells::Interval>; 2],
    /// Grid cell `[column, row]` of each unknown cell.
    grid_cells: Vec<[u32; 2]>,
    /// Outlines, counter-clockwise in coordinate units, of the unknown
    /// cells that a band clips: those of unknown `k` are
    /// `outlines[starts[k]..starts[k + 1]]`, empty for a cell that fills
    /// its grid cell and is that rectangle.
    outlines: Vec<[f64; 2]>,
    starts: Vec<u32>,
    /// The pieces of metal that lie inside a rectangle terminal.
    ports: Vec<PortCell>,
}

/// A piece of metal inside a rectangle terminal: not an unknown. Its
/// `outline` is empty when it fills its grid cell.
#[derive(Debug, Clone)]
struct PortCell {
    terminal: usize,
    cell: [u32; 2],
    outline: Vec<[f64; 2]>,
}

/// A point is in the conductor while it lies within this fraction of the
/// extent of the conductor from a cell.
const LOCATE_TOLERANCE: f64 = 1e-9;

/// A point within this fraction of the extent of a cell is on its outline
/// as closely as the arithmetic can tell.
const LOCATE_TIE: f64 = 1e-12;

/// Where a point of the drawing lies in the mesh of an [`Extraction`].
#[derive(Debug)]
pub(crate) struct Locator<'a> {
    mesh: &'a Mesh,
    /// The pieces of metal of each grid cell, by unknown or by port.
    buckets: HashMap<(u32, u32), Vec<Piece>>,
    /// Refined grid lines before each base interval, by axis.
    offsets: [Vec<usize>; 2],
    /// Number of refined cells, by axis.
    extent: [usize; 2],
    tolerance: f64,
    tie: f64,
}

/// One piece of metal of the mesh, for locating points.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Piece {
    Unknown(usize),
    Port(usize),
}

/// The cell of an [`Extraction`] that holds a point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Location {
    /// The unknown cell.
    Unknown(usize),
    /// The rectangle terminal whose metal holds the point.
    Terminal(usize),
}

impl<'a> Locator<'a> {
    fn new(mesh: &'a Mesh) -> Self {
        let mut buckets: HashMap<(u32, u32), Vec<Piece>> = HashMap::new();
        for (k, &[column, row]) in mesh.grid_cells.iter().enumerate() {
            buckets
                .entry((column, row))
                .or_default()
                .push(Piece::Unknown(k));
        }
        for (p, port) in mesh.ports.iter().enumerate() {
            buckets
                .entry((port.cell[0], port.cell[1]))
                .or_default()
                .push(Piece::Port(p));
        }
        let offsets: [Vec<usize>; 2] = mesh.axes.each_ref().map(|axis| {
            let mut offsets = Vec::with_capacity(axis.len() + 1);
            offsets.push(0);
            for interval in axis {
                offsets.push(offsets.last().unwrap() + interval.parts);
            }
            offsets
        });
        let extent = offsets.each_ref().map(|offsets| *offsets.last().unwrap());
        let span = mesh
            .axes
            .each_ref()
            .map(|axis| (axis.last().unwrap().hi - axis[0].lo) as f64);
        let extent_units = span[0].max(span[1]);
        Self {
            mesh,
            buckets,
            offsets,
            extent,
            tolerance: LOCATE_TOLERANCE * extent_units,
            tie: LOCATE_TIE * extent_units,
        }
    }

    /// The refined cell of the axis `d` that holds `x`.
    fn cell(&self, d: usize, x: f64) -> usize {
        let axis = &self.mesh.axes[d];
        let base = axis.partition_point(|interval| (interval.hi as f64) <= x);
        let base = base.min(axis.len() - 1);
        let interval = &axis[base];
        let span = (interval.hi - interval.lo) as f64;
        let step = ((x - interval.lo as f64) / span * interval.parts as f64).floor();
        let step = if step.is_nan() {
            0
        } else {
            step.clamp(0.0, (interval.parts - 1) as f64) as usize
        };
        self.offsets[d][base] + step
    }

    /// The first and the last grid line of the refined cell `i` of axis
    /// `d`, in coordinate units.
    fn lines(&self, d: usize, i: usize) -> [f64; 2] {
        let base = self.offsets[d].partition_point(|&offset| offset <= i) - 1;
        let interval = &self.mesh.axes[d][base];
        let (span, parts) = ((interval.hi - interval.lo) as f64, interval.parts as f64);
        let line = |k: f64| interval.lo as f64 + span * k / parts;
        let first = (i - self.offsets[d][base]) as f64;
        [line(first), line(first + 1.0)]
    }

    /// The piece of metal `piece` as a point sees it.
    fn outline(&self, piece: Piece) -> Outline<'_> {
        let (cell, outline) = match piece {
            Piece::Unknown(k) => (
                self.mesh.grid_cells[k],
                &self.mesh.outlines[self.mesh.starts[k] as usize..self.mesh.starts[k + 1] as usize],
            ),
            Piece::Port(p) => (
                self.mesh.ports[p].cell,
                self.mesh.ports[p].outline.as_slice(),
            ),
        };
        if outline.is_empty() {
            Outline::Whole {
                x: self.lines(0, cell[0] as usize),
                y: self.lines(1, cell[1] as usize),
            }
        } else {
            Outline::Polygon(outline)
        }
    }

    /// The unknown cell or rectangle terminal of the mesh whose metal holds
    /// the point `(x, y)`, in coordinate units: `None` when the point lies
    /// outside the conductor by more than [`LOCATE_TOLERANCE`] of its extent.
    pub(crate) fn locate(&self, x: f64, y: f64) -> Option<Location> {
        let point = [x, y];
        if !(x.is_finite() && y.is_finite()) {
            return None;
        }
        let [column, row] = [self.cell(0, x), self.cell(1, y)];
        let mut best: Option<(f64, f64, usize, Piece)> = None;
        for j in row.saturating_sub(1)..=(row + 1).min(self.extent[1] - 1) {
            for i in column.saturating_sub(1)..=(column + 1).min(self.extent[0] - 1) {
                let pieces = self
                    .buckets
                    .get(&(i as u32, j as u32))
                    .map_or(&[][..], |pieces| pieces);
                for (order, &piece) in pieces.iter().enumerate() {
                    let (distance, centre) = self.outline(piece).distance(point);
                    if distance > self.tolerance {
                        continue;
                    }
                    // A point on a shared face is as far from either cell as
                    // the arithmetic can tell: the nearest centre, then the
                    // first piece of the mesh, decides.
                    let tie = if distance <= self.tie { 0.0 } else { distance };
                    let to_centre = (centre[0] - x).hypot(centre[1] - y);
                    let candidate = (tie, to_centre, order, piece);
                    if best.is_none_or(|best| candidate < best) {
                        best = Some(candidate);
                    }
                }
            }
        }
        best.map(|(_, _, _, piece)| match piece {
            Piece::Unknown(k) => Location::Unknown(k),
            Piece::Port(p) => Location::Terminal(self.mesh.ports[p].terminal),
        })
    }
}

/// The outline of a piece of metal: the vertices kept of a clipped cell,
/// or the whole of the grid cell of one that a band fills.
#[derive(Debug, Clone, Copy)]
enum Outline<'a> {
    Polygon(&'a [[f64; 2]]),
    Whole { x: [f64; 2], y: [f64; 2] },
}

impl Outline<'_> {
    /// How far `point` lies from the piece, zero within it, and the centre
    /// of the smallest box about the piece.
    fn distance(self, point: [f64; 2]) -> (f64, [f64; 2]) {
        match self {
            Self::Whole { x, y } => {
                let dx = (x[0] - point[0]).max(point[0] - x[1]);
                let dy = (y[0] - point[1]).max(point[1] - y[1]);
                (
                    dx.max(0.0).hypot(dy.max(0.0)),
                    [(x[0] + x[1]) / 2.0, (y[0] + y[1]) / 2.0],
                )
            }
            Self::Polygon(outline) => {
                let mut low = [f64::INFINITY; 2];
                let mut high = [f64::NEG_INFINITY; 2];
                for &vertex in outline {
                    for d in 0..2 {
                        low[d] = low[d].min(vertex[d]);
                        high[d] = high[d].max(vertex[d]);
                    }
                }
                (
                    distance(point, outline),
                    [(low[0] + high[0]) / 2.0, (low[1] + high[1]) / 2.0],
                )
            }
        }
    }
}

/// The distance from `point` to the convex counter-clockwise `outline`.
fn distance(point: [f64; 2], outline: &[[f64; 2]]) -> f64 {
    let edges = outline.iter().zip(outline.iter().cycle().skip(1));
    let outside = edges
        .clone()
        .any(|(&a, &b)| (b[0] - a[0]) * (point[1] - a[1]) < (b[1] - a[1]) * (point[0] - a[0]));
    if !outside {
        return 0.0;
    }
    edges
        .map(|(&a, &b)| segment_distance(point, a, b))
        .fold(f64::INFINITY, f64::min)
}

/// The distance from `point` to the segment `ab`.
fn segment_distance(point: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let length = dx * dx + dy * dy;
    let t = if length > 0.0 {
        (((point[0] - a[0]) * dx + (point[1] - a[1]) * dy) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (point[0] - a[0] - t * dx).hypot(point[1] - a[1] - t * dy)
}

/// One undirected conductance in the assembled circuit.
#[derive(Clone, Copy)]
struct Link {
    a: usize,
    b: usize,
    g: f64,
}

trait NodalSystem {
    fn diagonal(&self) -> &[f64];
    fn apply(&self, x: &[f64]) -> Vec<f64>;
    fn contacts(&self) -> &[Contact];

    fn terminal_links(&self) -> &[Link] {
        &[]
    }
}

impl NodalSystem for Mesh {
    fn diagonal(&self) -> &[f64] {
        &self.diag
    }

    fn contacts(&self) -> &[Contact] {
        &self.contacts
    }

    /// `(Ax)_k`: the current leaving unknown `k` towards every neighbour and
    /// terminal, with unit sheet conductance.
    fn apply(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.centres.len()];
        for k in 0..self.centres.len() {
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

fn validate_conductor(conductor: &Conductor) -> Result<(Vec<Segment>, Vec<Vec<Segment>>), Error> {
    if !(conductor.sheet_resistance.is_finite() && conductor.sheet_resistance > 0.0) {
        return Err(Error::SheetResistance(conductor.sheet_resistance));
    }
    Ok(validate_region(&conductor.outline, &conductor.holes)?)
}

/// Checks one outline-with-holes region and hands back its edge lists,
/// the outline first and then each hole in input order. The outline is a
/// simple ring; every hole is a simple ring strictly inside the outline
/// that meets neither the outline nor another hole, at a point included.
pub(crate) fn validate_region(
    outline: &[Point],
    holes: &[Vec<Point>],
) -> Result<(Vec<Segment>, Vec<Vec<Segment>>), RegionError> {
    validate_region_with(outline, holes, |_, source| source)
}

/// As `validate_region`, with the input ring index available to the caller
/// even for faults such as self-intersections that only name edge indices.
pub(crate) fn validate_region_with<E>(
    outline: &[Point],
    holes: &[Vec<Point>],
    invalid: impl Fn(Option<usize>, RegionError) -> E,
) -> Result<(Vec<Segment>, Vec<Vec<Segment>>), E> {
    let outline = validate_polygon(outline, None).map_err(|e| invalid(None, e))?;
    let mut validated: Vec<Vec<Segment>> = Vec::with_capacity(holes.len());
    let mut extents: Vec<Extent> = Vec::with_capacity(holes.len());
    for (h, hole) in holes.iter().enumerate() {
        let in_hole = |source| invalid(Some(h), source);
        let segments = validate_polygon(hole, Some(h)).map_err(in_hole)?;
        if outline.iter().any(|o| segments.iter().any(|s| o.meets(*s)))
            || !contains(&outline, segments[0].a)
        {
            return Err(in_hole(RegionError::HoleTouchesBoundary { hole: h }));
        }
        let extent = Extent::of(&segments);
        for (other, earlier) in validated.iter().zip(&extents) {
            if extent.overlaps(*earlier)
                && (segments.iter().any(|s| other.iter().any(|t| s.meets(*t)))
                    || contains(&segments, other[0].a)
                    || contains(other, segments[0].a))
            {
                return Err(in_hole(RegionError::HoleTouchesBoundary { hole: h }));
            }
        }
        validated.push(segments);
        extents.push(extent);
    }
    Ok((outline, validated))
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

/// Refuses fewer than `minimum` terminals and any terminal that is blank,
/// repeated or out of range.
fn check_terminals<'a>(
    terminals: impl Iterator<Item = &'a Terminal> + Clone,
    minimum: usize,
) -> Result<(), Error> {
    let count = terminals.clone().count();
    if count < minimum {
        return Err(Error::TooFewTerminals(count));
    }
    let mut names = std::collections::HashSet::new();
    for (t, terminal) in terminals.enumerate() {
        if terminal.name.trim().is_empty() {
            return Err(Error::BlankTerminalName(t));
        }
        if !names.insert(&terminal.name) {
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

mod cut_cells;
mod stitch;
pub(crate) use cut_cells::footprint_reaches;
pub use stitch::{
    extract_multilayer, extract_multilayer_mesh, solve_multilayer_field, MultilayerExtraction,
    MultilayerField, MultilayerFieldSample, ViaCut,
};
pub(crate) use stitch::{extract_multilayer_mesh_split, LayerLocator};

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
    mesh: &impl NodalSystem,
    solver: &Solver,
    b: &[f64],
    label: &str,
) -> Result<Converged, Error> {
    let inverse: Vec<f64> = mesh.diagonal().iter().map(|d| 1.0 / d).collect();
    let max_iterations = solver
        .max_iterations
        .unwrap_or_else(|| 100 + 20 * mesh.diagonal().len());
    pcg(solver.tolerance, max_iterations, &inverse, b, |p| {
        mesh.apply(p)
    })
    .map_err(|(done, residual)| Error::NoConvergence {
        terminal: label.to_string(),
        iterations: done,
        residual,
    })
}

/// Whether the branches `edges` join every one of the `n_t` terminals, at
/// least one, so that each pair has a finite effective resistance.
fn joins_terminals(n_t: usize, edges: &[ResistorEdge]) -> bool {
    let mut reached = vec![false; n_t];
    let mut frontier = vec![0];
    reached[0] = true;
    while let Some(a) = frontier.pop() {
        for edge in edges.iter().filter(|e| e.a == a || e.b == a) {
            let other = if edge.a == a { edge.b } else { edge.a };
            if !reached[other] {
                reached[other] = true;
                frontier.push(other);
            }
        }
    }
    reached.iter().all(|&r| r)
}

/// Extracts the terminal conductance matrix of `conductor` as its layer
/// etches it: [`Conductor::biased`] moves it by an etch bias of
/// `etch_bias_um` micrometres, on a database unit of `dbu_um` micrometres,
/// and [`extract`] solves the result. See [Etch bias](#etch-bias).
///
/// # Errors
///
/// Those of [`Conductor::biased`] and of [`extract`].
pub fn extract_biased(
    conductor: &Conductor,
    etch_bias_um: f64,
    dbu_um: f64,
    mesh: &MeshControl,
    solver: &Solver,
) -> Result<Extraction, Error> {
    extract(&conductor.biased(etch_bias_um, dbu_um)?, mesh, solver)
}

/// Extracts the terminal conductance matrix of `conductor`.
///
/// # Errors
///
/// Every geometric, mesh and solver fault is an [`Error`]; nothing is
/// returned for a conductor that is not one connected region, a terminal off
/// its boundary, a solve that does not converge or a network that leaves a
/// terminal without a branch to any other.
pub fn extract(
    conductor: &Conductor,
    mesh: &MeshControl,
    solver: &Solver,
) -> Result<Extraction, Error> {
    check_mesh_control(mesh)?;
    check_terminals(conductor.terminals.iter(), 2)?;
    let mesh = layer_mesh(conductor, mesh, 1, &mut [])?;
    let names = conductor.terminals.iter().map(|t| t.name.clone()).collect();
    let network = reduce(&mesh, names, mesh.cells, conductor.sheet_resistance, solver)?;
    Ok(Extraction {
        terminals: network.terminals,
        conductance: network.conductance,
        effective_resistance: network.effective_resistance,
        edges: network.edges,
        diagnostics: network.diagnostics,
        sheet_resistance: conductor.sheet_resistance,
        mesh,
        solver: *solver,
    })
}

fn layer_mesh(
    conductor: &Conductor,
    control: &MeshControl,
    split: usize,
    landings: &mut [cut_cells::Landing],
) -> Result<Mesh, Error> {
    let (outline, holes) = validate_conductor(conductor)?;
    let boundaries: Vec<_> = outline
        .into_iter()
        .chain(holes.into_iter().flatten())
        .collect();
    cut_cells::build_mesh(conductor, &boundaries, control, split, landings)
}

/// Reduced terminal network of a coupled extraction, in physical units.
#[derive(Debug, Clone)]
pub struct TerminalNetwork {
    /// Layer input order, then terminal order within each conductor.
    pub terminals: Vec<String>,
    /// Row-major terminal admittance matrix in siemens.
    pub conductance: Vec<f64>,
    /// Row-major pairwise resistances in ohms with the other terminals floating.
    pub effective_resistance: Vec<f64>,
    /// Equivalent resistor edges after eliminating all interior nodes.
    pub edges: Vec<ResistorEdge>,
    pub diagnostics: Diagnostics,
}

impl TerminalNetwork {
    pub fn terminal_count(&self) -> usize {
        self.terminals.len()
    }

    pub fn conductance_at(&self, row: usize, column: usize) -> f64 {
        self.conductance[row * self.terminal_count() + column]
    }

    pub fn effective_resistance_at(&self, row: usize, column: usize) -> f64 {
        self.effective_resistance[row * self.terminal_count() + column]
    }
}

fn reduce(
    mesh: &impl NodalSystem,
    terminals: Vec<String>,
    cells: usize,
    resistance_scale: f64,
    solver: &Solver,
) -> Result<TerminalNetwork, Error> {
    let n_t = terminals.len();
    let mut raw = vec![0.0; n_t * n_t];
    let mut iterations = Vec::with_capacity(n_t);
    let mut residuals = Vec::with_capacity(n_t);
    for (t, terminal) in terminals.iter().enumerate() {
        let mut b = vec![0.0; mesh.diagonal().len()];
        for c in mesh.contacts() {
            if c.terminal == t {
                b[c.cell] += c.g;
            }
        }
        let solved = solve_interior(mesh, solver, &b, terminal)?;
        for c in mesh.contacts() {
            let v = if c.terminal == t { 1.0 } else { 0.0 };
            raw[c.terminal * n_t + t] += c.g * (v - solved.x[c.cell]);
        }
        iterations.push(solved.iterations);
        residuals.push(solved.residual);
    }

    for &Link { a, b, g } in mesh.terminal_links() {
        raw[a * n_t + a] += g;
        raw[b * n_t + b] += g;
        raw[a * n_t + b] -= g;
        raw[b * n_t + a] -= g;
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

    let mut edges = Vec::new();
    for a in 0..n_t {
        for b in a + 1..n_t {
            let g = -conductance[a * n_t + b] / resistance_scale;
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
    if !joins_terminals(n_t, &edges) {
        return Err(Error::UncoupledTerminals);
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
    Ok(TerminalNetwork {
        terminals,
        conductance: conductance.iter().map(|y| y / resistance_scale).collect(),
        effective_resistance: effective_resistance
            .iter()
            .map(|r| r * resistance_scale)
            .collect(),
        edges,
        diagnostics: Diagnostics {
            cells,
            unknowns: mesh.diagonal().len(),
            iterations,
            residuals,
            symmetry_error: symmetry_error / resistance_scale,
            passivity_correction: passivity_correction / resistance_scale,
            row_sum_error: row_sum_error / resistance_scale,
        },
    })
}
