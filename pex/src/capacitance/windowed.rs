//! Capacitance of a mesh too large for one dense solve, window by window.
//!
//! [`solve_windowed`] (one dielectric, as [`solve`](super::solve)) and
//! [`solve_windowed_stratified`] (dielectric slabs, as
//! [`solve_stratified`](super::solve_stratified)) assemble the Maxwell
//! matrix of a [`PanelMesh`] from many small dense solves. There is no
//! windowed form of [`solve_admittance`](super::solve_admittance).
//!
//! # Method
//!
//! *Sections.* The plane of the drawing is cut into square tiles of side
//! [`WindowControl::section_um`], counted from the least `x` and `y` of the
//! mesh. A section is the panels of one conductor whose centroids lie in one
//! tile, on any layer. Every panel is in exactly one section, so a long
//! conductor is divided and its sections add up to it. An infinite side
//! leaves each conductor whole.
//!
//! *Windows.* The window of a section is every panel, of any conductor, its
//! own included, whose bounding box in the drawing lies within
//! [`WindowControl::halo_um`] of the bounding box of some panel of the
//! section. The distance is measured in the drawing alone, so no shape is
//! left out for its height.
//!
//! *A shape the halo cuts* is cut between panels: a panel is in the window
//! whole or not at all. No new edge is drawn, so a cut adds no sidewall and
//! no [edge grading](super::MeshControl::edge_grading), and a sloped edge
//! needs no point off the grid. The window therefore ends where the mesh
//! has a panel boundary, and a mesh with coarse panels has a coarse halo.
//!
//! *One row per section.* The conductors of a window are each an
//! equipotential. By reciprocity, the charge on the section per volt on
//! conductor `j` is the charge that the panels of `j` carry when the section
//! alone is held at one volt and every other panel at zero, so each window
//! takes one solve whatever it holds. The sum over the sections of a
//! conductor is its row.
//!
//! *Combining.* Rows `i` and `j` are solved in different windows and give
//! two estimates of one coupling. The matrix holds their arithmetic mean,
//! and [`Windowed::asymmetry`] reports the pair that differed most before
//! it, relative to `√(C[i][i] C[j][j])`.
//!
//! *Invariants.* The returned matrix is symmetric, and it is refused as a
//! [`WindowError::Inconsistent`] if an entry off its diagonal is above zero,
//! or a row sum below it, by more than 1e-12 of the largest diagonal entry,
//! the tolerance of the dense solve. A matrix that passes is diagonally
//! dominant with a non-negative diagonal, so positive semidefinite. Nothing
//! is clamped. Windows that each would pass can fail together, since the
//! entries of a row come from several of them; a finer mesh or a wider halo
//! is the remedy.
//!
//! # What is dropped
//!
//! Metal outside a window is absent from it: it neither couples to the
//! section nor screens it. A pair of conductors of which neither's own
//! windows hold the other has a coupling of exactly zero and is listed in
//! [`Windowed::dropped`], even when both are in a window of a third
//! conductor. A conductor that a window holds only in part is
//! coupled through that part alone and is not listed.
//! [`Windowed::complete`] says whether every window held the whole mesh, in
//! which case nothing at all was dropped. The result repeats the halo and
//! the section side it was solved with.
//!
//! # Floating metal
//!
//! The conductors of [`PanelMesh::floating`] are eliminated in every
//! window as the dense solve eliminates them
//! ([capacitance](super#floating-conductors)), by the
//! constraint of zero net charge on the panels of each that the window
//! holds, in place of a potential. A floating conductor has no section
//! and is never excited: each window takes its solves for the sections
//! it is built for and one for each floating conductor it holds, whose
//! column is kept with the factor of the window; the charge of every
//! panel, floating or not, is that of the section alone at one volt with
//! the floating metal in the window left to float. [`Windowed::conductors`]
//! names the conductors that do not float, alone, and the result has no
//! row or column for the rest.
//!
//! *A piece the halo cuts.* A floating conductor that reaches past the
//! edge of a window is eliminated through the panels the window holds of
//! it, as a smaller piece of its own that carries no net charge there.
//! The part beyond the halo is absent from the window as any metal
//! outside it is: it neither couples nor screens, and the part inside
//! takes the potential of the isolated piece, not that of the whole
//! conductor, which the outside part would share. Every floating
//! conductor that at least one window held only in part is named in
//! [`Windowed::cut_floating`]; a window that holds the whole mesh, as
//! [`Windowed::complete`] says, cuts none. The error is that of the halo
//! and falls as the halo grows, with the rest.
//!
//! `cargo test --test floating -- --nocapture` prints it for a fill
//! pattern: two thin wires of 40 by 0.5 µm at `y = 0` and `2`, twenty
//! floating squares of 1 µm between them at a pitch of 2 µm, in cells of
//! 0.5 µm (240 panels), `ε_r` 3.9, the ground plane at `z = 0`, the error
//! as above against the dense solve with the fill floating.
//!
//! | `halo_um` | Wires whole: error, squares cut | In sections of 2.5 µm: error, squares cut |
//! |-----------|----------------------------------|------------------------------------------|
//! | 0.5 | 8.22e-2, 20 | 8.22e-2, 20 |
//! | 1.0 | 8.22e-2, 0 | 8.22e-2, 6 |
//! | 1.5 | 1.4e-17, 0 | 2.04e-2, 8 |
//! | 2.0 | 1.4e-17, 0 | 1.02e-2, 8 |
//! | 2.5 | 1.4e-17, 0 | 5.74e-3, 4 |
//! | 3.5 | 1.4e-17, 0 | 3.69e-3, 6 |
//! | 5.0 | 1.4e-17, 0 | 2.09e-3, 4 |
//!
//! The wires whole, a halo of 1.5 µm takes the other wire and every
//! square into every window, and the error is roundoff. In sections the
//! edge of a window falls inside the squares along the wire at every
//! halo: they are cut, each eliminated through the panels the window
//! holds of it, and the further the edge lies from the section the less
//! they matter, so the error falls with the halo as the error of the
//! wires' own far sections does.
//!
//! The default is the same as ever where nothing floats: a conductor of
//! the input that no net holds and is not named floating is held at zero
//! volts while others are excited, exactly as in the dense solve.
//!
//! # Result and order
//!
//! Conductor IDs must be unique so that each row and dropped pair is
//! unambiguous. [`Windowed::conductors`] is sorted by ID, the conductors
//! that float left out, and panels are ordered by conductor and vertices
//! before anything is summed. The same
//! shapes drawn in any order give the same result bit for bit. A [`Windowed`] holds no panel
//! charges. [`pex::rc`](crate::rc) takes the charge of every panel of every
//! window as it is solved, in that order, and files it at once under the
//! node that holds the panel ([windowed](crate::rc#windows)), so the same
//! shapes give it the same network bit for bit and no table over
//! conductors and panels is ever formed.
//!
//! # Cost and limits
//!
//! Each window must fit the dense limit of 8192 panels; all are sized before
//! any is solved, and the first too large, at which the sizing stops, is a
//! [`WindowError::Solve`] of [`SolveError::TooManyPanels`]. Choose a shorter section or halo then. The
//! checks of the whole mesh still compare every pair of panels, and the
//! result is a dense matrix over conductors. No runtime is claimed here.
//!
//! # Error against the halo
//!
//! `cargo test --release -p pex --test windowed -- --nocapture` prints the
//! figures below. The geometry of the halo table is nine parallel thin
//! sheets, 0.5 µm wide and 10 µm long at a pitch of 1 µm, on the mid-plane
//! `z = 0.65 µm`, in cells of 0.5 µm (180 panels), `ε_r` 3.9, the default
//! [`SolveControl`], each conductor whole. The error is the largest
//! `|C_windowed[i][j] − C_dense[i][j]| / √(C_dense[i][i] C_dense[j][j])`
//! over all entries, dropped ones included.
//!
//! | `halo_um` | Ground plane at `z = 0` | [`Boundary::Open`] |
//! |-----------|-------------------------|--------------------|
//! | 0.5 | 2.18e-2 | 8.81e-2 |
//! | 1.5 | 9.58e-3 | 4.56e-2 |
//! | 2.5 | 5.05e-3 | 2.88e-2 |
//! | 4.5 | 1.98e-3 | 2.01e-2 |
//! | 6.5 | 1.18e-3 | 2.01e-2 |
//! | 7.5 (the whole layout) | 5.0e-17 | 1.2e-16 |
//!
//! *Sections.* Three such lines, 40 µm long (240 panels), over the ground
//! plane, with `halo_um` 4, which takes all three across the bus, so a
//! window lacks only the far length of the lines:
//!
//! | `section_um` | Windows | Panels of the largest | Error |
//! |--------------|---------|-----------------------|-------|
//! | 40 | 3 | 240 | 2.6e-17 |
//! | 20 | 6 | 145 | 3.55e-4 |
//! | 10 | 12 | 110 | 8.61e-4 |
//! | 5 | 24 | 80 | 1.43e-3 |
//!
//! *Above the dense limit.* 260 lines 4 µm long in cells of 0.25 µm (8320
//! panels), over the ground plane, with `halo_um` 2.5: the self
//! capacitances of all lines but the four at each side agree within 4e-14 of
//! each other, and their couplings to the next line within 8e-14. Against
//! the middle line of a dense solve of nine such lines they differ by
//! 4.7e-5 and 4.1e-4.
//!
//! The convergence these figures show is for these two boundaries on this
//! geometry. Over a ground plane the plane screens distant charge. With
//! [`Boundary::Open`] nothing does, and the error is several times larger
//! at every halo short of the layout.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::fmt;

use super::{
    assembled, refined, stratified, substitute, validated, Boundary, Eliminated, Facet, Medium,
    PanelMesh, Rules, SolveControl, SolveError, StratifiedMedium, BRANCH_FLOOR, EPSILON_0,
    MAX_SOLVE_PANELS, MICROMETRE,
};

/// How a mesh is divided into windows.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WindowControl {
    /// Distance in the drawing, in micrometres, within which metal enters
    /// the window of a section. Not negative; infinite takes everything.
    pub halo_um: f64,
    /// Side of the square tiles that divide a conductor into sections, in
    /// micrometres. Positive; infinite leaves each conductor whole.
    pub section_um: f64,
}

/// The two estimates of one coupling that differed most.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Asymmetry {
    /// The lower conductor index of the pair.
    pub row: usize,
    /// The higher conductor index of the pair.
    pub column: usize,
    /// The entry in farads from the windows of conductor `row`.
    pub from_row: f64,
    /// The entry in farads from the windows of conductor `column`.
    pub from_column: f64,
    /// `|from_row − from_column|` over the geometric mean of the two
    /// diagonal entries.
    pub relative: f64,
}

/// Result of a windowed solve.
#[derive(Debug, Clone, PartialEq)]
pub struct Windowed {
    /// Conductor IDs in byte order, the order of `matrix`.
    pub conductors: Vec<String>,
    /// Maxwell capacitance matrix in farads, symmetric.
    pub matrix: Vec<Vec<f64>>,
    /// The halo and section side used.
    pub control: WindowControl,
    /// Number of windows solved, one for each section.
    pub windows: usize,
    /// Panels of the largest window.
    pub largest_window: usize,
    /// Whether every window held every panel, so nothing was dropped.
    pub complete: bool,
    /// Pairs of conductor indices, lower first, neither of which has a
    /// window that held the other: their coupling was dropped and reads
    /// zero. The indices are into `conductors`;
    /// [`dropped_pairs`](Self::dropped_pairs) gives the conductors by ID.
    pub dropped: Vec<[usize; 2]>,
    /// The largest disagreement before the two estimates of a coupling were
    /// combined; `None` when no pair of conductors shared a window.
    pub asymmetry: Option<Asymmetry>,
    /// The floating conductors that at least one window held only in part,
    /// by ID in byte order: each was eliminated through the panels the
    /// window held, as a smaller piece of its own, and the part the halo
    /// did not reach was absent from that window, as
    /// [Floating metal](#floating-metal) says. Empty in a
    /// [`complete`](Self::complete) solve.
    pub cut_floating: Vec<String>,
}

impl Windowed {
    /// The pairs whose coupling was dropped, each the IDs of its two
    /// conductors, the lower in byte order first; the pairs of
    /// [`dropped`](Self::dropped) by name.
    pub fn dropped_pairs(&self) -> impl Iterator<Item = [&str; 2]> + '_ {
        self.dropped
            .iter()
            .map(|&[a, b]| [self.conductors[a].as_str(), self.conductors[b].as_str()])
    }
}

/// Why a windowed solve returned no matrix.
#[derive(Debug, Clone, PartialEq)]
pub enum WindowError {
    /// `halo_um` is negative or NaN.
    InvalidHalo(f64),
    /// `section_um` is not positive, or is NaN.
    InvalidSection(f64),
    /// Two conductors of the input mesh have the same ID.
    DuplicateConductorId { conductor: String },
    /// A check of the mesh or a solve failed. Panel indices are those of the
    /// input mesh; `conductor` names the conductor whose window failed, and
    /// is `None` for a fault of the whole mesh.
    Solve {
        conductor: Option<String>,
        error: SolveError,
    },
    /// The assembled matrix is not that of a physical network. For `row`
    /// other than `column`, `value` is a positive entry in farads; for `row`
    /// equal to `column` it is a negative row sum. Indices are into the
    /// sorted conductor IDs.
    Inconsistent {
        row: usize,
        column: usize,
        value: f64,
    },
}

impl fmt::Display for WindowError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidHalo(halo) => write!(f, "halo_um must not be negative, got {halo}"),
            Self::InvalidSection(side) => write!(f, "section_um must be positive, got {side}"),
            Self::DuplicateConductorId { conductor } => write!(
                f,
                "the panel mesh holds conductor {conductor:?} more than once"
            ),
            Self::Solve {
                conductor: Some(conductor),
                error,
            } => write!(f, "window of conductor `{conductor}`: {error}"),
            Self::Solve {
                conductor: None,
                error,
            } => error.fmt(f),
            Self::Inconsistent { row, column, value } if row == column => write!(
                f,
                "windowed matrix has a negative row sum {value:e} F at conductor {row}; \
                 refine the mesh or widen the halo"
            ),
            Self::Inconsistent { row, column, value } => write!(
                f,
                "windowed matrix has a positive entry {value:e} F between conductors {row} \
                 and {column}; refine the mesh or widen the halo"
            ),
        }
    }
}

impl std::error::Error for WindowError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Solve { error, .. } => Some(error),
            _ => None,
        }
    }
}

/// The dielectric of a windowed solve: the medium of [`solve_windowed`]
/// or that of [`solve_windowed_stratified`]. For `pex::rc`, which takes
/// the charge of every panel of every window through [`solve_retaining`].
#[derive(Clone, Copy)]
pub(crate) enum Dielectric<'a> {
    /// One homogeneous dielectric.
    Homogeneous(&'a Medium),
    /// Dielectric slabs.
    Stratified(&'a StratifiedMedium),
}

/// [`solve`](super::solve) window by window, as the
/// [module documentation](self) describes.
///
/// # Errors
///
/// An invalid [`WindowControl`], every fault [`solve`](super::solve) finds
/// in the medium, the settings and the mesh, a repeated conductor ID,
/// a window above the dense limit or one that does not solve, and an
/// assembled matrix that breaks an invariant are each a [`WindowError`].
pub fn solve_windowed(
    panels: &PanelMesh,
    medium: &Medium,
    window: &WindowControl,
    control: &SolveControl,
) -> Result<Windowed, WindowError> {
    solve_retaining(
        &OrderedMesh::new(panels)?,
        &Dielectric::Homogeneous(medium),
        window,
        control,
        |_, _, _| {},
    )
}

/// [`solve_stratified`](super::solve_stratified) window by window, as the
/// [module documentation](self) describes. The dielectric slabs and the
/// backside are those of the whole stack in every window.
///
/// # Errors
///
/// As [`solve_windowed`], with the faults of
/// [`solve_stratified`](super::solve_stratified).
pub fn solve_windowed_stratified(
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    window: &WindowControl,
    control: &SolveControl,
) -> Result<Windowed, WindowError> {
    solve_retaining(
        &OrderedMesh::new(panels)?,
        &Dielectric::Stratified(medium),
        window,
        control,
        |_, _, _| {},
    )
}

/// The canonical order shared by the window solves and the RC join.
pub(crate) struct OrderedMesh<'a> {
    panels: &'a PanelMesh,
    /// Input conductor indices in ID order.
    names: Vec<usize>,
    /// Matrix row of each input conductor.
    pub(crate) rank: Vec<usize>,
    /// The row of each conductor in ID order among those that do not
    /// float, `None` for one that floats: it has no row and no column.
    pub(crate) held: Vec<Option<usize>>,
    /// Input panel indices in conductor and vertex order.
    pub(crate) panel_order: Vec<usize>,
}

impl<'a> OrderedMesh<'a> {
    pub(crate) fn new(panels: &'a PanelMesh) -> Result<Self, WindowError> {
        let mut names: Vec<usize> = (0..panels.conductors.len()).collect();
        names.sort_by(|&a, &b| panels.conductors[a].cmp(&panels.conductors[b]));
        for pair in names.windows(2) {
            if panels.conductors[pair[0]] == panels.conductors[pair[1]] {
                return Err(WindowError::DuplicateConductorId {
                    conductor: panels.conductors[pair[0]].clone(),
                });
            }
        }
        let mut rank = vec![0; names.len()];
        for (place, &conductor) in names.iter().enumerate() {
            rank[conductor] = place;
        }
        let mut next = 0;
        let held: Vec<Option<usize>> = names
            .iter()
            .map(|&conductor| {
                if panels.floating.contains(&conductor) {
                    None
                } else {
                    let row = next;
                    next += 1;
                    Some(row)
                }
            })
            .collect();
        // Check the indices before using them to order the panels.
        for (index, panel) in panels.panels.iter().enumerate() {
            if panel.conductor >= rank.len() {
                return Err(WindowError::Solve {
                    conductor: None,
                    error: SolveError::UnknownConductor {
                        panel: index,
                        conductor: panel.conductor,
                    },
                });
            }
        }
        let mut panel_order: Vec<usize> = (0..panels.panels.len()).collect();
        panel_order.sort_by(|&a, &b| {
            let (p, q) = (&panels.panels[a], &panels.panels[b]);
            rank[p.conductor].cmp(&rank[q.conductor]).then_with(|| {
                p.vertices
                    .iter()
                    .flatten()
                    .zip(q.vertices.iter().flatten())
                    .map(|(x, y)| x.total_cmp(y))
                    .find(|order| order.is_ne())
                    .unwrap_or_else(|| p.vertices.len().cmp(&q.vertices.len()))
            })
        });
        Ok(Self {
            panels,
            names,
            rank,
            held,
            panel_order,
        })
    }
}

/// [`solve_windowed`] or [`solve_windowed_stratified`] by `dielectric`,
/// and, as each window is solved, `retain` given the charge of every panel
/// of the window in coulombs: the conductor of the excited section and the
/// panel, both indices into the input [`PanelMesh`], and the charge, which
/// is that on the panel with the section alone at one volt and every other
/// panel of the window at zero. The panels come section by section, in
/// order of conductor and tile, and within a window in the canonical order,
/// so the same shapes drawn in any order give the same calls with the same
/// bits.
pub(crate) fn solve_retaining(
    mesh: &OrderedMesh<'_>,
    dielectric: &Dielectric<'_>,
    window: &WindowControl,
    control: &SolveControl,
    retain: impl FnMut(usize, usize, f64),
) -> Result<Windowed, WindowError> {
    let whole = |error| WindowError::Solve {
        conductor: None,
        error,
    };
    match dielectric {
        Dielectric::Homogeneous(medium) => {
            if !(medium.epsilon_r.is_finite() && medium.epsilon_r > 0.0) {
                return Err(whole(SolveError::InvalidPermittivity(medium.epsilon_r)));
            }
            let ground = match medium.boundary {
                Boundary::Open => None,
                Boundary::GroundPlane { z_um } if z_um.is_finite() => Some(z_um * MICROMETRE),
                Boundary::GroundPlane { z_um } => {
                    return Err(whole(SolveError::InvalidGroundPlane(z_um)));
                }
            };
            windowed(
                mesh,
                window,
                control,
                ground,
                medium.epsilon_r,
                None,
                retain,
            )
        }
        Dielectric::Stratified(medium) => {
            let insulating;
            let medium = if medium.is_lossless() {
                medium
            } else {
                insulating = medium.electrostatic();
                &insulating
            };
            if medium.bounds.is_empty() {
                return windowed(
                    mesh,
                    window,
                    control,
                    medium.ground,
                    medium.eps[0],
                    None,
                    retain,
                );
            }
            windowed(
                mesh,
                window,
                control,
                medium.ground,
                1.0,
                Some(medium),
                retain,
            )
        }
    }
}

/// The bounding box of a facet in the drawing, `[x0, y0, x1, y1]`.
fn footprint(facet: &Facet) -> [f64; 4] {
    let mut extent = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for corner in &facet.corners {
        for axis in 0..2 {
            extent[axis] = extent[axis].min(corner[axis]);
            extent[axis + 2] = extent[axis + 2].max(corner[axis]);
        }
    }
    extent
}

/// Distance between two boxes of the drawing, zero where they meet.
fn distance(a: [f64; 4], b: [f64; 4]) -> f64 {
    let apart = |axis: usize| (a[axis] - b[axis + 2]).max(b[axis] - a[axis + 2]).max(0.0);
    apart(0).hypot(apart(1))
}

/// One section of a conductor and the panels of its window, both as
/// ascending positions in the canonical order.
struct Section {
    conductor: usize,
    window: Vec<usize>,
    panels: Vec<usize>,
}

/// The first window of more panels than one dense solve takes.
#[derive(Debug, PartialEq, Eq)]
struct Oversized {
    conductor: usize,
    panels: usize,
}

/// A factored window: its panels, their facets and areas, the potential
/// matrix with the diagonal of its factor, and its floating conductors,
/// eliminated against that factor.
struct Factored<'a> {
    of: &'a [usize],
    held: Vec<Facet>,
    areas: Vec<f64>,
    matrix: Vec<f64>,
    diagonal: Vec<f64>,
    eliminated: Option<Eliminated<f64>>,
}

/// `error` of a window, its panel indices turned into those of the input.
fn of_input(error: SolveError, input: &[usize]) -> SolveError {
    match error {
        SolveError::IntegralNotConverged { first, second } => SolveError::IntegralNotConverged {
            first: input[first],
            second: input[second],
        },
        SolveError::Singular { panel } => SolveError::Singular {
            panel: input[panel],
        },
        other => other,
    }
}

fn windowed(
    mesh: &OrderedMesh<'_>,
    window: &WindowControl,
    control: &SolveControl,
    ground: Option<f64>,
    epsilon_scale: f64,
    layered: Option<&StratifiedMedium>,
    mut retain: impl FnMut(usize, usize, f64),
) -> Result<Windowed, WindowError> {
    if window.halo_um.is_nan() || window.halo_um < 0.0 {
        return Err(WindowError::InvalidHalo(window.halo_um));
    }
    if window.section_um.is_nan() || window.section_um <= 0.0 {
        return Err(WindowError::InvalidSection(window.section_um));
    }
    let OrderedMesh {
        panels,
        names,
        rank,
        held: rows_of,
        panel_order: input,
    } = mesh;
    let (facets, images) =
        validated(panels, control, ground, layered, usize::MAX).map_err(|error| {
            WindowError::Solve {
                conductor: None,
                error,
            }
        })?;

    // Every conductor in ID order, held or floating, for the errors and
    // the panels of the floating ones.
    let ids: Vec<String> = names
        .iter()
        .map(|&i| panels.conductors[i].clone())
        .collect();
    let owner: Vec<usize> = input
        .iter()
        .map(|&i| rank[panels.panels[i].conductor])
        .collect();
    let ordered: Vec<Facet> = input.iter().map(|&i| facets[i].clone()).collect();
    let mirrored: Vec<Facet> = if images.is_empty() {
        Vec::new()
    } else {
        input.iter().map(|&i| images[i].clone()).collect()
    };
    // The floating conductors, in ID order, with their panels.
    let floating: Vec<(usize, Vec<usize>)> = (0..ids.len())
        .filter(|&r| rows_of[r].is_none())
        .map(|r| (r, (0..ordered.len()).filter(|&p| owner[p] == r).collect()))
        .collect();

    let sections =
        sections(&ordered, &owner, rows_of, window, MAX_SOLVE_PANELS).map_err(|over| {
            WindowError::Solve {
                conductor: Some(ids[over.conductor].clone()),
                error: SolveError::TooManyPanels {
                    panels: over.panels,
                    limit: MAX_SOLVE_PANELS,
                },
            }
        })?;

    let count = ids.len() - floating.len();
    let rules = Rules::new();
    let mut kernel = layered.map(|medium| stratified::Kernel::lossless(medium, &ordered));
    let scale = 4.0 * PI * EPSILON_0 * epsilon_scale;
    let mut rows = vec![vec![0.0; count]; count];
    let mut shared = BTreeSet::new();
    // The floating conductors a window held only in part.
    let mut cut = BTreeSet::new();
    // Neighbouring sections often share a window, whose factor is kept.
    let mut last: Option<Factored<'_>> = None;
    for section in &sections {
        // An error of this window, under the conductor `conductor` names
        // in ID order, its panel indices those of the input.
        let window_error = |conductor: usize, error: SolveError| {
            let input: Vec<usize> = section.window.iter().map(|&p| input[p]).collect();
            WindowError::Solve {
                conductor: Some(ids[conductor].clone()),
                error: of_input(error, &input),
            }
        };
        let failed = |error| window_error(section.conductor, error);
        let factored = match last.take() {
            Some(factored) if factored.of == section.window => factored,
            _ => {
                let held: Vec<Facet> = section.window.iter().map(|&p| ordered[p].clone()).collect();
                let below: Vec<Facet> = if mirrored.is_empty() {
                    Vec::new()
                } else {
                    section
                        .window
                        .iter()
                        .map(|&p| mirrored[p].clone())
                        .collect()
                };
                let (matrix, diagonal) =
                    assembled(&held, &below, ground, &mut kernel, &rules, control)
                        .map_err(failed)?;
                let areas: Vec<f64> = held.iter().map(|facet| facet.area).collect();
                // The floating conductors of the window through the panels
                // it holds of each; a conductor it holds in part is cut.
                let mut groups = Vec::new();
                let mut conductors = Vec::new();
                for &(conductor, ref panels) in &floating {
                    // The panels of the window, as positions in it.
                    let inside: Vec<usize> = panels
                        .iter()
                        .copied()
                        .filter_map(|p| section.window.binary_search(&p).ok())
                        .collect();
                    if !inside.is_empty() && inside.len() < panels.len() {
                        cut.insert(ids[conductor].clone());
                    }
                    if !inside.is_empty() {
                        groups.push(inside);
                        conductors.push(conductor);
                    }
                }
                let eliminated = if groups.is_empty() {
                    None
                } else {
                    let mut solve = |rhs: Vec<f64>, excited: usize| {
                        refined(&matrix, &held, &rhs, control, excited, |rhs| {
                            substitute(&matrix, &diagonal, held.len(), rhs)
                        })
                    };
                    Some(
                        Eliminated::new(groups, conductors, &areas, scale, &mut solve).map_err(
                            |error| match error {
                                SolveError::FloatingSingular { conductor }
                                | SolveError::NotConverged { conductor, .. } => {
                                    window_error(conductor, error)
                                }
                                error => window_error(section.conductor, error),
                            },
                        )?,
                    )
                };
                Factored {
                    of: &section.window,
                    held,
                    areas,
                    matrix,
                    diagonal,
                    eliminated,
                }
            }
        };
        let row = rows_of[section.conductor].expect("a section is of a held conductor");
        let (held, areas, matrix, diagonal, eliminated) = (
            &factored.held,
            &factored.areas,
            &factored.matrix,
            &factored.diagonal,
            &factored.eliminated,
        );
        let mut rhs = vec![0.0; held.len()];
        for panel in &section.panels {
            if let Ok(local) = section.window.binary_search(panel) {
                rhs[local] = held[local].area;
            }
        }
        let solved = refined(matrix, held, &rhs, control, section.conductor, |rhs| {
            substitute(matrix, diagonal, held.len(), rhs)
        })
        .map_err(failed)?;
        let density = match eliminated {
            Some(eliminated) => eliminated.reduce(&solved, areas, scale),
            None => solved,
        };
        for ((&panel, x), facet) in section.window.iter().zip(&density).zip(held.iter()) {
            let other = owner[panel];
            let charge = scale * x * facet.area;
            // A floating conductor takes the charge it takes, which no
            // row holds; its panels still give it to the join.
            if let Some(column) = rows_of[other] {
                rows[row][column] += charge;
                if column != row {
                    shared.insert([row.min(column), row.max(column)]);
                }
            }
            retain(names[section.conductor], input[panel], charge);
        }
        last = Some(factored);
    }

    let (matrix, asymmetry) = combined(&rows, &shared);
    check(&matrix)?;
    let conductors: Vec<String> = names
        .iter()
        .zip(rows_of.iter())
        .filter(|(_, row)| row.is_some())
        .map(|(&i, _)| panels.conductors[i].clone())
        .collect();
    Ok(Windowed {
        dropped: (0..count)
            .flat_map(|i| (i + 1..count).map(move |j| [i, j]))
            .filter(|pair| !shared.contains(pair))
            .collect(),
        complete: sections.iter().all(|s| s.window.len() == ordered.len()),
        windows: sections.len(),
        largest_window: sections.iter().map(|s| s.window.len()).max().unwrap_or(0),
        control: *window,
        conductors,
        matrix,
        asymmetry,
        cut_floating: cut.into_iter().collect(),
    })
}

/// The sections of every conductor that does not float, in order of
/// conductor and tile, each with its window. The first window of more than
/// `limit` panels ends the collection: a wide halo puts the whole mesh in
/// every window, so the windows are not all held before they are sized.
fn sections(
    facets: &[Facet],
    owner: &[usize],
    held: &[Option<usize>],
    window: &WindowControl,
    limit: usize,
) -> Result<Vec<Section>, Oversized> {
    let boxes: Vec<[f64; 4]> = facets.iter().map(footprint).collect();
    let origin = boxes.iter().fold([f64::INFINITY; 2], |low, b| {
        [low[0].min(b[0]), low[1].min(b[1])]
    });
    let side = window.section_um * MICROMETRE;
    let mut tiles: BTreeMap<(usize, i64, i64), Vec<usize>> = BTreeMap::new();
    for (panel, facet) in facets.iter().enumerate() {
        // A floating conductor is never excited, so it has no section.
        if held[owner[panel]].is_some() {
            let tile = |axis: usize| ((facet.centroid[axis] - origin[axis]) / side).floor() as i64;
            tiles
                .entry((owner[panel], tile(0), tile(1)))
                .or_default()
                .push(panel);
        }
    }
    // A gap equal to the halo is inside it, whatever rounding says.
    let halo = window.halo_um * MICROMETRE * (1.0 + 1e-9);
    tiles
        .into_iter()
        .map(|((conductor, ..), panels)| {
            let hull = panels.iter().fold(boxes[panels[0]], |h, &p| {
                let b = boxes[p];
                [
                    h[0].min(b[0]),
                    h[1].min(b[1]),
                    h[2].max(b[2]),
                    h[3].max(b[3]),
                ]
            });
            let window: Vec<usize> = (0..facets.len())
                .filter(|&other| {
                    distance(boxes[other], hull) <= halo
                        && panels
                            .iter()
                            .any(|&own| distance(boxes[other], boxes[own]) <= halo)
                })
                .collect();
            if window.len() > limit {
                return Err(Oversized {
                    conductor,
                    panels: window.len(),
                });
            }
            Ok(Section {
                conductor,
                window,
                panels,
            })
        })
        .collect()
}

/// The symmetric matrix of the mean of the two estimates of each coupling,
/// and the pair of estimates that differed most.
fn combined(
    rows: &[Vec<f64>],
    shared: &BTreeSet<[usize; 2]>,
) -> (Vec<Vec<f64>>, Option<Asymmetry>) {
    let mut matrix = rows.to_vec();
    let mut worst: Option<Asymmetry> = None;
    for &[row, column] in shared {
        let (from_row, from_column) = (rows[row][column], rows[column][row]);
        let mean = 0.5 * (from_row + from_column);
        matrix[row][column] = mean;
        matrix[column][row] = mean;
        // Root each diagonal first: their product can leave the range of f64.
        let relative =
            (from_row - from_column).abs() / (rows[row][row].sqrt() * rows[column][column].sqrt());
        if worst.is_none_or(|w| relative > w.relative) {
            worst = Some(Asymmetry {
                row,
                column,
                from_row,
                from_column,
                relative,
            });
        }
    }
    (matrix, worst)
}

/// Refuses a symmetric `matrix` with a positive coupling or a negative row
/// sum beyond [`BRANCH_FLOOR`] of its largest diagonal entry.
fn check(matrix: &[Vec<f64>]) -> Result<(), WindowError> {
    let floor = BRANCH_FLOOR
        * matrix
            .iter()
            .enumerate()
            .map(|(i, row)| row[i])
            .fold(0.0, f64::max);
    for (row, entries) in matrix.iter().enumerate() {
        let sum: f64 = entries.iter().sum();
        // A sum or entry that is not a number fails too.
        if sum.is_nan() || sum < -floor {
            return Err(WindowError::Inconsistent {
                row,
                column: row,
                value: sum,
            });
        }
        for (column, &value) in entries.iter().enumerate().skip(row + 1) {
            if value > floor {
                return Err(WindowError::Inconsistent { row, column, value });
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_matrix_that_breaks_an_invariant_is_refused_and_not_clamped() {
        assert_eq!(check(&[vec![2.0, -1.0], vec![-1.0, 2.0]]), Ok(()));
        assert!(matches!(
            check(&[vec![2.0, 0.5], vec![0.5, 2.0]]),
            Err(WindowError::Inconsistent { row: 0, column: 1, value }) if value == 0.5
        ));
        assert!(matches!(
            check(&[vec![1.0, -2.0], vec![-2.0, 3.0]]),
            Err(WindowError::Inconsistent { row: 0, column: 0, value }) if value == -1.0
        ));
    }

    #[test]
    fn sizing_stops_at_the_first_window_above_the_limit() {
        // Panels at x = 0, 10, 11, 12 µm: with a halo of 0.75 µm and a
        // section to each, the windows have 1, 2, 3 and 2 panels.
        let facets: Vec<Facet> = [0.0, 10.0, 11.0, 12.0]
            .iter()
            .map(|&x| {
                let (x0, x1) = (x * MICROMETRE, (x + 0.5) * MICROMETRE);
                let y = 0.5 * MICROMETRE;
                Facet::new(&[[x0, 0.0, 0.0], [x1, 0.0, 0.0], [x1, y, 0.0], [x0, y, 0.0]])
                    .expect("a rectangle")
            })
            .collect();
        let owner = [0, 1, 2, 3];
        let window = WindowControl {
            halo_um: 0.75,
            section_um: 0.75,
        };
        let held: Vec<Option<usize>> = (0..4).map(Some).collect();
        let sizes: Vec<usize> = sections(&facets, &owner, &held, &window, 3)
            .expect("all fit")
            .iter()
            .map(|s| s.window.len())
            .collect();
        assert_eq!(sizes, [1, 2, 3, 2]);
        // The first too large, not the largest.
        assert_eq!(
            sections(&facets, &owner, &held, &window, 1).err(),
            Some(Oversized {
                conductor: 1,
                panels: 2
            })
        );
    }

    #[test]
    fn combining_takes_the_mean_and_reports_the_largest_disagreement() {
        let rows = vec![
            vec![4.0, -1.0, -1.0],
            vec![-2.0, 4.0, 0.0],
            vec![-1.25, 0.0, 4.0],
        ];
        let shared = BTreeSet::from([[0, 1], [0, 2]]);
        let (matrix, worst) = combined(&rows, &shared);
        assert_eq!(matrix[0], [4.0, -1.5, -1.125]);
        assert_eq!(matrix[1], [-1.5, 4.0, 0.0]);
        let worst = worst.unwrap();
        assert_eq!((worst.row, worst.column, worst.relative), (0, 1, 0.25));
    }
}
