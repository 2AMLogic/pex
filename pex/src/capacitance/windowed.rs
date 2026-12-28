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
//! which case nothing at all was dropped. The result repeats the control
//! it was solved with, the thread count apart from every figure.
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
//! window, in that order whatever thread solved it
//! ([Threads](#threads)), and files it at once under the
//! node that holds the panel ([windowed](crate::rc#windows)), so the same
//! shapes give it the same network bit for bit and no table over
//! conductors and panels is ever formed.
//!
//! # Threads
//!
//! [`WindowControl::threads`] is how many threads solve the windows. A
//! window is factored and solved from the panels it holds, the dielectric
//! and the settings alone; nothing passes from one window to another but
//! what is filed in the order of the sections. So the windows can be
//! solved on several threads and filed in that order on the calling
//! thread, and the result is the same bit for bit at every count: the
//! matrix, the asymmetry, the dropped pairs, the floating metal cut and
//! every charge given to the RC join, hence the same SPEF, SPICE and JSON
//! files. The unit tests of this module hold 0, 2, 8 and `usize::MAX`
//! threads to 1 on a homogeneous and a stratified dielectric with
//! floating metal; `pex/tests/floating.rs` does the same for the solve,
//! the network and the three files, `pex/tests/rc_windowed.rs` for the
//! network without floating metal, and `pex/tests/pipeline.rs` for the
//! files of the command.
//!
//! *One thread*, the default of `pex::pipeline` and of the `pex` command
//! (zero is one), solves the windows in the order of the sections on the
//! calling thread and starts no thread; it is the safe count where no
//! thread can be started, as on `wasm32-wasip1`. *Two or more* start one
//! thread fewer than the count, each taking the next run of sections in
//! turn; a run is consecutive sections that share one window and take one
//! factorization, so no window is factored twice that the loop on one
//! thread factors once. No more threads are started than there are runs,
//! and a thread that cannot be started leaves its windows to the others:
//! the result does not change. The charges of every window are kept until
//! every thread is done, then filed in the order of the sections, so each
//! sum into the matrix and into the join is the serial one.
//!
//! *Errors.* A window that fails keeps its error in its place, and the
//! error returned is that of the first failing section in the order of
//! the sections, the one the loop on one thread returns, whatever order
//! the windows finished in. A thread that panics carries its panic to the
//! caller. The tables of the stratified kernel are kept per thread; their
//! entries are determined by their keys, so the integrals are the same on
//! every thread.
//!
//! *Memory.* Each thread holds one window at a time: its potential matrix
//! and its factor, one double for each pair of its panels (512 MiB at
//! [`MAX_SOLVE_PANELS`]), its facets and a few vectors of its length.
//! Beyond that the charges of every window are kept until they are filed,
//! one double for each panel of each window: the sum of the window sizes,
//! which the loop on one thread does not hold. So the peak is that of the
//! solve on one thread, plus the windows solved at once beyond the first,
//! plus that sum. For the 768-window case below, in windows of at most
//! 144 panels, eight matrices of 144 panels are 1.3 MB and the charges
//! kept are at most 0.9 MB; the whole extraction measured below peaked
//! at 57 MB on one thread and at 72 MB on eight. The 15 MB between them
//! is far more than those buffers: it is what the threads and their
//! allocators hold, which was not measured apart.
//!
//! *Measured.* The 768-window case of [Cost and limits](#cost-and-limits)
//! is timed by `cargo test --release -p pex --test pipeline -- --ignored
//! --nocapture threads`, which runs the windowed solve alone
//! ([`solve_windowed`] of the mesh) and the whole extraction
//! ([`pex::pipeline::extract`](crate::pipeline)) of it at 1, 2, 4 and 8
//! threads, and prints the high-water mark of the process after each.
//! Measured on 2026-12-28 with rustc 1.101.0 on a host of 16 vCPUs
//! (8 cores, Intel Xeon Platinum 8488C, Linux 7.0.0) that ran other work
//! too, which held the load average at 9 to 22, this test's threads
//! included, in two runs:
//!
//! | Threads | Windowed solve | Whole extraction | Peak memory |
//! |---------|----------------|------------------|-------------|
//! | 1 | 13.3 to 18.1 s | 13.7 to 18.6 s | 57 MB |
//! | 2 | 8.0 to 10.5 s | 8.5 to 11.0 s | 68 MB |
//! | 4 | 5.9 to 7.1 s | 6.0 to 7.7 s | 70 MB |
//! | 8 | 5.8 to 6.0 s | 6.0 to 6.3 s | 72 MB |
//!
//! `/usr/bin/time -v` around each run gave a peak resident set of 73,744
//! and 73,912 kB, the 72 MB above. The whole extraction took 0.2 to 0.9 s
//! longer than the solve alone, the resistance extraction and the
//! reduction being the rest. The speedup of the solve is 1.7 at two
//! threads, 2.2 to 2.6 at four and 2.3 to 3.0 at eight, each run against
//! its own time on one thread: short of the count of threads, and eight
//! gained little over four in the first run, on a host whose other work
//! held the cores. The figures are of a loaded host and two runs, not a
//! benchmark; no other case is claimed.
//!
//! # Cost and limits
//!
//! Each window must fit the dense limit of 8192 panels; all are sized before
//! any is solved, and the first too large, at which the sizing stops, is a
//! [`WindowError::Solve`] of [`SolveError::TooManyPanels`]. Choose a shorter section or halo then. The
//! checks of the whole mesh still compare every pair of panels, and the
//! result is a dense matrix over conductors. The only runtime claimed is
//! the measured one of [Threads](#threads).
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
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;

#[cfg(test)]
use std::cell::Cell;

use super::{
    assembled, refined, stratified, substitute, validated, Boundary, Eliminated, Facet, Medium,
    PanelMesh, Rules, SolveControl, SolveError, StratifiedMedium, BRANCH_FLOOR, EPSILON_0,
    MAX_SOLVE_PANELS, MICROMETRE,
};

/// How a mesh is divided into windows, and the threads that solve them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WindowControl {
    /// Distance in the drawing, in micrometres, within which metal enters
    /// the window of a section. Not negative; infinite takes everything.
    pub halo_um: f64,
    /// Side of the square tiles that divide a conductor into sections, in
    /// micrometres. Positive; infinite leaves each conductor whole.
    pub section_um: f64,
    /// Threads to solve the windows on: one, the calling thread alone,
    /// which starts no thread and is the default of `pex::pipeline`; zero
    /// is one. Two or more start one thread fewer, each taking windows in
    /// turn, and no more than one a run of sections that share a window.
    /// The result is the same bit for bit at every count; see
    /// [Threads](self#threads).
    pub threads: usize,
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
    /// The control used, [`threads`](WindowControl::threads) included: the
    /// only field that differs between two counts.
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
    /// A check of the mesh or a solve failed. Panel and excitation indices
    /// refer to the input mesh. `conductor` names the held conductor whose
    /// section owns the window, or is `None` for a fault of the whole mesh.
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
/// bits, on every [`WindowControl::threads`]: the calls are made on the
/// calling thread whatever thread solved a window.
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

/// A factored window: its panels, their facets, the potential
/// matrix with the diagonal of its factor, and its floating conductors,
/// eliminated against that factor. Shared read-only by the sections of
/// its run while each is solved.
struct Factored {
    held: Vec<Facet>,
    matrix: Vec<f64>,
    diagonal: Vec<f64>,
    eliminated: Option<Eliminated<f64>>,
}

/// What every window of one solve is factored and solved with.
struct Setting<'a> {
    /// The mesh, for the names of its conductors.
    panels: &'a PanelMesh,
    /// Input conductor indices in ID order.
    conductors: &'a [usize],
    /// Input panel indices in conductor and vertex order.
    input: &'a [usize],
    /// The rank in ID order of the conductor of each panel in the
    /// canonical order.
    owner: &'a [usize],
    /// The row of each conductor in ID order among those that do not
    /// float, `None` for one that floats.
    rows_of: &'a [Option<usize>],
    ordered: &'a [Facet],
    mirrored: &'a [Facet],
    /// The floating conductors in ID order, each with its panels as
    /// positions in the canonical order.
    floating: &'a [(usize, Vec<usize>)],
    control: &'a SolveControl,
    ground: Option<f64>,
    layered: Option<&'a StratifiedMedium>,
    /// The charge of a unit density on a unit area.
    scale: f64,
    rules: Rules,
}

impl Setting<'_> {
    /// A kernel of the dielectric slabs, with the caches of one thread.
    /// Its entries are determined by their keys, so every thread's kernel
    /// gives the same integrals.
    fn kernel(&self) -> Option<stratified::Kernel<'_, f64>> {
        self.layered
            .map(|medium| stratified::Kernel::lossless(medium, self.ordered))
    }

    /// `error` of the window of `section`: its panel indices turned into
    /// those of the input, and the conductor that owns the section named.
    fn failed(&self, section: &Section, error: SolveError) -> WindowError {
        WindowError::Solve {
            conductor: Some(self.panels.conductors[self.conductors[section.conductor]].clone()),
            error: of_input(error, |local| self.input[section.window[local]]),
        }
    }

    /// Factors the window of `section`: its panels and their mirror images
    /// assembled and factored, and the floating conductors the window holds
    /// eliminated against that factor through the panels it holds of each.
    fn factor(
        &self,
        section: &Section,
        kernel: &mut Option<stratified::Kernel<'_, f64>>,
    ) -> Result<Factored, WindowError> {
        let held: Vec<Facet> = section
            .window
            .iter()
            .map(|&p| self.ordered[p].clone())
            .collect();
        let below: Vec<Facet> = if self.mirrored.is_empty() {
            Vec::new()
        } else {
            section
                .window
                .iter()
                .map(|&p| self.mirrored[p].clone())
                .collect()
        };
        let (matrix, diagonal) = assembled(
            &held,
            &below,
            self.ground,
            kernel,
            &self.rules,
            self.control,
        )
        .map_err(|error| self.failed(section, error))?;
        let areas: Vec<f64> = held.iter().map(|facet| facet.area).collect();
        // The floating conductors of the window through the panels it
        // holds of each.
        let mut groups = Vec::new();
        let mut conductors = Vec::new();
        for (rank, fill_panels) in self.floating {
            // The panels of the window, as positions in it.
            let inside: Vec<usize> = fill_panels
                .iter()
                .copied()
                .filter_map(|p| section.window.binary_search(&p).ok())
                .collect();
            if !inside.is_empty() {
                groups.push(inside);
                conductors.push(self.conductors[*rank]);
            }
        }
        let eliminated = if groups.is_empty() {
            None
        } else {
            let mut solve = |rhs: Vec<f64>, excited: usize| {
                refined(&matrix, &held, &rhs, self.control, excited, None, |rhs| {
                    substitute(&matrix, &diagonal, held.len(), rhs)
                })
            };
            Some(
                Eliminated::new(groups, conductors, &areas, self.scale, &mut solve)
                    .map_err(|error| self.failed(section, error))?,
            )
        };
        Ok(Factored {
            held,
            matrix,
            diagonal,
            eliminated,
        })
    }

    /// The charge of every panel of the window of `section`, in its
    /// canonical order, with the section alone at one volt and the floating
    /// metal of the window left to float.
    fn charges(&self, factored: &Factored, section: &Section) -> Result<Vec<f64>, WindowError> {
        let Factored {
            held,
            matrix,
            diagonal,
            eliminated,
        } = factored;
        let mut rhs = vec![0.0; held.len()];
        for panel in &section.panels {
            if let Ok(local) = section.window.binary_search(panel) {
                rhs[local] = held[local].area;
            }
        }
        let density = refined(
            matrix,
            held,
            &rhs,
            self.control,
            self.conductors[section.conductor],
            eliminated.as_ref(),
            |rhs| substitute(matrix, diagonal, held.len(), rhs),
        )
        .map_err(|error| self.failed(section, error))?;
        Ok(density
            .iter()
            .zip(held.iter())
            .map(|(x, facet)| self.scale * x * facet.area)
            .collect())
    }
}

/// Where the charge of every window goes, in the order of the sections.
struct Shares<'a, R: FnMut(usize, usize, f64)> {
    /// The row of each conductor, summed over its sections.
    rows: Vec<Vec<f64>>,
    /// The pairs of conductors that shared a window.
    shared: BTreeSet<[usize; 2]>,
    /// The floating conductors a window held only in part.
    cut: BTreeSet<String>,
    retain: &'a mut R,
}

impl<R: FnMut(usize, usize, f64)> Shares<'_, R> {
    /// Names the floating conductors a window holds only in part.
    fn cut(&mut self, setting: &Setting<'_>, window: &[usize]) {
        for rank in cut_in(window, setting.floating) {
            let conductor = setting.conductors[rank];
            self.cut
                .insert(setting.panels.conductors[conductor].clone());
        }
    }

    /// Files the charges of the panels of a solved window: the row of its
    /// section, the pairs that shared the window, and the join.
    fn file(&mut self, setting: &Setting<'_>, section: &Section, charges: &[f64]) {
        let conductor = setting.conductors[section.conductor];
        let row = setting.rows_of[section.conductor].expect("a section is of a held conductor");
        for (&panel, &charge) in section.window.iter().zip(charges) {
            let other = setting.owner[panel];
            // A floating conductor takes the charge it takes, which no
            // row holds; its panels still give it to the join.
            if let Some(column) = setting.rows_of[other] {
                self.rows[row][column] += charge;
                if column != row {
                    self.shared.insert([row.min(column), row.max(column)]);
                }
            }
            (self.retain)(conductor, setting.input[panel], charge);
        }
    }
}

/// The floating conductors, by rank, that a `window` holds only in part.
fn cut_in<'a>(
    window: &'a [usize],
    floating: &'a [(usize, Vec<usize>)],
) -> impl Iterator<Item = usize> + 'a {
    floating.iter().filter_map(|(rank, panels)| {
        let inside = panels
            .iter()
            .filter(|p| window.binary_search(p).is_ok())
            .count();
        (inside > 0 && inside < panels.len()).then_some(*rank)
    })
}

/// The runs of consecutive sections that share one window, as `[start,
/// end)` into the sections: each run takes one factorization.
fn runs(sections: &[Section]) -> Vec<(usize, usize)> {
    let mut runs = Vec::new();
    let mut start = 0;
    for next in 1..=sections.len() {
        if next == sections.len() || sections[next].window != sections[start].window {
            runs.push((start, next));
            start = next;
        }
    }
    runs
}

/// Solves the windows in the order of the sections on the calling thread,
/// each run factored once and its sections filed as each is solved.
fn in_order(
    setting: &Setting<'_>,
    sections: &[Section],
    runs: &[(usize, usize)],
    shares: &mut Shares<'_, impl FnMut(usize, usize, f64)>,
) -> Result<(), WindowError> {
    let mut kernel = setting.kernel();
    for &(start, end) in runs {
        shares.cut(setting, &sections[start].window);
        let factored = setting.factor(&sections[start], &mut kernel)?;
        for section in &sections[start..end] {
            let charges = setting.charges(&factored, section)?;
            shares.file(setting, section, &charges);
        }
    }
    Ok(())
}

// Threads the windowed solves started from this thread, for the tests.
#[cfg(test)]
thread_local! {
    static STARTED: Cell<usize> = const { Cell::new(0) };
}

/// Solves the windows on `threads` threads, the calling thread one of
/// them: each takes the next run of sections in turn, factors it and
/// solves its sections, and the charges are filed in the order of the
/// sections once every thread is done ([Threads](self#threads)). A window
/// that fails keeps its error in its place, so the error returned is that
/// of the first failing section in that order. A thread that cannot be
/// started leaves its windows to the others.
fn on_threads(
    setting: &Setting<'_>,
    sections: &[Section],
    runs: &[(usize, usize)],
    threads: usize,
    shares: &mut Shares<'_, impl FnMut(usize, usize, f64)>,
) -> Result<(), WindowError> {
    let next = AtomicUsize::new(0);
    let mut results: Vec<OnceLock<Result<Vec<f64>, WindowError>>> =
        sections.iter().map(|_| OnceLock::new()).collect();
    let work = || {
        let mut kernel = setting.kernel();
        while let Some(&(start, end)) = runs.get(next.fetch_add(1, Ordering::Relaxed)) {
            // A factor that fails fails every section of its run, as the
            // first of them fails on one thread.
            let factored = match setting.factor(&sections[start], &mut kernel) {
                Ok(factored) => factored,
                Err(error) => {
                    for result in &results[start..end] {
                        let _ = result.set(Err(error.clone()));
                    }
                    continue;
                }
            };
            let mut failed = None;
            for (index, section) in (start..end).zip(&sections[start..end]) {
                match setting.charges(&factored, section) {
                    Ok(charges) => {
                        let _ = results[index].set(Ok(charges));
                    }
                    Err(error) => {
                        failed = Some((index, error));
                        break;
                    }
                }
            }
            // A section that fails is not solved past, as on one thread; the
            // rest of the run keeps its error, which is returned at the
            // section that failed.
            if let Some((index, error)) = failed {
                for result in &results[index..end] {
                    let _ = result.set(Err(error.clone()));
                }
            }
        }
    };
    std::thread::scope(|scope| {
        let mut started = Vec::new();
        for _ in 1..threads {
            match std::thread::Builder::new().spawn_scoped(scope, work) {
                Ok(handle) => started.push(handle),
                Err(_) => break,
            }
        }
        #[cfg(test)]
        STARTED.with(|count| count.set(count.get() + started.len()));
        work();
        for handle in started {
            if let Err(panic) = handle.join() {
                std::panic::resume_unwind(panic);
            }
        }
    });
    for &(start, end) in runs {
        shares.cut(setting, &sections[start].window);
        for (index, section) in (start..end).zip(&sections[start..end]) {
            match results[index].take() {
                Some(Ok(charges)) => shares.file(setting, section, &charges),
                Some(Err(error)) => return Err(error),
                None => unreachable!("every window is solved or keeps its error"),
            }
        }
    }
    Ok(())
}

/// `error` of a window, its panel indices turned into those of the input.
fn of_input(error: SolveError, input_panel: impl Fn(usize) -> usize) -> SolveError {
    match error {
        SolveError::IntegralNotConverged { first, second } => SolveError::IntegralNotConverged {
            first: input_panel(first),
            second: input_panel(second),
        },
        SolveError::Singular { panel } => SolveError::Singular {
            panel: input_panel(panel),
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
        names: input_conductors,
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
    let floating: Vec<(usize, Vec<usize>)> = (0..input_conductors.len())
        .filter(|&r| rows_of[r].is_none())
        .map(|r| (r, (0..ordered.len()).filter(|&p| owner[p] == r).collect()))
        .collect();

    let sections =
        sections(&ordered, &owner, rows_of, window, MAX_SOLVE_PANELS).map_err(|over| {
            WindowError::Solve {
                conductor: Some(panels.conductors[input_conductors[over.conductor]].clone()),
                error: SolveError::TooManyPanels {
                    panels: over.panels,
                    limit: MAX_SOLVE_PANELS,
                },
            }
        })?;

    let count = input_conductors.len() - floating.len();
    let setting = Setting {
        panels,
        conductors: input_conductors,
        input,
        owner: &owner,
        rows_of,
        ordered: &ordered,
        mirrored: &mirrored,
        floating: &floating,
        control,
        ground,
        layered,
        scale: 4.0 * PI * EPSILON_0 * epsilon_scale,
        rules: Rules::new(),
    };
    let runs = runs(&sections);
    // Zero is one, and no more threads than runs of sections to solve.
    let threads = window.threads.max(1).min(runs.len().max(1));
    let mut shares = Shares {
        rows: vec![vec![0.0; count]; count],
        shared: BTreeSet::new(),
        cut: BTreeSet::new(),
        retain: &mut retain,
    };
    if threads > 1 {
        on_threads(&setting, &sections, &runs, threads, &mut shares)?;
    } else {
        in_order(&setting, &sections, &runs, &mut shares)?;
    }
    let Shares {
        rows, shared, cut, ..
    } = shares;

    let (matrix, asymmetry) = combined(&rows, &shared);
    check(&matrix)?;
    let conductors: Vec<String> = input_conductors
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
            threads: 1,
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

    use crate::capacitance::{Panel, Surface};

    #[test]
    fn the_runs_are_the_consecutive_sections_that_share_one_window() {
        let section = |conductor: usize, window: &[usize]| Section {
            conductor,
            window: window.to_vec(),
            panels: Vec::new(),
        };
        let sections = [
            section(0, &[0, 1, 2]),
            section(0, &[0, 1, 2]),
            section(0, &[1, 2, 3]),
            section(1, &[4]),
            section(1, &[4]),
            section(1, &[4]),
            section(1, &[0, 1, 2]),
        ];
        // Two windows alike but not consecutive are two runs.
        assert_eq!(runs(&sections), [(0, 2), (2, 3), (3, 6), (6, 7)]);
        assert_eq!(runs(&sections[..1]), [(0, 1)]);
        assert!(runs(&sections[..0]).is_empty());
    }

    const SLABS: &str = "vias = []\n\n\
         [[dielectrics]]\nz_bottom_um = 0.0\nthickness_um = 0.5\nepsilon_r = 4.0\n\n\
         [[dielectrics]]\nz_bottom_um = 0.5\nthickness_um = 0.5\nepsilon_r = 3.0\n\n\
         [[conductors]]\nname = \"M1\"\ngds_layer = 68\ngds_datatype = 20\nz_bottom_um = 0.5\n\
         thickness_um = 0.3\nsheet_resistance_ohm_per_sq = 0.1\netch_bias_um = 0.0\n";

    /// A thin rectangle of `conductor` from `(x0, y0)` to `(x1, y1)` µm at
    /// the height of `z` µm, drawn in cells of `cell` µm.
    fn sheets(
        panels: &mut Vec<Panel>,
        conductor: usize,
        z: f64,
        (x0, y0, x1, y1): (f64, f64, f64, f64),
        cell: f64,
    ) {
        let m = |um: f64| um * MICROMETRE;
        let columns = ((x1 - x0) / cell) as usize;
        let rows = ((y1 - y0) / cell) as usize;
        for i in 0..columns {
            for j in 0..rows {
                let (a, b) = (m(x0 + i as f64 * cell), m(y0 + j as f64 * cell));
                let (w, h) = (m(cell), m(cell));
                panels.push(Panel {
                    conductor,
                    surface: Surface::Midplane,
                    vertices: vec![
                        [a, b, m(z)],
                        [a + w, b, m(z)],
                        [a + w, b + h, m(z)],
                        [a, b + h, m(z)],
                    ],
                    area: 0.0,
                    normal: [0.0; 3],
                    centroid: [0.0; 3],
                });
            }
        }
    }

    /// Two wires of 8 by 0.5 µm at `y = 0` and `y = 2` with four floating
    /// squares of 1 µm between them, in cells of 0.5 µm at 0.65 µm: the
    /// fill pattern of `pex/tests/floating.rs`, shorter. The conductors
    /// are `a`, `b`, `f0`, `f1`, `f2`, `f3`; the squares float.
    fn fill_pattern() -> PanelMesh {
        let mut panels = Vec::new();
        sheets(&mut panels, 0, 0.65, (0.0, 0.0, 8.0, 0.5), 0.5);
        sheets(&mut panels, 1, 0.65, (0.0, 2.0, 8.0, 2.5), 0.5);
        for k in 0..4 {
            sheets(
                &mut panels,
                2 + k,
                0.65,
                (0.5 + 2.0 * k as f64, 0.75, 1.5 + 2.0 * k as f64, 1.75),
                0.5,
            );
        }
        PanelMesh {
            conductors: ["a", "b", "f0", "f1", "f2", "f3"]
                .map(String::from)
                .to_vec(),
            panels,
            floating: [2, 3, 4, 5].into_iter().collect(),
        }
    }

    #[test]
    fn every_thread_count_gives_the_same_bits_and_files_on_the_calling_thread() {
        let panels = fill_pattern();
        assert_eq!(panels.panels.len(), 48);
        let stackup = crate::stackup::Stackup::from_toml(SLABS).unwrap();
        let slabs = StratifiedMedium::new(&stackup, 3.0, stratified::Backside::Ground).unwrap();
        let homogeneous = Medium {
            epsilon_r: 3.9,
            boundary: Boundary::GroundPlane { z_um: 0.0 },
        };
        for dielectric in [
            Dielectric::Homogeneous(&homogeneous),
            Dielectric::Stratified(&slabs),
        ] {
            let solve = |threads: usize| {
                let window = WindowControl {
                    halo_um: 0.5,
                    section_um: 1.0,
                    threads,
                };
                let caller = std::thread::current().id();
                let mut calls = Vec::new();
                let result = solve_retaining(
                    &OrderedMesh::new(&panels).unwrap(),
                    &dielectric,
                    &window,
                    &SolveControl::default(),
                    |excited, panel, charge| {
                        // The join is fed on the calling thread, in the
                        // order of the sections, whatever solved a window.
                        assert_eq!(std::thread::current().id(), caller);
                        calls.push((excited, panel, charge.to_bits()));
                    },
                )
                .unwrap();
                (result, calls)
            };
            let (one, calls) = solve(1);
            // Sixteen tiles of the wires, no window whole, and every
            // square cut by the edge of a window.
            assert_eq!(one.windows, 16);
            assert!(!one.complete);
            assert_eq!(one.cut_floating, ["f0", "f1", "f2", "f3"]);
            // Every panel of every window: the two of its section at least.
            assert!(calls.len() >= 2 * 16);
            assert!(calls.windows(2).all(|pair| pair[0].0 <= pair[1].0));
            // Zero is one; more threads than windows start no more than
            // the runs; the bits and the calls are the same.
            for threads in [0, 2, 8, usize::MAX] {
                let (other, other_calls) = solve(threads);
                assert_eq!(other.conductors, one.conductors, "{threads}");
                assert_eq!(other.matrix, one.matrix, "{threads}");
                assert_eq!(other.asymmetry, one.asymmetry, "{threads}");
                assert_eq!(other.dropped, one.dropped, "{threads}");
                assert_eq!(other.cut_floating, one.cut_floating, "{threads}");
                assert_eq!(
                    (other.windows, other.largest_window, other.complete),
                    (one.windows, one.largest_window, one.complete)
                );
                assert_eq!(other_calls, calls, "{threads} threads");
            }
        }
    }

    #[test]
    fn one_thread_starts_no_thread_and_no_count_starts_more_than_the_runs() {
        let panels = fill_pattern();
        let started = || STARTED.with(Cell::get);
        let solve = |threads: usize| {
            solve_windowed(
                &panels,
                &Medium {
                    epsilon_r: 3.9,
                    boundary: Boundary::GroundPlane { z_um: 0.0 },
                },
                &WindowControl {
                    halo_um: 0.5,
                    section_um: 1.0,
                    threads,
                },
                &SolveControl::default(),
            )
            .unwrap()
        };
        // One thread, and zero as one, solve on the calling thread alone.
        for threads in [1, 0] {
            let before = started();
            solve(threads);
            assert_eq!(started(), before, "{threads} threads");
        }
        // The calling thread is one of the count: two start one more and
        // eight seven more.
        for (threads, more) in [(2, 1), (8, 7)] {
            let before = started();
            solve(threads);
            assert_eq!(started() - before, more, "{threads} threads");
        }
        // Sixteen sections, none sharing its window: no count starts more
        // than the other fifteen.
        let before = started();
        solve(usize::MAX);
        assert!((7..16).contains(&(started() - before)), "every thread");
    }
}
