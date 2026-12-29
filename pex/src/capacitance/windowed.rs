//! Capacitance of a mesh too large for one dense solve, window by window.
//!
//! [`solve_windowed`] (one dielectric, as [`solve`](super::solve)) and
//! [`solve_windowed_stratified`] (dielectric slabs, as
//! [`solve_stratified`](super::solve_stratified)) assemble the Maxwell
//! matrix of a [`PanelMesh`] from many small dense solves.
//! [`solve_windowed_admittance`] does the same for the complex admittance
//! of [`solve_admittance`](super::solve_admittance) over
//! [conducting slabs](#conducting-slabs), and over slabs with a dielectric
//! loss, to which that section applies as well; what follows up to there is said
//! of the electrostatic solve and holds for both unless that section says
//! otherwise.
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
//! # Conducting slabs
//!
//! [`solve_windowed_admittance`] solves `Y = G + jω C_eff` at one frequency.
//! The sections, the windows, the halo, the floating metal and the threads
//! are those above. Each window is one complex `L D Lᵀ` solve, at most 5792
//! panels, and `P̃` is complex symmetric, so reciprocity gives the row of a
//! section from the section's excitation as before. `G` and `C_eff` are each
//! the mean of their two estimates, and the pairs listed in
//! [`WindowedAdmittance::dropped`] read zero in both. With no conductivity
//! and no dielectric loss, or at zero frequency, the solve is [`solve_windowed_stratified`] and `G`
//! is zero.
//!
//! *Invariants.* The entries carry no sign rule, as in the dense solve. The
//! assembled `C_eff` must be positive definite and `G` positive
//! semidefinite under the checks of the
//! [dense solve](super::admittance#reciprocity-and-passivity), or the solve
//! is a [`WindowError::NotPassive`]. Each window is passive; a matrix
//! assembled from windows that drop couplings need not be. Nothing is
//! clamped. It happens to `G` where the metal is *raised* off a conducting
//! substrate: every wire then couples to every other through it with one
//! sign, and a short halo cuts that dense matrix to a band that is not
//! semidefinite. Widen the halo.
//!
//! *Memory.* Two doubles for each pair of panels of a window, 512 MiB at
//! the limit, on each thread.
//!
//! *Error against the halo.* `cargo test --release -p pex --test
//! windowed_narrowband -- --nocapture` prints the figures. Nine wires 4 µm
//! long and 1 µm wide at a pitch of 2 µm, 0.4 µm thick, resting on 10 S/m
//! silicon (ε_r 11.9) under 3 µm of oxide (ε_r 3.9) and air (162 panels of
//! at most 1 µm, thick surfaces, default [`SolveControl`]), each wire whole.
//! The error is the largest `|Y_w[i][j] − Y_d[i][j]| / √(|Y_d[i][i]|
//! |Y_d[j][j]|)` against the dense solve of the same mesh, dropped pairs
//! included. `x = σ / (ω ε_si)` is 15 at 1 GHz and 0.15 at 100 GHz. The
//! wires span 17 µm across the bus.
//!
//! | Substrate | `x` | `halo_um` 1.5 | 3.5 | 7.5 |
//! |-----------|-----|---------------|-----|-----|
//! | 4 µm, grounded backside | 15 | 2.60e-2 | 6.81e-3 | 6.29e-4 |
//! | 4 µm, grounded backside | 0.15 | 3.59e-2 | 1.11e-2 | 1.79e-3 |
//! | 40 µm, grounded backside | 15 | 6.16e-2 | 3.22e-2 | 1.45e-2 |
//! | 40 µm, grounded backside | 0.15 | 6.72e-2 | 3.35e-2 | 1.45e-2 |
//! | 4 µm, open backside | 15 | 1.22e-1 | 7.59e-2 | 4.73e-2 |
//! | 4 µm, open backside | 0.15 | 9.94e-2 | 5.61e-2 | 2.78e-2 |
//!
//! *How the halo must grow.* The quasi-static field depends on conductivity
//! and frequency through `x` alone: ten times both leaves `C_eff` unchanged
//! and makes `G` ten times larger (tested). What sets the halo is first the
//! reference under the substrate. Over a grounded backside 4 µm down, a halo
//! of 7.5 µm, about twice that depth, brings the error under 2e-3; with the
//! backside 10 times deeper the same halo leaves 1.5e-2, and with no
//! backside contact 3e-2 to 5e-2. So the halo must grow with the depth to
//! the nearest ground, and over a substrate with none there is no short
//! halo to rely on. `x` matters less in these figures: over the shallow
//! grounded substrate the error at 7.5 µm is three times smaller at `x` = 15
//! than at 0.15, the substrate tending to a ground plane as `x` grows; over
//! the open one it is 1.7 times *larger* at `x` = 15. Nothing outside these
//! geometries, depths and `x` is claimed: to choose a halo, widen it until
//! the result stops moving.
//!
//! *The network* is refused where the join finds a branch below zero. The
//! join sees only the branches that are kept: a pair the halo drops has
//! none, so a windowed extraction can succeed where the dense one is refused
//! for that pair. Of the nine wires above with a port at each end, over the
//! shallow grounded substrate at 10 GHz, the dense network is refused for
//! the conductance between the two end wires, 16 µm apart. And on
//! the open substrate a truncated solve can produce one at a halo that a
//! narrower or full one does not: see the errors of
//! [`rc`](crate::rc#errors).
//!
//! *Above the dense limit.* `cargo test --release -p pex --test
//! windowed_narrowband -- --ignored --nocapture` extracts 340 of these wires
//! over the grounded substrate: 6120 panels, above the 5792 of one complex
//! solve, in 340 windows of at most 82, with a halo of 3.5 µm, each wire
//! whole and four threads, giving 340 nets and 25404 elements. The self
//! `G` and `C_eff` of the middle net are within 6.0e-5 and 2.6e-4 of those
//! of the middle of nine such wires solved densely. Measured on 2026-12-29
//! with rustc 1.100.0 on a host of 16 vCPUs (8 cores, Intel Xeon Platinum
//! 8488C, Linux 7.0.0) under other work, load average 40 to 60, under
//! `/usr/bin/time -v`: 240.8 s wall time and a peak resident set of
//! 26,496 kB; an earlier run of the same extraction took 275.6 s at 26,740
//! kB. Both runs used little more than one core of CPU (133% and 115%), so
//! these are times of a loaded host, not a benchmark.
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

use super::admittance::{
    assembled_complex, not_passive, permittivities, Complex, MAX_COMPLEX_PANELS,
};
use super::stratified::Scalar;
use super::{
    assembled, refined, stratified, substitute, substitute_ldl, validated, Admittance, Boundary,
    Eliminated, Facet, Medium, PanelMesh, Rules, SolveControl, SolveError, StratifiedMedium,
    BRANCH_FLOOR, EPSILON_0, MAX_SOLVE_PANELS, MICROMETRE,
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
    /// The assembled admittance of [`solve_windowed_admittance`] is not
    /// passive, by the checks of the dense solve: with `conductance`, `G` is
    /// not positive semidefinite and `value` is its failing pivot in
    /// siemens, otherwise `C_eff` is not positive definite and `value` is in
    /// farads.
    NotPassive { conductance: bool, value: f64 },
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
            Self::NotPassive {
                conductance: true,
                value,
            } => write!(
                f,
                "windowed conductance matrix is not positive semidefinite (pivot {value:e} S); \
                 refine the mesh or widen the halo"
            ),
            Self::NotPassive {
                conductance: false,
                value,
            } => write!(
                f,
                "windowed capacitance matrix is not positive definite (pivot {value:e} F); \
                 refine the mesh or widen the halo"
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

/// Result of [`solve_windowed_admittance`]: `Y = G + jω C_eff` of a mesh
/// solved window by window.
#[derive(Debug, Clone, PartialEq)]
pub struct WindowedAdmittance {
    /// The conductors, the frequency and the two matrices, both symmetric,
    /// as [`solve_admittance`](super::solve_admittance) holds them; the
    /// conductors are in byte order, as [`Windowed::conductors`].
    pub admittance: Admittance,
    /// The control used.
    pub control: WindowControl,
    /// Number of windows solved, one for each section.
    pub windows: usize,
    /// Panels of the largest window.
    pub largest_window: usize,
    /// Whether every window held every panel, so nothing was dropped.
    pub complete: bool,
    /// The pairs whose coupling was dropped, as [`Windowed::dropped`]: both
    /// `G` and `C_eff` read zero.
    pub dropped: Vec<[usize; 2]>,
    /// The largest disagreement of two estimates of one entry of `C_eff`, as
    /// [`Windowed::asymmetry`], in farads.
    pub capacitance_asymmetry: Option<Asymmetry>,
    /// The same of `G`, in siemens, its `relative` the difference over `ω`
    /// times the geometric mean of the two diagonal entries of `C_eff`.
    /// `None` when `G` is zero for want of conduction or frequency.
    pub conductance_asymmetry: Option<Asymmetry>,
    /// As [`Windowed::cut_floating`].
    pub cut_floating: Vec<String>,
}

impl WindowedAdmittance {
    /// The pairs whose coupling was dropped, by ID, as
    /// [`Windowed::dropped_pairs`].
    pub fn dropped_pairs(&self) -> impl Iterator<Item = [&str; 2]> + '_ {
        let conductors = &self.admittance.conductors;
        self.dropped
            .iter()
            .map(move |&[a, b]| [conductors[a].as_str(), conductors[b].as_str()])
    }
}

/// [`solve_admittance`](super::solve_admittance) window by window, as the
/// [module documentation](self#conducting-slabs) describes: for a mesh above
/// the limit of one complex dense solve. With no conductivity and no
/// dielectric loss, or at zero frequency, this is [`solve_windowed_stratified`] with `G` exactly zero.
///
/// # Errors
///
/// As [`solve_windowed_stratified`]; a
/// [`SolveError::InvalidFrequency`] as
/// [`solve_admittance`](super::solve_admittance) raises it; a window above
/// 5792 panels; and an assembled admittance that is not passive, a
/// [`WindowError::NotPassive`].
pub fn solve_windowed_admittance(
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    frequency_hz: f64,
    window: &WindowControl,
    control: &SolveControl,
) -> Result<WindowedAdmittance, WindowError> {
    admittance_retaining(
        &OrderedMesh::new(panels)?,
        medium,
        frequency_hz,
        window,
        control,
        |_, _, _| {},
    )
}

/// [`solve_windowed_admittance`] with `retain` given the complex charge of
/// every panel of every window, `C̃ = C_eff − j G / ω`, as
/// [`solve_retaining`] gives the real one.
pub(crate) fn admittance_retaining(
    mesh: &OrderedMesh<'_>,
    medium: &StratifiedMedium,
    frequency_hz: f64,
    window: &WindowControl,
    control: &SolveControl,
    mut retain: impl FnMut(usize, usize, Complex),
) -> Result<WindowedAdmittance, WindowError> {
    let invalid = || WindowError::Solve {
        conductor: None,
        error: SolveError::InvalidFrequency(frequency_hz),
    };
    if !(frequency_hz.is_finite() && frequency_hz >= 0.0) {
        return Err(invalid());
    }
    if frequency_hz == 0.0 || medium.is_lossless() {
        let found = solve_retaining(
            mesh,
            &Dielectric::Stratified(medium),
            window,
            control,
            |excited, panel, re| retain(excited, panel, Complex { re, im: 0.0 }),
        )?;
        let ports = found.conductors.len();
        return Ok(WindowedAdmittance {
            admittance: Admittance {
                conductors: found.conductors,
                frequency_hz,
                conductance: vec![vec![0.0; ports]; ports],
                capacitance: found.matrix,
            },
            control: found.control,
            windows: found.windows,
            largest_window: found.largest_window,
            complete: found.complete,
            dropped: found.dropped,
            capacitance_asymmetry: found.asymmetry,
            conductance_asymmetry: None,
            cut_floating: found.cut_floating,
        });
    }
    let omega = 2.0 * PI * frequency_hz;
    let eps = permittivities(medium, omega).ok_or_else(invalid)?;
    let found = windowed(
        mesh,
        window,
        control,
        medium.ground(),
        1.0,
        Some((medium, eps)),
        retain,
    )?;
    let part = |of: &dyn Fn(Complex) -> f64| -> Vec<Vec<f64>> {
        found
            .rows
            .iter()
            .map(|row| row.iter().map(|&c| of(c)).collect())
            .collect()
    };
    let in_phase = part(&|c| c.re);
    let (capacitance, capacitance_asymmetry) = combined(&in_phase, &found.shared);
    let (conductance, conductance_asymmetry) =
        combined_over(&part(&|c| -omega * c.im), &found.shared, |row, column| {
            omega * in_phase[row][row].sqrt() * in_phase[column][column].sqrt()
        });
    if let Some((conductance, value)) = not_passive(&capacitance, &conductance, omega) {
        return Err(WindowError::NotPassive { conductance, value });
    }
    Ok(WindowedAdmittance {
        admittance: Admittance {
            conductors: found.conductors,
            frequency_hz,
            conductance,
            capacitance,
        },
        control: *window,
        windows: found.windows,
        largest_window: found.largest_window,
        complete: found.complete,
        dropped: found.dropped,
        capacitance_asymmetry,
        conductance_asymmetry,
        cut_floating: found.cut_floating,
    })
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
            lossless(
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
                return lossless(
                    mesh,
                    window,
                    control,
                    medium.ground,
                    medium.eps[0],
                    None,
                    retain,
                );
            }
            let eps = medium
                .regions()
                .map(|(epsilon_r, _, _)| epsilon_r)
                .collect();
            lossless(
                mesh,
                window,
                control,
                medium.ground,
                1.0,
                Some((medium, eps)),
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

/// The largest diagonal of the bounding box of a window in the drawing, so
/// that no two panels of one window are farther apart. The kernel of the
/// slabs is sized by it: the extent of the layout beyond the windows costs
/// no quadrature. It is that of all the windows, not of the one being
/// solved, so every thread's kernel gives the same integrals.
fn lateral_span(ordered: &[Facet], sections: &[Section]) -> f64 {
    let footprints: Vec<[f64; 4]> = ordered.iter().map(footprint).collect();
    sections.iter().fold(0.0, |span: f64, section| {
        let [x0, y0, x1, y1] = section.window.iter().fold(
            [
                f64::INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
            ],
            |[x0, y0, x1, y1], &p| {
                let [a, b, c, d] = footprints[p];
                [x0.min(a), y0.min(b), x1.max(c), y1.max(d)]
            },
        );
        span.max((x1 - x0).hypot(y1 - y0))
    })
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

/// What the two solves differ in: the `f64` of an electrostatic window and
/// the [`Complex`] of one over conducting slabs.
trait WindowScalar: Scalar + Send + Sync {
    /// The panels of the largest window.
    const LIMIT: usize;

    /// The potential matrix of a window, factored.
    fn assemble(
        setting: &Setting<'_, Self>,
        held: &[Facet],
        below: &[Facet],
        kernel: &mut Option<stratified::Kernel<'_, Self>>,
    ) -> Result<(Vec<Self>, Vec<Self>), SolveError>;

    /// The triangular substitution of the factor of [`Self::assemble`].
    fn back(matrix: &[Self], diagonal: &[Self], rhs: &[Self]) -> Vec<Self>;

    /// The charge of the density `self` on a panel of `area`, `scale` being
    /// that of a unit density on a unit area.
    fn charge_on(self, scale: f64, area: f64) -> Self;
}

impl WindowScalar for f64 {
    const LIMIT: usize = MAX_SOLVE_PANELS;

    fn assemble(
        setting: &Setting<'_, Self>,
        held: &[Facet],
        below: &[Facet],
        kernel: &mut Option<stratified::Kernel<'_, Self>>,
    ) -> Result<(Vec<Self>, Vec<Self>), SolveError> {
        assembled(
            held,
            below,
            setting.ground,
            kernel,
            &setting.rules,
            setting.control,
        )
    }

    fn back(matrix: &[Self], diagonal: &[Self], rhs: &[Self]) -> Vec<Self> {
        substitute(matrix, diagonal, rhs.len(), rhs)
    }

    fn charge_on(self, scale: f64, area: f64) -> Self {
        scale * self * area
    }
}

impl WindowScalar for Complex {
    const LIMIT: usize = MAX_COMPLEX_PANELS;

    fn assemble(
        setting: &Setting<'_, Self>,
        held: &[Facet],
        _below: &[Facet],
        kernel: &mut Option<stratified::Kernel<'_, Self>>,
    ) -> Result<(Vec<Self>, Vec<Self>), SolveError> {
        // A complex solve is always over slabs, whose kernel holds the
        // ground plane: there are no mirror images to subtract.
        let kernel = kernel.as_mut().expect("a complex solve has slabs");
        assembled_complex(held, kernel, &setting.rules, setting.control)
    }

    fn back(matrix: &[Self], diagonal: &[Self], rhs: &[Self]) -> Vec<Self> {
        substitute_ldl(matrix, diagonal, rhs.len(), rhs)
    }

    fn charge_on(self, scale: f64, area: f64) -> Self {
        self * (scale * area)
    }
}

/// The dielectric slabs of a windowed solve and the permittivity of each of
/// their regions, relative to vacuum.
type Layered<'a, T> = Option<(&'a StratifiedMedium, Vec<T>)>;

/// A factored window: its panels, their facets, the potential
/// matrix with the diagonal of its factor, and its floating conductors,
/// eliminated against that factor. Shared read-only by the sections of
/// its run while each is solved.
struct Factored<T> {
    held: Vec<Facet>,
    matrix: Vec<T>,
    diagonal: Vec<T>,
    eliminated: Option<Eliminated<T>>,
}

/// What every window of one solve is factored and solved with.
struct Setting<'a, T> {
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
    layered: Layered<'a, T>,
    /// The [`lateral_span`] of the windows, for the kernels of the slabs.
    span: f64,
    /// The charge of a unit density on a unit area.
    scale: f64,
    rules: Rules,
}

impl<T: WindowScalar> Setting<'_, T> {
    /// A kernel of the dielectric slabs, with the caches of one thread.
    /// Its entries are determined by their keys, so every thread's kernel
    /// gives the same integrals.
    fn kernel(&self) -> Option<stratified::Kernel<'_, T>> {
        self.layered.as_ref().map(|(medium, eps)| {
            stratified::Kernel::new(medium, eps.clone(), self.ordered).with_lateral_span(self.span)
        })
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
        kernel: &mut Option<stratified::Kernel<'_, T>>,
    ) -> Result<Factored<T>, WindowError> {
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
        let (matrix, diagonal) = T::assemble(self, &held, &below, kernel)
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
            let mut solve = |rhs: Vec<T>, excited: usize| {
                refined(&matrix, &held, &rhs, self.control, excited, None, |rhs| {
                    T::back(&matrix, &diagonal, rhs)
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
    fn charges(&self, factored: &Factored<T>, section: &Section) -> Result<Vec<T>, WindowError> {
        let Factored {
            held,
            matrix,
            diagonal,
            eliminated,
        } = factored;
        let mut rhs = vec![T::ZERO; held.len()];
        for panel in &section.panels {
            if let Ok(local) = section.window.binary_search(panel) {
                rhs[local] = T::ONE * held[local].area;
            }
        }
        let density = refined(
            matrix,
            held,
            &rhs,
            self.control,
            self.conductors[section.conductor],
            eliminated.as_ref(),
            |rhs| T::back(matrix, diagonal, rhs),
        )
        .map_err(|error| self.failed(section, error))?;
        Ok(density
            .iter()
            .zip(held.iter())
            .map(|(&x, facet)| x.charge_on(self.scale, facet.area))
            .collect())
    }
}

/// Where the charge of every window goes, in the order of the sections.
struct Shares<'a, T, R: FnMut(usize, usize, T)> {
    /// The row of each conductor, summed over its sections.
    rows: Vec<Vec<T>>,
    /// The pairs of conductors that shared a window.
    shared: BTreeSet<[usize; 2]>,
    /// The floating conductors a window held only in part.
    cut: BTreeSet<String>,
    retain: &'a mut R,
}

impl<T: WindowScalar, R: FnMut(usize, usize, T)> Shares<'_, T, R> {
    /// Names the floating conductors a window holds only in part.
    fn cut(&mut self, setting: &Setting<'_, T>, window: &[usize]) {
        for rank in cut_in(window, setting.floating) {
            let conductor = setting.conductors[rank];
            self.cut
                .insert(setting.panels.conductors[conductor].clone());
        }
    }

    /// Files the charges of the panels of a solved window: the row of its
    /// section, the pairs that shared the window, and the join.
    fn file(&mut self, setting: &Setting<'_, T>, section: &Section, charges: &[T]) {
        let conductor = setting.conductors[section.conductor];
        let row = setting.rows_of[section.conductor].expect("a section is of a held conductor");
        for (&panel, &charge) in section.window.iter().zip(charges) {
            let other = setting.owner[panel];
            // A floating conductor takes the charge it takes, which no
            // row holds; its panels still give it to the join.
            if let Some(column) = setting.rows_of[other] {
                self.rows[row][column] = self.rows[row][column] + charge;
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
fn in_order<T: WindowScalar>(
    setting: &Setting<'_, T>,
    sections: &[Section],
    runs: &[(usize, usize)],
    shares: &mut Shares<'_, T, impl FnMut(usize, usize, T)>,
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
fn on_threads<T: WindowScalar>(
    setting: &Setting<'_, T>,
    sections: &[Section],
    runs: &[(usize, usize)],
    threads: usize,
    shares: &mut Shares<'_, T, impl FnMut(usize, usize, T)>,
) -> Result<(), WindowError> {
    let next = AtomicUsize::new(0);
    let mut results: Vec<OnceLock<Result<Vec<T>, WindowError>>> =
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

/// The rows of a windowed solve before they are combined, and what every
/// result reports.
struct Assembled<T> {
    conductors: Vec<String>,
    rows: Vec<Vec<T>>,
    shared: BTreeSet<[usize; 2]>,
    dropped: Vec<[usize; 2]>,
    complete: bool,
    windows: usize,
    largest_window: usize,
    cut_floating: Vec<String>,
}

fn windowed<T: WindowScalar>(
    mesh: &OrderedMesh<'_>,
    window: &WindowControl,
    control: &SolveControl,
    ground: Option<f64>,
    epsilon_scale: f64,
    layered: Layered<'_, T>,
    mut retain: impl FnMut(usize, usize, T),
) -> Result<Assembled<T>, WindowError> {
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
    let (facets, images) = validated(
        panels,
        control,
        ground,
        layered.as_ref().map(|&(medium, _)| medium),
        usize::MAX,
    )
    .map_err(|error| WindowError::Solve {
        conductor: None,
        error,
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

    let sections = sections(&ordered, &owner, rows_of, window, T::LIMIT).map_err(|over| {
        WindowError::Solve {
            conductor: Some(panels.conductors[input_conductors[over.conductor]].clone()),
            error: SolveError::TooManyPanels {
                panels: over.panels,
                limit: T::LIMIT,
            },
        }
    })?;

    let count = input_conductors.len() - floating.len();
    let span = lateral_span(&ordered, &sections);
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
        span,
        scale: 4.0 * PI * EPSILON_0 * epsilon_scale,
        rules: Rules::new(),
    };
    let runs = runs(&sections);
    // Zero is one, and no more threads than runs of sections to solve.
    let threads = window.threads.max(1).min(runs.len().max(1));
    let mut shares = Shares {
        rows: vec![vec![T::ZERO; count]; count],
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

    let conductors: Vec<String> = input_conductors
        .iter()
        .zip(rows_of.iter())
        .filter(|(_, row)| row.is_some())
        .map(|(&i, _)| panels.conductors[i].clone())
        .collect();
    Ok(Assembled {
        dropped: (0..count)
            .flat_map(|i| (i + 1..count).map(move |j| [i, j]))
            .filter(|pair| !shared.contains(pair))
            .collect(),
        complete: sections.iter().all(|s| s.window.len() == ordered.len()),
        windows: sections.len(),
        largest_window: sections.iter().map(|s| s.window.len()).max().unwrap_or(0),
        conductors,
        rows,
        shared,
        cut_floating: cut.into_iter().collect(),
    })
}

/// [`windowed`] of real permittivities, its rows combined and checked.
fn lossless(
    mesh: &OrderedMesh<'_>,
    window: &WindowControl,
    control: &SolveControl,
    ground: Option<f64>,
    epsilon_scale: f64,
    layered: Layered<'_, f64>,
    retain: impl FnMut(usize, usize, f64),
) -> Result<Windowed, WindowError> {
    let found = windowed(
        mesh,
        window,
        control,
        ground,
        epsilon_scale,
        layered,
        retain,
    )?;
    let (matrix, asymmetry) = combined(&found.rows, &found.shared);
    check(&matrix)?;
    Ok(Windowed {
        conductors: found.conductors,
        matrix,
        control: *window,
        windows: found.windows,
        largest_window: found.largest_window,
        complete: found.complete,
        dropped: found.dropped,
        asymmetry,
        cut_floating: found.cut_floating,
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
    // Root each diagonal first: their product can leave the range of f64.
    combined_over(rows, shared, |row, column| {
        rows[row][row].sqrt() * rows[column][column].sqrt()
    })
}

/// [`combined`] with the disagreement of each pair taken over `scale` of it.
fn combined_over(
    rows: &[Vec<f64>],
    shared: &BTreeSet<[usize; 2]>,
    scale: impl Fn(usize, usize) -> f64,
) -> (Vec<Vec<f64>>, Option<Asymmetry>) {
    let mut matrix = rows.to_vec();
    let mut worst: Option<Asymmetry> = None;
    for &[row, column] in shared {
        let (from_row, from_column) = (rows[row][column], rows[column][row]);
        let mean = 0.5 * (from_row + from_column);
        matrix[row][column] = mean;
        matrix[column][row] = mean;
        let relative = (from_row - from_column).abs() / scale(row, column);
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
