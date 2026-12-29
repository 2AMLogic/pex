//! Distributed RC network of nets. [`extract`] joins the single-layer
//! resistance mesh of each net, and [`extract_multilayer`] the stitched
//! meshes of nets that cross layers through vias, with the panel charges of
//! one capacitance solve of the same shapes, into one [`Network`] that a
//! caller reduces with [`Network::reduce`]. [`extract_windowed`] and its
//! forms build the network from a windowed solve, which takes a mesh
//! above the dense limit: see [Windows](#windows).
//!
//! # Input
//!
//! A [`Net`] is one conductor twice: the [`Extraction`](crate::resistance::Extraction) of its
//! sheet, whose mesh is kept, and the ID of its shapes among the conductors
//! of the [`PanelMesh`]. The [`Maxwell`] result is a solve of that mesh, in
//! any dielectric: what is used is the charge of every panel, which
//! [`capacitance::solve`](crate::capacitance::solve) and
//! [`solve_stratified`](crate::capacitance::solve_stratified) return; or,
//! through [Windows](#windows), a windowed solve gives those charges
//! window by window. Reusing a dense solve requires the same conductor IDs
//! in order, floating set, and ordered panels with the same owners and
//! vertices. A mismatch returns [`Error::SolveMismatch`].
//!
//! A conductor of the solve that no net names is held quiet: with it at zero
//! volts, a net charges its self-capacitance, the diagonal entry of the
//! matrix. One that [floats](crate::capacitance#floating-conductors),
//! [`PanelMesh::floating`], is eliminated by the solve: it has no row, its
//! panels take the charge the field gives them, and no net may name it,
//! an [`Error::FloatingConductor`].
//!
//! # Network
//!
//! Each unknown cell of a net's resistance mesh is a node, named `<net
//! ID>:<cell>`, and each terminal is a kept node under its name. The
//! conductances between neighbouring cells and from a cell to the terminal
//! it touches are those of the mesh, in siemens. So at direct current the
//! terminals of a net draw what its resistance extraction says: their
//! conductance matrix is the Schur complement of the cells.
//!
//! Each panel gives its capacitance to the node whose cell holds the
//! centroid of the panel. That centroid is derived from the vertices, as
//! the solver derives it, and the stored [`Panel::centroid`] is not read.
//! For a panel of net `i`,
//!
//! ```text
//!   g_p = Σ_j q_pj,        c_pj = −q_pj                                (1)
//! ```
//!
//! with `q_pj` the charge on the panel with conductor `j` at one volt and
//! every other at zero, the sum over the nets: `g_p` is the charge left
//! when every net is at one volt, the capacitance of the panel to ground,
//! and `c_pj` its capacitance to the net `j`. Each node sums these signed
//! shares over its panels, separately for ground and for each other net.
//! The ground sum gives the node's capacitor to ground.
//!
//! A node `k` of net `i` shares its coupling to net `j` among the nodes
//! of `j` in proportion to their coupling back to `i`. Let `K_k` and
//! `K_m` be the shares of nodes `k` and `m` against the other net, and
//! `K_i` and `K_j` their sums over each net. The branch from `k` to `m` is
//!
//! ```text
//!   C_km = K_k K_m / ((K_i + K_j) / 2)                              (2)
//! ```
//!
//! Reciprocity gives `K_i = K_j` before rounding. Using their mean keeps
//! the branch independent of net order even when rounding changes the two
//! sums by different amounts. The branches sum to the coupling, minus the
//! entry of the Maxwell matrix in row `i`, column `j`, up to that roundoff.
//! Summed over the nodes of each net, the capacitances are the Maxwell
//! matrix, and the nodal capacitance matrix of the network passes
//! [`verify::capacitance`](crate::verify::capacitance). The charges tell
//! where along net `j` the coupling lands, not where along net `i` it
//! comes from: two uniform wires couple from every node of one to every
//! node of the other in these proportions.
//!
//! A passive branch needs a non-negative node sum. A negative share on
//! one panel reduces the sum only at its own node. Dropping it would
//! overstate the capacitance, and moving it to another node would change
//! the distribution along the net. A negative value within `1e-12` times
//! the largest diagonal entry of the nets counts as roundoff and is left
//! out, first on each panel and then on each node sum. A more negative
//! sum gives [`Error::NegativeShare`] with the node name and the net it
//! couples to, or ground.
//!
//! # Narrowband network
//!
//! [`extract_multilayer_admittance`] takes the complex solve of a
//! conductive stack at one frequency, `Y = G + jω C_eff`, whose panel
//! charges are `q = q' + j q''`. The shares (1) are formed twice, from
//! `q'` for `C_eff` and from `−ω q''` for `G`, checked and branched alike
//! by (2): beside each capacitance to ground or to another net stands a
//! conductance, in siemens, the current through the substrate. The metal
//! conductances of the resistance mesh are unchanged and join nodes of one
//! net only, so every conductance to ground or between nets is the
//! substrate's. The network holds at the frequency of the solve alone.
//!
//! With the nodes of each net shorted, (2) sums to the conductor-level
//! `G` and `C_eff` of [`solve_admittance`](crate::capacitance::solve_admittance).
//! A negative sum of conductance shares at a node gives
//! [`Error::NegativeConductanceShare`]; roundoff is `1e-12` times the
//! largest diagonal entry of the nets of `G` or of `ω C_eff`.
//!
//! # Nets across layers
//!
//! A [`MultilayerNet`] is a set of shapes on several layers, joined by cuts:
//! its [`MultilayerExtraction`] and
//! the ID of the same shapes among the conductors of the panel mesh.
//! [`extract_multilayer`] forms the network as above, with these
//! differences.
//!
//! The nodes are those of the extraction. Every cell under the footprint of
//! a cut on one layer shares one potential and so is one node, and each cut
//! is a resistor between its two landing nodes. An unknown is named `<net
//! ID>:<layer>:<k>`, `k` numbering the unknowns of the net in cell order,
//! layer entry by layer entry; a terminal keeps its name, and a landing that
//! holds a terminal is that terminal.
//!
//! A panel is located in the sheets of its own layer alone, so that shapes
//! one above another each keep their panels. The layer of a panel is the
//! conductor layer of the stackup whose height range, from bottom face to
//! top face, holds the height of its centroid. Where two layers of a net
//! both do, the one with metal at the centroid takes the panel, and if both
//! have, it is an [`Error::AmbiguousLayer`]. A panel over a landing falls to
//! the landing node of its layer, so its capacitance is on that side of the
//! via resistor. The cut itself has no capacitance.
//!
//! Every shape of the net needs its sheet: one that no cut joins to the rest
//! is an
//! [`Error::UnjoinedLayer`](crate::resistance::Error::UnjoinedLayer) of the
//! resistance extraction, and a panel with no sheet of its layer under it an
//! [`Error::PanelOffSheet`].
//!
//! The landing is an ideal equipotential, and the branches into it keep
//! their length to the cell centres inside it, so each side of a via has a
//! resistance that exceeds that to the edge of the footprint by half a cell.
//! `cargo test --test rc two_layer -- --nocapture` extracts a wire of 49 µm
//! on M1 (10 ohm per square), a 1 by 1 µm cut of 100 ohm and 49 µm on M2 (5
//! ohm per square), 1 µm wide thin sheets 0.3 µm thick at 0.5 and 1.3 µm
//! over a ground plane in a dielectric of 3.9, with panels of at most 1 µm,
//! and compares the Elmore delay at the open end with `Σ_p C_p R(x_p)`,
//! `R(x)` the resistance from the driver to the point of panel `p` with
//! each landing an equipotential. At cells of 1, 0.5 and 0.25 µm the
//! relative error is at most 1.5 %, 0.75 % and 0.4 %.
//!
//! # Units
//!
//! The resistance mesh is in the integer coordinate units of its
//! conductor, and the panels in metres. `dbu_um` is the length of one
//! coordinate unit in micrometres, the value the panel mesh was cut with,
//! and every panel centroid is divided by it before it is located. A
//! centroid that falls in no cell of its sheet, by a drawing unit that is
//! not the one the panels were cut in or by two extractions of different
//! shapes, is an [`Error::PanelOffSheet`].
//!
//! With a nonzero etch bias the panel mesh is that of the shapes as
//! etched, since [`capacitance::mesh`](crate::capacitance::mesh) moves
//! them by the bias of their layers. The sheet of a net is then to be
//! [`extract_biased`](crate::resistance::extract_biased) or
//! [`Conductor::biased`](crate::resistance::Conductor::biased) of the same
//! bias and database unit. Under a sheet left as drawn the panels of a
//! mesh that moved give another network, their charge landing on cells
//! that are not under them, or fall off it, an [`Error::PanelOffSheet`].
//!
//! # Panels of a thick conductor
//!
//! The top, bottom and side panels of a finite-thickness shape are
//! located alike, by the `x` and `y` of their centroids. A top or bottom
//! panel falls inside a cell. The centroid of a side panel lies on the
//! outline of the conductor, and any centroid can lie on a face between
//! two cells; of the cells that hold the point the one whose outline is
//! nearest takes it, then the one whose centre is nearest, then a fixed
//! order of the mesh. For a straight wire on a mesh whose columns are the
//! panels, the end walls fall to the first and last cells and the long
//! walls to the cells along them, so the capacitance is spread along the
//! wire as it is on the conductor. A panel over a rectangle terminal
//! falls to that terminal.
//!
//! Two wires of finite thickness can couple even when a panel on the
//! far side of one has a negative share. Grading panels towards the
//! edges can also remove negative panel shares. For two copies of the
//! 100 by 1 µm wire [below](#delay-of-a-wire), `cargo test --test rc thick_wires`
//! checks gaps of 0.2, 0.5 and 2 µm with 10 µm cells and ungraded panels
//! of the same pitch, and the 0.5 µm gap again with `edge_grading = 2`.
//! All give passive networks.
//!
//! With finer cells a negative panel can land alone. For the same wires
//! shortened to 10 µm at a gap of 0.5 µm, two 0.5 µm cells across each
//! wire work with 0.5 µm panels. With 1 µm panels a node retains a
//! negative coupling sum and the extraction is refused.
//!
//! # Delay of a wire
//!
//! A wire driven at one end and open at the other has the Elmore delay
//! `R C / 2` at its open end, `R` its resistance and `C` its capacitance
//! to ground, and `3 R C / 8` at its midpoint (W. C. Elmore, *The
//! transient response of damped linear networks with particular regard to
//! wideband amplifiers*, J. Appl. Phys. 19 (1948) 55,
//! doi:10.1063/1.1697872, for the first moment). Half the capacitance at
//! either end gives `R C / 2` at the open end too, and `R C / 4` at the
//! midpoint: the midpoint tells the two apart.
//!
//! `cargo test --test rc -- --nocapture` extracts a 100 by 1 µm wire of
//! 10 ohm per square, 0.3 µm thick, 0.5 µm over a ground plane in a
//! dielectric of 3.9, into `N` cells of one row with full-width end
//! contacts, and a panel mesh of the same `N` columns (`aligned`) or of
//! `1.5 N` columns (`offset`), 0.3 µm thick. It prints the Elmore delay
//! at the open end against `R C / 2` and, at the cell nearest the
//! midpoint, against `3 R C / 8`, as relative errors. The references are
//! the resistance of the extraction, exactly 1 kohm, and the capacitance
//! of the solve, 16.84 to 16.85 fF.
//!
//! | `N` | Panels, aligned | Open end | Midpoint | Panels, offset | Open end | Midpoint |
//! |-----|------------------|----------|----------|----------------|----------|----------|
//! | 1 | 6 | −3.3e-16 | +3.3e-1 | | | |
//! | 2 | 10 | −3.3e-16 | −3.3e-1 | | | |
//! | 4 | 18 | −5.2e-15 | −1.7e-1 | 26 | −1.4e-2 | −2.2e-1 |
//! | 5 | 22 | +3.1e-15 | +1.1e-2 | | | |
//! | 10 | 42 | +7.5e-15 | −6.9e-2 | 62 | −2.8e-2 | −8.1e-2 |
//! | 20 | 82 | −7.8e-16 | −3.6e-2 | 122 | −9.9e-3 | −4.6e-2 |
//! | 25 | 102 | −1.5e-14 | −2.3e-3 | | | |
//! | 50 | 202 | −2.2e-16 | −1.6e-2 | 302 | −2.3e-3 | −1.7e-2 |
//!
//! A thin sheet gives the open end the same, and at the midpoint +1.2e-2
//! at `N` 5, −1.3e-3 at `N` 25 aligned, and −8.6e-2 at `N` 10 offset.
//!
//! An aligned mesh is mirror-symmetric, so the open end is at `R C / 2`
//! within 1e-9 at every `N`. The cell nearest the midpoint is the middle
//! one for odd `N`, and the discrete sum there is `3 R C / 8 (1 + 1 / (3
//! N²))` for a uniform wire; for even `N` it is half a cell short of the
//! midpoint and the error falls as `1 / N`. From five cells on the
//! midpoint is within 10 % of `3 R C / 8`, and below that it is not.
//! Offset columns put the panels off the cell centres, and the open end
//! is within 5 % from ten cells on, halving with the cell.
//!
//! The test also runs two such wires as thin sheets, 0.5 µm apart, in
//! ngspice: the full network of 44 nodes and its reduction at a threshold
//! of 1e-13 s, 12 nodes. A step of 1 V in 1 ps on the near end of the
//! aggressor, the other three ends open, gives the victim a peak noise of
//! 0.174731 V at either end and the far end of the aggressor a 50 %
//! delay of 15.083 ps, the same in the reduced network within 1e-6 and
//! 1e-4.
//!
//! # Windows
//!
//! A mesh above the dense limit of 8192 panels has no [`Maxwell`].
//! [`extract_windowed`] builds the network of the same [`Net`]s from a
//! windowed solve of the mesh, as
//! [`solve_windowed`](crate::capacitance::solve_windowed) makes it: the
//! [`Medium`], the halo and section side of a [`WindowControl`] and the
//! [`SolveControl`] take the place of `maxwell`.
//! [`extract_windowed_stratified`] is its form in dielectric slabs,
//! [`extract_windowed_multilayer`] and
//! [`extract_windowed_multilayer_stratified`] those of nets across layers.
//! The result, a [`WindowedExtraction`], holds the [`Extraction`] and the
//! [`Windowed`] solve: its matrix over every conductor of the mesh, and
//! the pairs whose coupling the halo dropped, by conductor through
//! [`Windowed::dropped_pairs`]. Both paths use the branch calculation
//! [above](#network).
//!
//! A window solve holds one section of one conductor at one volt, every
//! other panel of the window at zero, and gives the charge of each panel
//! of the window. The sections of a conductor are solved one after
//! another, and the charges of a panel of a net are summed over them: the
//! sum `q` goes to the ground share of the node `k` that holds the panel,
//! whatever net's sections were excited, and `−q` to the share of `k`
//! against net `j` when they were net `j`'s. Those shares are rounded
//! panel by panel as in the dense join, so a negative share is kept aside
//! until the matrix gives the roundoff of (1). The node of every panel of
//! a net is found from its vertex-derived centroid before the first window
//! is solved. A panel of a conductor no net names files nothing, as a
//! window that excites such a conductor. No table over conductors and
//! panels is formed. The join keeps two sums per panel, the negative shares,
//! one share per node and one vector per pair of nets that a window held
//! together. The windows are filed in the order of the solve, which
//! depends neither on the order of the shapes nor on
//! [`threads`](crate::capacitance::WindowControl::threads), the count of
//! threads that solved them: the charges reach the join on the calling
//! thread, in that order, so the same shapes drawn in any order, on any
//! count of threads, give the same network bit for bit.
//!
//! The IDs of the mesh name the rows of the matrix and the dropped pairs,
//! so one that appears twice is an [`Error::DuplicateConductorId`].
//!
//! The rows of two nets come from different windows and give two
//! estimates of one coupling, whose mean the windowed matrix `W` holds.
//! The shares the nodes of net `i` file against net `j` sum to one
//! estimate, those of `j` against `i` to the other. Each vector is scaled,
//! in proportion, to the mean coupling `K_ij = −W[i][j]`,
//!
//! ```text
//!   c'_kj = c_kj · K_ij / Σ_k c_kj                                       (3)
//! ```
//!
//! where the sum of the denominator is that before any panel share was
//! rounded to zero, and the ground share of `k` gives up what its shares against the other
//! nets gained, so that the node keeps charging `g_k + Σ_j c'_kj`, the
//! charge of its panels with their own net at one volt. With `c'` for
//! `c`, (2) forms the branches. Summed over the nodes of each net, the
//! capacitances are then the windowed matrix on the nets, but for the
//! roundoff left out as in the dense path, the conductors no net names
//! held quiet as there; a pair the halo dropped
//! has no shares and no branch.
//!
//! With an infinite halo every window is the whole mesh, and the sections
//! of a conductor add up to its excitation, so the two estimates agree
//! and the network is that of the dense path, within the roundoff of
//! another order of the panels. `cargo test --test rc_windowed -- \
//! --nocapture` holds every element to 1e-9 of the dense one: nine thin
//! lines of 10 µm over a ground plane and in the open, each whole and in
//! sections of 2.5 and 1 µm; a two-layer net beside a victim, in one
//! dielectric and in slabs; and four lines in dielectric slabs in sections
//! of 2 µm; and two wires 1 mm apart, whose panel shares include negative
//! ones at roundoff. The largest relative difference measured is 8.6e-15.
//! The same shapes in another order give the same network bit for bit,
//! including two strips sharing a via landing. Reversing two unequal wires
//! 1 mm apart gives identical elements by node name in both joins, even
//! when the two nets lose different amounts to rounding. With
//! a finite halo the capacitances summed over the nodes of each net are
//! the windowed matrix of the result within 1e-9 of its largest diagonal
//! entry: at halos of 1.5 and 0.5 µm, where the asymmetry of the estimates
//! is 2.2e-3 and 2.9e-3, measured 3.9e-16. A bus of 260 lines of 8320
//! panels, three neighbouring lines as nets, gives a network of 30 nodes at
//! a halo of 2.5 µm.
//!
//! A windowed [narrowband network](#narrowband-network),
//! [`extract_windowed_multilayer_admittance`], files the two parts of each
//! complex charge as two sets of shares, and scales the capacitances to the
//! windowed `C_eff` and the conductances to the windowed `G` by (3). With an
//! infinite halo, `cargo test --test windowed_narrowband` compares each
//! branch with the dense network to within 1e-9 of the largest substrate
//! conductance diagonal for substrate branches, the largest capacitance
//! for capacitors and the link's own conductance for metal links.
//! A negative branch is refused as in the dense join.
//!
//! # Errors
//!
//! Nothing is built on a fault: a `dbu_um` that is not finite and
//! positive; a [`Maxwell`] that is not a solve of the [`PanelMesh`]; a net
//! that names no conductor of the mesh, the conductor of another net, or
//! one that floats; a
//! panel off the sheet of its net; a layer the stackup does not hold or a
//! panel on two layers, in [`extract_multilayer`]; a negative node sum; a
//! windowed solve that fails, a matrix that breaks an invariant included,
//! as an [`Error::Window`]; a coupling the windowed matrix has and the
//! nodes of one of its two nets do not carry, an
//! [`Error::InconsistentCoupling`]; and a
//! network that
//! [`Network::new`] refuses, a terminal name that repeats across the nets
//! or a cell name.
//!
//! # Example
//!
//! ```
//! use pex::capacitance::{
//!     mesh, solve, Boundary, Geometry, Medium, MeshControl as PanelMeshControl, Shape,
//!     SolveControl, SurfaceConvention,
//! };
//! use pex::rc::{extract, Net};
//! use pex::resistance::{extract as sheet, Conductor, MeshControl, Point, Solver, Terminal};
//! use pex::stackup::Stackup;
//!
//! let stackup = Stackup::from_toml(r#"
//! vias = []
//!
//! [[dielectrics]]
//! z_bottom_um = 0.0
//! thickness_um = 0.5
//! epsilon_r = 3.9
//!
//! [[conductors]]
//! name = "M1"
//! gds_layer = 68
//! gds_datatype = 20
//! z_bottom_um = 0.5
//! thickness_um = 0.3
//! sheet_resistance_ohm_per_sq = 0.1
//! etch_bias_um = 0.0
//! "#).unwrap();
//! // A 10 by 1 µm wire in a 1 nm database unit, in four cells.
//! let outline = vec![
//!     Point::new(0, 0),
//!     Point::new(10_000, 0),
//!     Point::new(10_000, 1_000),
//!     Point::new(0, 1_000),
//! ];
//! let conductor = Conductor {
//!     sheet_resistance: 0.1,
//!     outline: outline.clone(),
//!     holes: Vec::new(),
//!     terminals: vec![
//!         Terminal::edge("in", Point::new(0, 0), Point::new(0, 1_000)),
//!         Terminal::edge("out", Point::new(10_000, 1_000), Point::new(10_000, 0)),
//!     ],
//! };
//! let sheet = sheet(
//!     &conductor,
//!     &MeshControl {
//!         max_cell: 2_500.0,
//!         regions: Vec::new(),
//!     },
//!     &Solver::default(),
//! )
//! .unwrap();
//! let geometry = Geometry {
//!     stackup: &stackup,
//!     dbu_um: 0.001,
//!     surface: SurfaceConvention::FiniteThickness,
//! floating: Default::default(),
//!     shapes: vec![Shape {
//!         layer: "M1".into(),
//!         conductor: "w".into(),
//!         outline,
//!         holes: Vec::new(),
//!     }],
//! };
//! let panels =
//!     mesh(&geometry, &PanelMeshControl { max_edge_um: 2.5, edge_grading: 0 }).unwrap();
//! let medium = Medium {
//!     epsilon_r: 3.9,
//!     boundary: Boundary::GroundPlane { z_um: 0.0 },
//! };
//! let maxwell = solve(&panels, &medium, &SolveControl::default()).unwrap();
//! let extraction = extract(
//!     &[Net {
//!         conductor: "w",
//!         sheet: &sheet,
//!     }],
//!     &panels,
//!     &maxwell,
//!     0.001,
//! )
//! .unwrap();
//! // Four cells, then the two terminals, kept.
//! assert_eq!(extraction.nets[0].cells, [0, 1, 2, 3]);
//! assert_eq!(extraction.nets[0].terminals, [4, 5]);
//! assert_eq!(extraction.network.nodes().len(), 6);
//! // Every cell is far quicker than 1 fs: only the terminals remain.
//! let reduction = extraction.network.reduce(1e-15).unwrap();
//! assert_eq!(reduction.network.nodes().len(), 2);
//!
//! // The same network from a windowed solve in sections of 5 µm. The mesh
//! // is small, so an infinite halo takes it whole and nothing is dropped.
//! use pex::capacitance::WindowControl;
//! use pex::rc::extract_windowed;
//! let windowed = extract_windowed(
//!     &[Net {
//!         conductor: "w",
//!         sheet: &sheet,
//!     }],
//!     &panels,
//!     &medium,
//!     &WindowControl {
//!         halo_um: f64::INFINITY,
//!         section_um: 5.0,
//!         threads: 1,
//!     },
//!     &SolveControl::default(),
//!     0.001,
//! )
//! .unwrap();
//! assert!(windowed.solve.complete);
//! assert_eq!(windowed.extraction.nets[0].cells, [0, 1, 2, 3]);
//! // The net's capacitances to ground sum to the windowed matrix, here of
//! // one conductor.
//! let ground: f64 = windowed
//!     .extraction
//!     .network
//!     .elements()
//!     .iter()
//!     .filter(|e| e.b.is_none())
//!     .map(|e| e.kind.value())
//!     .sum();
//! assert!((ground - windowed.solve.matrix[0][0]).abs() < 1e-12 * ground);
//! ```

use std::collections::BTreeMap;

use crate::capacitance::windowed::{
    admittance_retaining, solve_retaining, Dielectric, OrderedMesh,
};
use crate::capacitance::{
    AdmittanceCharges, Maxwell, Medium, Panel, PanelMesh, SolveControl, SolveError,
    StratifiedMedium, WindowControl, WindowError, Windowed, WindowedAdmittance,
};
use crate::reduce::{Element, Network, Node};
use crate::resistance::{Extraction as Sheet, LayerLocator, Location, MultilayerExtraction};
use crate::stackup::Stackup;

/// A share below zero by more than this fraction of the largest
/// diagonal entry of the nets is not the rounding of the solve.
const SHARE_FLOOR: f64 = 1e-12;

/// Metres per micrometre.
const MICROMETRE: f64 = 1e-6;

/// A panel centroid this fraction of the top of a layer above or below it is
/// still at the height of the layer.
const HEIGHT_TOLERANCE: f64 = 1e-9;

/// One net of the layer: its sheet and the ID of its shapes.
#[derive(Debug, Clone, Copy)]
pub struct Net<'a> {
    /// The ID of the net among the conductors of the [`PanelMesh`].
    pub conductor: &'a str,
    /// The single-layer resistance extraction of the net.
    pub sheet: &'a Sheet,
}

/// One net across layers: its stitched extraction and the ID of its shapes.
#[derive(Debug, Clone, Copy)]
pub struct MultilayerNet<'a> {
    /// The ID of the net among the conductors of the [`PanelMesh`].
    pub conductor: &'a str,
    /// The resistance extraction of the net, from
    /// [`extract_multilayer_mesh`](crate::resistance::extract_multilayer_mesh).
    pub extraction: &'a MultilayerExtraction,
}

/// The nodes of one net in the [`Network`] of an [`Extraction`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NetNodes {
    /// The node of each terminal of the net, in terminal order.
    pub terminals: Vec<usize>,
    /// The node of each unknown of the net. For a [`Net`], the unknown
    /// cells in cell order, the index of
    /// [`Extraction::cell_centre`](crate::resistance::Extraction::cell_centre);
    /// for a [`MultilayerNet`], the
    /// [unknowns](crate::resistance::MultilayerExtraction) of its
    /// extraction, where the cells of a landing are one.
    pub cells: Vec<usize>,
}

/// Result of [`extract`].
#[derive(Debug, Clone, PartialEq)]
pub struct Extraction {
    /// The network of every net, ready for [`Network::reduce`].
    pub network: Network,
    /// The nodes of each net, in the order of the nets.
    pub nets: Vec<NetNodes>,
}

/// Result of [`extract_windowed`], [`extract_windowed_stratified`],
/// [`extract_windowed_multilayer`] and
/// [`extract_windowed_multilayer_stratified`].
#[derive(Debug, Clone, PartialEq)]
pub struct WindowedExtraction {
    /// The network of every net and the nodes of each net, as
    /// [`extract`] gives them.
    pub extraction: Extraction,
    /// The windowed solve the network was built from: its matrix over
    /// every conductor of the mesh, the pairs whose coupling was dropped
    /// and the asymmetry of the estimates.
    pub solve: Windowed,
}

/// Result of [`extract_windowed_multilayer_admittance`].
#[derive(Debug, Clone, PartialEq)]
pub struct WindowedAdmittanceExtraction {
    /// The network of every net and the nodes of each net.
    pub extraction: Extraction,
    /// The windowed solve the network was built from.
    pub solve: WindowedAdmittance,
}

/// Why no [`Network`] was built.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `dbu_um` is not finite and strictly positive.
    InvalidDatabaseUnit(f64),
    /// The Maxwell result has no charges for this mesh's ordered conductors,
    /// floating set and panels, or its ports, dimensions or values are invalid.
    SolveMismatch,
    /// Net `0` names the conductor `1`, which is no conductor of the panel
    /// mesh.
    UnknownConductor { net: usize, conductor: String },
    /// The panel mesh of a windowed extraction holds the ID `conductor`
    /// more than once, so a name does not say which conductor is meant.
    DuplicateConductorId { conductor: String },
    /// Net `net` names the conductor of net `first`.
    RepeatedConductor { net: usize, first: usize },
    /// Net `net` names the conductor `conductor`, which floats in the
    /// solve: it has no row and no column, so no network can be built
    /// for it.
    FloatingConductor { net: usize, conductor: String },
    /// The centroid of panel `panel` lies in no cell of the sheet of its
    /// net: the two extractions are not of the same shapes in the same
    /// drawing unit.
    PanelOffSheet { panel: usize },
    /// Net `net` has a sheet on `layer`, which is no conductor layer of the
    /// stackup.
    UnknownLayer { net: usize, layer: String },
    /// The height of panel `panel` is within more than one of the layers of
    /// its net, and its centroid in a sheet of more than one of them.
    AmbiguousLayer { panel: usize },
    /// The panels at `node` sum to `value` farads to ground (`None`) or
    /// to conductor `other`, below zero by more than `tolerance` farads;
    /// from a windowed solve, after the shares were scaled, see
    /// [Windows](#windows). Refine the panels or grade them towards the
    /// edges.
    NegativeShare {
        node: String,
        other: Option<String>,
        value: f64,
        tolerance: f64,
    },
    /// As [`Error::NegativeShare`], for the substrate conductance of a
    /// [narrowband network](extract_multilayer_admittance): the panels at
    /// `node` sum to `value` siemens to ground (`None`) or to conductor
    /// `other`, below zero by more than `tolerance` siemens.
    NegativeConductanceShare {
        node: String,
        other: Option<String>,
        value: f64,
        tolerance: f64,
    },
    /// The windowed solve failed: an invalid control, a window above the
    /// dense limit or that does not solve, or a matrix that breaks an
    /// invariant.
    Window(WindowError),
    /// The nodes of net `net` share `value` farads with the conductor
    /// `other` of another net, which is not positive, while the windowed
    /// matrix couples the two by `coupling` farads: its two estimates of
    /// the coupling disagree. Widen the halo or refine the panels.
    InconsistentCoupling {
        net: usize,
        other: String,
        value: f64,
        coupling: f64,
    },
    /// As [`Error::InconsistentCoupling`], for the substrate conductance of
    /// a windowed [narrowband network](extract_windowed_multilayer_admittance):
    /// `value` and `coupling` are in siemens.
    InconsistentConductanceCoupling {
        net: usize,
        other: String,
        value: f64,
        coupling: f64,
    },
    /// [`Network::new`] refused the nodes or the elements: a terminal name
    /// that repeats across the nets or a cell name, or a value that is not
    /// finite and positive.
    Network(crate::reduce::Error),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidDatabaseUnit(dbu) => {
                write!(f, "database unit must be finite and positive, got {dbu}")
            }
            Self::SolveMismatch => {
                write!(f, "the Maxwell result is not a solve of the panel mesh")
            }
            Self::UnknownConductor { net, conductor } => write!(
                f,
                "net {net} names conductor {conductor:?}, which the panel mesh does not hold"
            ),
            Self::DuplicateConductorId { conductor } => write!(
                f,
                "the panel mesh holds conductor {conductor:?} more than once"
            ),
            Self::RepeatedConductor { net, first } => {
                write!(f, "net {net} names the conductor of net {first}")
            }
            Self::FloatingConductor { net, conductor } => write!(
                f,
                "net {net} names conductor {conductor:?}, which floats in the capacitance \
                 solve and has no row or column"
            ),
            Self::PanelOffSheet { panel } => write!(
                f,
                "the centroid of panel {panel} lies in no cell of its sheet: the extractions \
                 must be of the same shapes in the same drawing unit"
            ),
            Self::UnknownLayer { net, layer } => write!(
                f,
                "net {net} has a sheet on layer {layer:?}, which the stackup does not hold"
            ),
            Self::AmbiguousLayer { panel } => write!(
                f,
                "panel {panel} is at the height of two layers of its net with metal at its centroid"
            ),
            Self::NegativeShare {
                node,
                other,
                value,
                tolerance,
            } => {
                write!(f, "node {node:?} has negative capacitance to ")?;
                match other {
                    Some(other) => write!(f, "conductor {other:?}")?,
                    None => write!(f, "ground")?,
                }
                write!(
                    f,
                    " after summing its panels ({value:e} F, tolerance {tolerance:e} F). \
                     Refine or grade the panels"
                )
            }
            Self::NegativeConductanceShare {
                node,
                other,
                value,
                tolerance,
            } => {
                write!(f, "node {node:?} has negative conductance to ")?;
                match other {
                    Some(other) => write!(f, "conductor {other:?}")?,
                    None => write!(f, "ground")?,
                }
                write!(
                    f,
                    " after summing its panels ({value:e} S, tolerance {tolerance:e} S). \
                     Refine or grade the panels; a port pair that conducts a negative share \
                     at this frequency has no passive branch"
                )
            }
            Self::Window(error) => write!(f, "the windowed solve failed: {error}"),
            Self::InconsistentCoupling {
                net,
                other,
                value,
                coupling,
            } => write!(
                f,
                "the nodes of net {net} share {value:e} F with conductor {other:?}, which is \
                 not positive, while the windowed matrix couples the two by {coupling:e} F. \
                 Widen the halo or refine the panels"
            ),
            Self::InconsistentConductanceCoupling {
                net,
                other,
                value,
                coupling,
            } => write!(
                f,
                "the nodes of net {net} share {value:e} S with conductor {other:?}, which is \
                 not positive, while the windowed matrix couples the two by {coupling:e} S. \
                 Widen the halo or refine the panels"
            ),
            Self::Network(error) => write!(f, "invalid network: {error}"),
        }
    }
}

impl std::error::Error for Error {}

/// Builds the distributed RC network of the `nets` from their resistance
/// meshes and the panel charges of `maxwell`, a solve of `panels` cut with
/// `dbu_um` micrometres to a coordinate unit.
///
/// # Errors
///
/// An [`Error`] names the first fault, and nothing is built on a fault;
/// see [what an error names](#errors).
pub fn extract(
    nets: &[Net<'_>],
    panels: &PanelMesh,
    maxwell: &Maxwell,
    dbu_um: f64,
) -> Result<Extraction, Error> {
    let (parts, locate) = sheets(nets);
    join(parts, panels, maxwell, None, dbu_um, locate.as_ref())
}

/// [`extract`] for nets that cross layers: see [Nets across
/// layers](#nets-across-layers). `stackup` is the one `panels` were cut
/// against, which gives the height of each layer.
///
/// # Errors
///
/// An [`Error`] names the first fault, and nothing is built on a fault;
/// see [what an error names](#errors).
pub fn extract_multilayer(
    nets: &[MultilayerNet<'_>],
    panels: &PanelMesh,
    maxwell: &Maxwell,
    stackup: &Stackup,
    dbu_um: f64,
) -> Result<Extraction, Error> {
    let (parts, locate) = stitched(nets, stackup)?;
    join(parts, panels, maxwell, None, dbu_um, locate.as_ref())
}

/// [`extract_multilayer`] from a complex solve of `panels`, a
/// [`solve_admittance_charges`](crate::capacitance::solve_admittance_charges)
/// at one frequency: the [narrowband network](#narrowband-network).
///
/// # Errors
///
/// An [`Error`] names the first fault, and nothing is built on a fault;
/// see [what an error names](#errors).
pub fn extract_multilayer_admittance(
    nets: &[MultilayerNet<'_>],
    panels: &PanelMesh,
    solve: &AdmittanceCharges,
    stackup: &Stackup,
    dbu_um: f64,
) -> Result<Extraction, Error> {
    let (parts, locate) = stitched(nets, stackup)?;
    join(
        parts,
        panels,
        &solve.capacitance,
        Some((&solve.conductance, solve.admittance.omega())),
        dbu_um,
        locate.as_ref(),
    )
}

/// [`extract`] from a windowed solve of `panels` in the homogeneous
/// `medium`, with the halo and the section side of `window`: see
/// [Windows](#windows).
///
/// # Errors
///
/// An [`Error`] names the first fault, and nothing is built on a fault;
/// see [what an error names](#errors).
pub fn extract_windowed(
    nets: &[Net<'_>],
    panels: &PanelMesh,
    medium: &Medium,
    window: &WindowControl,
    control: &SolveControl,
    dbu_um: f64,
) -> Result<WindowedExtraction, Error> {
    let (parts, locate) = sheets(nets);
    join_windowed(
        parts,
        panels,
        &Dielectric::Homogeneous(medium),
        window,
        control,
        dbu_um,
        locate.as_ref(),
    )
}

/// [`extract_windowed`] in dielectric slabs, as
/// [`solve_windowed_stratified`](crate::capacitance::solve_windowed_stratified)
/// takes them.
///
/// # Errors
///
/// An [`Error`] names the first fault, and nothing is built on a fault;
/// see [what an error names](#errors).
pub fn extract_windowed_stratified(
    nets: &[Net<'_>],
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    window: &WindowControl,
    control: &SolveControl,
    dbu_um: f64,
) -> Result<WindowedExtraction, Error> {
    let (parts, locate) = sheets(nets);
    join_windowed(
        parts,
        panels,
        &Dielectric::Stratified(medium),
        window,
        control,
        dbu_um,
        locate.as_ref(),
    )
}

/// [`extract_windowed`] for nets that cross layers, as [`extract_multilayer`]
/// takes them; `stackup` is the one `panels` were cut against.
///
/// # Errors
///
/// An [`Error`] names the first fault, and nothing is built on a fault;
/// see [what an error names](#errors).
pub fn extract_windowed_multilayer(
    nets: &[MultilayerNet<'_>],
    panels: &PanelMesh,
    medium: &Medium,
    window: &WindowControl,
    control: &SolveControl,
    stackup: &Stackup,
    dbu_um: f64,
) -> Result<WindowedExtraction, Error> {
    let (parts, locate) = stitched(nets, stackup)?;
    join_windowed(
        parts,
        panels,
        &Dielectric::Homogeneous(medium),
        window,
        control,
        dbu_um,
        locate.as_ref(),
    )
}

/// [`extract_windowed_stratified`] for nets that cross layers, as
/// [`extract_multilayer`] takes them; `stackup` is the one `panels` were
/// cut against.
///
/// # Errors
///
/// An [`Error`] names the first fault, and nothing is built on a fault;
/// see [what an error names](#errors).
pub fn extract_windowed_multilayer_stratified(
    nets: &[MultilayerNet<'_>],
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    window: &WindowControl,
    control: &SolveControl,
    stackup: &Stackup,
    dbu_um: f64,
) -> Result<WindowedExtraction, Error> {
    let (parts, locate) = stitched(nets, stackup)?;
    join_windowed(
        parts,
        panels,
        &Dielectric::Stratified(medium),
        window,
        control,
        dbu_um,
        locate.as_ref(),
    )
}

/// [`extract_multilayer_admittance`] from a
/// [windowed solve](crate::capacitance::solve_windowed_admittance) of
/// `panels` at `frequency_hz` hertz, for a mesh above the limit of one
/// complex dense solve: the [narrowband network](#narrowband-network) with
/// both its capacitances and its conductances scaled as [Windows](#windows)
/// describes.
///
/// # Errors
///
/// An [`Error`] names the first fault, and nothing is built on a fault;
/// see [what an error names](#errors).
#[allow(clippy::too_many_arguments)]
pub fn extract_windowed_multilayer_admittance(
    nets: &[MultilayerNet<'_>],
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    frequency_hz: f64,
    window: &WindowControl,
    control: &SolveControl,
    stackup: &Stackup,
    dbu_um: f64,
) -> Result<WindowedAdmittanceExtraction, Error> {
    let (parts, locate) = stitched(nets, stackup)?;
    join_windowed_admittance(
        parts,
        panels,
        medium,
        frequency_hz,
        window,
        control,
        dbu_um,
        locate.as_ref(),
    )
}

/// The resistive part of one net. Its nodes are numbered from zero: the
/// unknowns `cells`, by name, then the `terminals`. `links` are the
/// conductances `(a, b, g)` of its resistance mesh, each once, read where
/// the elements are emitted: nothing is collected here.
struct Part<'a, L> {
    conductor: &'a str,
    cells: Vec<String>,
    terminals: &'a [String],
    links: L,
}

/// The node of net `n` that holds panel `p`, with its centroid at `(x, y)`
/// in database units and height `z` in metres.
type Locate<'a> = dyn Fn(usize, usize, f64, f64, f64) -> Result<usize, Error> + 'a;

/// The resistive parts of the nets, each with its `L` of links, and where
/// a panel of a net lies.
type Parts<'a, L> = (Vec<Part<'a, L>>, Box<Locate<'a>>);

/// The resistive parts of the single-layer `nets`, and where a panel of a
/// net lies in the sheet of the net.
fn sheets<'a>(nets: &[Net<'a>]) -> Parts<'a, impl Iterator<Item = (usize, usize, f64)> + 'a> {
    let locators: Vec<_> = nets.iter().map(|net| net.sheet.locator()).collect();
    let unknowns: Vec<usize> = nets.iter().map(|net| net.sheet.unknowns()).collect();
    let parts = nets
        .iter()
        .map(|net| Part {
            conductor: net.conductor,
            cells: (0..net.sheet.unknowns())
                .map(|k| format!("{}:{k}", net.conductor))
                .collect(),
            terminals: &net.sheet.terminals,
            links: net.sheet.links(),
        })
        .collect();
    let locate = move |n: usize, p: usize, x: f64, y: f64, _: f64| match locators[n].locate(x, y) {
        Some(Location::Unknown(k)) => Ok(k),
        Some(Location::Terminal(t)) => Ok(unknowns[n] + t),
        None => Err(Error::PanelOffSheet { panel: p }),
    };
    (parts, Box::new(locate))
}

/// The resistive parts of the `nets` across layers, and where a panel of a
/// net lies, in the sheets of its own layer alone, as
/// [Nets across layers](#nets-across-layers) describes.
fn stitched<'a>(
    nets: &[MultilayerNet<'a>],
    stackup: &Stackup,
) -> Result<Parts<'a, impl Iterator<Item = (usize, usize, f64)> + 'a>, Error> {
    // The layer entries of each net, each with its height range in metres.
    let mut entries: Vec<Vec<(LayerLocator<'a>, [f64; 2])>> = Vec::with_capacity(nets.len());
    for (n, net) in nets.iter().enumerate() {
        let mut layers = Vec::new();
        for locator in net.extraction.locators() {
            let Some(layer) = stackup
                .conductors
                .iter()
                .find(|layer| layer.name == locator.layer())
            else {
                return Err(Error::UnknownLayer {
                    net: n,
                    layer: locator.layer().to_owned(),
                });
            };
            let top = layer.z_bottom_um + layer.thickness_um;
            let slack = HEIGHT_TOLERANCE * top.abs().max(layer.thickness_um);
            let range = [layer.z_bottom_um - slack, top + slack].map(|z| z * MICROMETRE);
            layers.push((locator, range));
        }
        entries.push(layers);
    }
    let parts = nets
        .iter()
        .map(|net| Part {
            conductor: net.conductor,
            cells: net
                .extraction
                .unknown_layers()
                .iter()
                .enumerate()
                .map(|(k, layer)| format!("{}:{layer}:{k}", net.conductor))
                .collect(),
            terminals: &net.extraction.network.terminals,
            links: net.extraction.links().iter().copied(),
        })
        .collect();
    let locate = move |n: usize, p: usize, x: f64, y: f64, z: f64| -> Result<usize, Error> {
        let mut found: Option<(&str, usize)> = None;
        for (entry, [low, high]) in &entries[n] {
            if z < *low || z > *high {
                continue;
            }
            let Some(node) = entry.locate(x, y) else {
                continue;
            };
            match found {
                Some((layer, _)) if layer != entry.layer() => {
                    return Err(Error::AmbiguousLayer { panel: p });
                }
                Some(_) => {}
                None => found = Some((entry.layer(), node)),
            }
        }
        found
            .map(|(_, node)| node)
            .ok_or(Error::PanelOffSheet { panel: p })
    };
    Ok((parts, Box::new(locate)))
}

/// The nets and the conductors of the panel mesh, which are numbered
/// independently: every index below is that of a net.
struct Naming {
    /// The net of each conductor of the mesh, `None` for one no net names.
    net_of_conductor: Vec<Option<usize>>,
    /// The conductor of each net.
    conductor_of: Vec<usize>,
    /// The row of each net's conductor in the solve; a conductor that
    /// floats has none, and no net may name it.
    row_of: Vec<usize>,
}

fn conductors<L>(nets: &[Part<'_, L>], panels: &PanelMesh) -> Result<Naming, Error> {
    let rows = panels.rows();
    let mut naming = Naming {
        net_of_conductor: vec![None; panels.conductors.len()],
        conductor_of: Vec::with_capacity(nets.len()),
        row_of: Vec::with_capacity(nets.len()),
    };
    for (n, net) in nets.iter().enumerate() {
        let Some(c) = panels.conductors.iter().position(|id| id == net.conductor) else {
            return Err(Error::UnknownConductor {
                net: n,
                conductor: net.conductor.to_owned(),
            });
        };
        if let Some(first) = naming.net_of_conductor[c] {
            return Err(Error::RepeatedConductor { net: n, first });
        }
        let Some(row) = rows[c] else {
            return Err(Error::FloatingConductor {
                net: n,
                conductor: net.conductor.to_owned(),
            });
        };
        naming.net_of_conductor[c] = Some(n);
        naming.conductor_of.push(c);
        naming.row_of.push(row);
    }
    Ok(naming)
}

/// The nodes of the nets in the network, net after net: the unknowns of a
/// net, then its terminals. Node `offsets[n]` is the first of net `n`.
struct Layout {
    cells: Vec<usize>,
    terminals: Vec<usize>,
    offsets: Vec<usize>,
    nodes: Vec<Node>,
}

impl Layout {
    fn new<L>(nets: &[Part<'_, L>]) -> Self {
        let cells: Vec<usize> = nets.iter().map(|net| net.cells.len()).collect();
        let terminals: Vec<usize> = nets.iter().map(|net| net.terminals.len()).collect();
        let mut offsets = vec![0];
        for n in 0..nets.len() {
            offsets.push(offsets[n] + cells[n] + terminals[n]);
        }
        let mut nodes = Vec::with_capacity(*offsets.last().unwrap());
        for net in nets {
            nodes.extend(net.cells.iter().map(Node::new));
            nodes.extend(net.terminals.iter().map(Node::kept));
        }
        Self {
            cells,
            terminals,
            offsets,
            nodes,
        }
    }
}

/// The capacitance shares of every node, each summed over the panels the
/// node holds: `ground[k]` to ground, and `coupling[(i, j)][k]` the share
/// of node `k` of net `i` to net `j`.
struct Shares {
    ground: Vec<f64>,
    coupling: BTreeMap<(usize, usize), Vec<f64>>,
}

impl Shares {
    fn new(layout: &Layout) -> Self {
        Self {
            ground: vec![0.0; layout.nodes.len()],
            coupling: BTreeMap::new(),
        }
    }

    /// The shares of the nodes of net `i` against net `j`, made where none
    /// was filed yet.
    fn against(&mut self, layout: &Layout, i: usize, j: usize) -> &mut Vec<f64> {
        self.coupling
            .entry((i, j))
            .or_insert_with(|| vec![0.0; layout.cells[i] + layout.terminals[i]])
    }
}

/// The node among those of net `i` that holds panel `p`, `metres` being
/// the database unit. Both joins locate a panel here, by the centroid the
/// solver derives from its vertices: the stored one can differ from it in
/// the last bit, which on the face between two cells picks the other node.
/// `None` for vertices that make no facet.
fn panel_node(
    panel: &Panel,
    i: usize,
    p: usize,
    metres: f64,
    locate: &Locate<'_>,
) -> Option<Result<usize, Error>> {
    let [x, y, z] = panel.centroid_from_vertices()?;
    Some(locate(i, p, x / metres, y / metres, z))
}

/// Joins the resistive `nets` with the panel charges of `maxwell`: the
/// [network](#network) of the dense solve. With `conduction`, the
/// conductance charges of a complex solve and its `ω`, the substrate
/// conductances are joined beside the capacitances.
fn join<L: Iterator<Item = (usize, usize, f64)>>(
    nets: Vec<Part<'_, L>>,
    panels: &PanelMesh,
    maxwell: &Maxwell,
    conduction: Option<(&Maxwell, f64)>,
    dbu_um: f64,
    locate: &Locate<'_>,
) -> Result<Extraction, Error> {
    if !(dbu_um.is_finite() && dbu_um > 0.0) {
        return Err(Error::InvalidDatabaseUnit(dbu_um));
    }
    check_charges(panels, maxwell)?;
    if let Some((conductance, _)) = conduction {
        check_charges(panels, conductance)?;
    }
    let naming = conductors(&nets, panels)?;
    let diagonal = |matrix: &[Vec<f64>]| {
        naming
            .row_of
            .iter()
            .map(|&r| matrix[r][r])
            .fold(0.0, f64::max)
    };
    let floor = SHARE_FLOOR * diagonal(&maxwell.matrix);
    let layout = Layout::new(&nets);

    // Every panel in turn: the node that holds it. A panel of a floating
    // conductor belongs to no net and files nothing.
    let metres = dbu_um * MICROMETRE;
    let mut node_of = vec![None; panels.panels.len()];
    for (p, panel) in panels.panels.iter().enumerate() {
        let Some(i) = naming.net_of_conductor[panel.conductor] else {
            continue;
        };
        let k = panel_node(panel, i, p, metres, locate).ok_or(Error::SolveMismatch)??;
        node_of[p] = Some((i, k));
    }

    let shares = dense_shares(&layout, &naming, panels, maxwell, &node_of, floor);
    // The rounding of a complex solve is a fraction of the admittance, not
    // of the part of it that is the conductance.
    let conduction = conduction.map(|(conductance, omega)| {
        let floor = (SHARE_FLOOR * diagonal(&conductance.matrix)).max(omega * floor);
        let shares = dense_shares(&layout, &naming, panels, conductance, &node_of, floor);
        (shares, floor)
    });

    finish(layout, nets, shares, floor, conduction)
}

/// Whether `maxwell` is a solve of `panels` with finite charges.
fn check_charges(panels: &PanelMesh, maxwell: &Maxwell) -> Result<(), Error> {
    // Each charge column is indexed by input panel, including the panels
    // of floating conductors omitted from the matrix ports.
    let held = panels
        .conductors
        .iter()
        .enumerate()
        .filter(|(index, _)| !panels.floating.contains(index))
        .map(|(_, id)| id);
    let count = maxwell.conductors.len();
    let finite = |values: &[f64]| values.iter().all(|v| v.is_finite());
    if !maxwell.charges_match_mesh(panels)
        || maxwell.conductors.iter().ne(held)
        || maxwell.matrix.len() != count
        || maxwell
            .matrix
            .iter()
            .any(|row| row.len() != count || !finite(row))
        || maxwell.charges.len() != count
        || maxwell
            .charges
            .iter()
            .any(|column| column.len() != panels.panels.len() || !finite(column))
    {
        return Err(Error::SolveMismatch);
    }
    Ok(())
}

/// The shares of every node from the panel charges of one matrix.
fn dense_shares(
    layout: &Layout,
    naming: &Naming,
    panels: &PanelMesh,
    maxwell: &Maxwell,
    node_of: &[Option<(usize, usize)>],
    floor: f64,
) -> Shares {
    let mut shares = Shares::new(layout);
    for (p, panel) in panels.panels.iter().enumerate() {
        let Some((i, node)) = node_of[p] else {
            continue;
        };
        let k = layout.offsets[i] + node;
        let mut own = 0.0;
        for &r in &naming.row_of {
            own += maxwell.charges[r][p];
        }
        shares.ground[k] += rounded(own, floor);
        for (j, (&c, &r)) in naming.conductor_of.iter().zip(&naming.row_of).enumerate() {
            if c != panel.conductor {
                let to = shares.against(layout, i, j);
                to[node] += rounded(-maxwell.charges[r][p], floor);
            }
        }
    }
    shares
}

/// The panel charges of a windowed solve on their way to the node shares.
/// A panel may take charge from several sections of the excited conductor,
/// and it is their sum that is rounded, as [`join`] rounds it. The sections
/// of a conductor come one after another, so one sum a panel is enough.
struct Filing {
    /// The net whose sections are being summed in `charge`.
    excited: Option<usize>,
    charge: Vec<Option<f64>>,
    /// The panels with a `charge`, in the order they first took one.
    touched: Vec<usize>,
    /// The charge of each panel summed over the nets.
    own: Vec<f64>,
    /// Negative coupling shares, `(i, j, node of i, share)`: whether they
    /// are roundoff is known only with the matrix.
    negative: Vec<(usize, usize, usize, f64)>,
}

impl Filing {
    fn new(panels: usize) -> Self {
        Self {
            excited: None,
            charge: vec![None; panels],
            touched: Vec::new(),
            own: vec![0.0; panels],
            negative: Vec::new(),
        }
    }

    fn add(&mut self, p: usize, charge: f64) {
        let sum = self.charge[p].get_or_insert_with(|| {
            self.touched.push(p);
            0.0
        });
        *sum += charge;
    }

    /// Files the sums of the excited net, keeping the negative shares back.
    fn flush(&mut self, layout: &Layout, node_of: &[Option<(usize, usize)>], shares: &mut Shares) {
        let Some(j) = self.excited else {
            return;
        };
        for p in self.touched.drain(..) {
            let (Some(charge), Some((i, k))) = (self.charge[p].take(), node_of[p]) else {
                continue;
            };
            self.own[p] += charge;
            if i != j {
                let to = shares.against(layout, i, j);
                if charge > 0.0 {
                    self.negative.push((i, j, k, -charge));
                } else {
                    to[k] -= charge;
                }
            }
        }
    }

    /// With the roundoff `floor` known, rounds each panel's shares as
    /// [`join`] does and files what is left. Returns, for each ordered
    /// pair of nets, what the rounding added to its coupling shares.
    fn finish(
        self,
        layout: &Layout,
        node_of: &[Option<(usize, usize)>],
        panel_order: &[usize],
        shares: &mut Shares,
        floor: f64,
    ) -> BTreeMap<(usize, usize), f64> {
        // Several shapes can contribute to the same node, e.g. a via
        // landing. Sum in the solver's order even across those shapes.
        for &p in panel_order {
            if let Some((i, k)) = node_of[p] {
                shares.ground[layout.offsets[i] + k] += rounded(self.own[p], floor);
            }
        }
        let mut added = BTreeMap::new();
        for (i, j, k, share) in self.negative {
            if rounded(share, floor) < 0.0 {
                shares.against(layout, i, j)[k] += share;
            } else {
                *added.entry((i, j)).or_insert(0.0) -= share;
            }
        }
        added
    }
}

/// What both windowed joins find before any window is solved.
struct Prepared<'a> {
    mesh: OrderedMesh<'a>,
    /// The net of each conductor of the mesh, `None` for one no net names.
    net_of_conductor: Vec<Option<usize>>,
    layout: Layout,
    /// The net of every panel of a net, and its node among those of the net.
    node_of: Vec<Option<(usize, usize)>>,
    /// The row of each net in the windowed matrices, which follow the
    /// conductors in byte order, the floating ones left out.
    sorted: Vec<usize>,
}

fn prepare<'a, L>(
    nets: &[Part<'_, L>],
    panels: &'a PanelMesh,
    dbu_um: f64,
    locate: &Locate<'_>,
) -> Result<Prepared<'a>, Error> {
    if !(dbu_um.is_finite() && dbu_um > 0.0) {
        return Err(Error::InvalidDatabaseUnit(dbu_um));
    }
    let mesh = OrderedMesh::new(panels).map_err(|error| match error {
        WindowError::DuplicateConductorId { conductor } => {
            Error::DuplicateConductorId { conductor }
        }
        other => Error::Window(other),
    })?;
    let Naming {
        net_of_conductor,
        conductor_of,
        row_of: _,
    } = conductors(nets, panels)?;
    let layout = Layout::new(nets);

    let metres = dbu_um * MICROMETRE;
    let mut node_of = vec![None; panels.panels.len()];
    for (p, panel) in panels.panels.iter().enumerate() {
        let Some(i) = net_of_conductor[panel.conductor] else {
            continue;
        };
        let k = panel_node(panel, i, p, metres, locate).ok_or(Error::Window(
            WindowError::Solve {
                conductor: None,
                error: SolveError::InvalidPanel { panel: p },
            },
        ))??;
        node_of[p] = Some((i, k));
    }
    let sorted = conductor_of
        .iter()
        .map(|&c| mesh.held[mesh.rank[c]].expect("a net names a held conductor"))
        .collect();
    Ok(Prepared {
        mesh,
        net_of_conductor,
        layout,
        node_of,
        sorted,
    })
}

/// The node shares of one windowed matrix as its windows are solved. The
/// windows come in the canonical order of the solve, so the shares do not
/// depend on the order of the shapes.
struct Stream {
    shares: Shares,
    filing: Filing,
}

impl Stream {
    fn new(layout: &Layout, panels: usize) -> Self {
        Self {
            shares: Shares::new(layout),
            filing: Filing::new(panels),
        }
    }

    /// Takes `charge` of panel `p` with the sections of net `j` excited.
    fn add(&mut self, prepared: &Prepared<'_>, j: usize, p: usize, charge: f64) {
        if self.filing.excited != Some(j) {
            self.filing
                .flush(&prepared.layout, &prepared.node_of, &mut self.shares);
            self.filing.excited = Some(j);
        }
        self.filing.add(p, charge);
    }

    /// The shares once every window is filed, rounded under `floor` and
    /// scaled to `matrix`, the windowed matrix of the same charges.
    fn combined<L>(
        mut self,
        nets: &[Part<'_, L>],
        prepared: &Prepared<'_>,
        matrix: &[Vec<f64>],
        floor: f64,
    ) -> Result<Shares, Error> {
        let Prepared {
            mesh,
            layout,
            node_of,
            sorted,
            ..
        } = prepared;
        self.filing.flush(layout, node_of, &mut self.shares);
        let rounding =
            self.filing
                .finish(layout, node_of, &mesh.panel_order, &mut self.shares, floor);
        combine(
            nets,
            layout,
            &mut self.shares,
            &rounding,
            matrix,
            sorted,
            floor,
        )?;
        Ok(self.shares)
    }
}

/// The largest diagonal entry of `matrix` among the rows `sorted`.
fn largest_diagonal(matrix: &[Vec<f64>], sorted: &[usize]) -> f64 {
    sorted.iter().map(|&s| matrix[s][s]).fold(0.0, f64::max)
}

/// Joins the resistive `nets` with a windowed solve of `panels` in
/// `dielectric`: [Windows](#windows).
fn join_windowed<L: Iterator<Item = (usize, usize, f64)>>(
    nets: Vec<Part<'_, L>>,
    panels: &PanelMesh,
    dielectric: &Dielectric<'_>,
    window: &WindowControl,
    control: &SolveControl,
    dbu_um: f64,
    locate: &Locate<'_>,
) -> Result<WindowedExtraction, Error> {
    let prepared = prepare(&nets, panels, dbu_um, locate)?;
    let mut stream = Stream::new(&prepared.layout, panels.panels.len());
    let solve = solve_retaining(
        &prepared.mesh,
        dielectric,
        window,
        control,
        |excited, p, charge| {
            let (Some(j), Some(_)) = (prepared.net_of_conductor[excited], prepared.node_of[p])
            else {
                return;
            };
            stream.add(&prepared, j, p, charge);
        },
    )
    .map_err(Error::Window)?;
    let floor = SHARE_FLOOR * largest_diagonal(&solve.matrix, &prepared.sorted);
    let shares = stream.combined(&nets, &prepared, &solve.matrix, floor)?;
    let extraction = finish(prepared.layout, nets, shares, floor, None)?;
    Ok(WindowedExtraction { extraction, solve })
}

/// [`join_windowed`] from a complex windowed solve: the capacitances and the
/// substrate conductances are filed, scaled and checked side by side.
#[allow(clippy::too_many_arguments)]
fn join_windowed_admittance<L: Iterator<Item = (usize, usize, f64)>>(
    nets: Vec<Part<'_, L>>,
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    frequency_hz: f64,
    window: &WindowControl,
    control: &SolveControl,
    dbu_um: f64,
    locate: &Locate<'_>,
) -> Result<WindowedAdmittanceExtraction, Error> {
    let prepared = prepare(&nets, panels, dbu_um, locate)?;
    let omega = 2.0 * std::f64::consts::PI * frequency_hz;
    let mut capacitance = Stream::new(&prepared.layout, panels.panels.len());
    let mut conductance = Stream::new(&prepared.layout, panels.panels.len());
    let solve = admittance_retaining(
        &prepared.mesh,
        medium,
        frequency_hz,
        window,
        control,
        |excited, p, charge| {
            let (Some(j), Some(_)) = (prepared.net_of_conductor[excited], prepared.node_of[p])
            else {
                return;
            };
            capacitance.add(&prepared, j, p, charge.re);
            conductance.add(&prepared, j, p, -omega * charge.im);
        },
    )
    .map_err(Error::Window)?;
    let y = &solve.admittance;
    let floor = SHARE_FLOOR * largest_diagonal(&y.capacitance, &prepared.sorted);
    // As the dense join: the rounding of a complex solve is a fraction of
    // the admittance, not of the part of it that is the conductance.
    let conductance_floor =
        (SHARE_FLOOR * largest_diagonal(&y.conductance, &prepared.sorted)).max(omega * floor);
    let shares = capacitance.combined(&nets, &prepared, &y.capacitance, floor)?;
    let conduction = conductance
        .combined(&nets, &prepared, &y.conductance, conductance_floor)
        .map_err(|error| match error {
            Error::InconsistentCoupling {
                net,
                other,
                value,
                coupling,
            } => Error::InconsistentConductanceCoupling {
                net,
                other,
                value,
                coupling,
            },
            error => error,
        })?;
    let extraction = finish(
        prepared.layout,
        nets,
        shares,
        floor,
        Some((conduction, conductance_floor)),
    )?;
    Ok(WindowedAdmittanceExtraction { extraction, solve })
}

/// Scales the shares the nodes of each pair of nets file against the other
/// to the coupling of the windowed matrix, (3), and moves what the scaling
/// took from the ground share of the same nodes. The factor is that of the
/// shares before `rounding`, so it is one where both pairs' estimates come
/// from the same complete window, and the network is then the dense one.
fn combine<L>(
    nets: &[Part<'_, L>],
    layout: &Layout,
    shares: &mut Shares,
    rounding: &BTreeMap<(usize, usize), f64>,
    matrix: &[Vec<f64>],
    sorted: &[usize],
    floor: f64,
) -> Result<(), Error> {
    let pairs: Vec<(usize, usize)> = shares
        .coupling
        .keys()
        .copied()
        .filter(|&(i, j)| i < j)
        .collect();
    for (i, j) in pairs {
        let total = |i: usize, j: usize| {
            shares
                .coupling
                .get(&(i, j))
                .map(|to| to.iter().sum::<f64>() - rounding.get(&(i, j)).unwrap_or(&0.0))
        };
        let (Some(from_i), Some(from_j)) = (total(i, j), total(j, i)) else {
            continue;
        };
        let coupling = -matrix[sorted[i]][sorted[j]];
        if from_i <= 0.0 || from_j <= 0.0 {
            // No node of one net carries the coupling. With none to carry
            // the pair is roundoff; with some, the estimates disagree.
            if coupling > floor {
                let (net, other, value) = if from_i <= 0.0 {
                    (i, j, from_i)
                } else {
                    (j, i, from_j)
                };
                return Err(Error::InconsistentCoupling {
                    net,
                    other: nets[other].conductor.to_owned(),
                    value,
                    coupling,
                });
            }
            continue;
        }
        if coupling <= 0.0 {
            continue;
        }
        scale(layout, shares, i, j, coupling / from_i);
        scale(layout, shares, j, i, coupling / from_j);
    }
    Ok(())
}

/// Multiplies the shares of the nodes of net `i` against net `j` by
/// `factor`, and adds to the ground share of each what its share lost.
fn scale(layout: &Layout, shares: &mut Shares, i: usize, j: usize, factor: f64) {
    let Some(to) = shares.coupling.get_mut(&(i, j)) else {
        return;
    };
    for (k, share) in to.iter_mut().enumerate() {
        let scaled = *share * factor;
        shares.ground[layout.offsets[i] + k] += *share - scaled;
        *share = scaled;
    }
}

/// Checks the shares of every node and joins them with the resistive nets
/// into the network: the capacitances of `shares` and, with `conduction`,
/// the substrate conductances of its shares, each under its own floor. The
/// links of every net are read here, once, as its conductances are
/// emitted.
fn finish<L: Iterator<Item = (usize, usize, f64)>>(
    layout: Layout,
    nets: Vec<Part<'_, L>>,
    mut shares: Shares,
    floor: f64,
    mut conduction: Option<(Shares, f64)>,
) -> Result<Extraction, Error> {
    let Layout {
        cells,
        terminals,
        offsets,
        nodes,
    } = layout;
    let names: Vec<&str> = nets.iter().map(|net| net.conductor).collect();

    // Check both directions before using either one as the weights in (2).
    check_all(&mut shares, &offsets, &nodes, &names, floor)?;
    if let Some((conductance, floor)) = &mut conduction {
        check_all(conductance, &offsets, &nodes, &names, *floor).map_err(|error| match error {
            Error::NegativeShare {
                node,
                other,
                value,
                tolerance,
            } => Error::NegativeConductanceShare {
                node,
                other,
                value,
                tolerance,
            },
            error => error,
        })?;
    }

    let mut elements = Vec::new();
    for (n, net) in nets.into_iter().enumerate() {
        for (a, b, g) in net.links {
            if g > 0.0 {
                let a = &nodes[offsets[n] + a].name;
                let b = &nodes[offsets[n] + b].name;
                elements.push(Element::conductance(a, Some(b), g));
            }
        }
    }
    branches(
        &shares,
        &offsets,
        &nodes,
        Element::capacitance,
        &mut elements,
    );
    if let Some((conductance, _)) = &conduction {
        branches(
            conductance,
            &offsets,
            &nodes,
            Element::conductance,
            &mut elements,
        );
    }
    let network = Network::new(nodes, elements).map_err(Error::Network)?;
    Ok(Extraction {
        network,
        nets: offsets
            .windows(2)
            .enumerate()
            .map(|(n, pair)| NetNodes {
                terminals: (0..terminals[n]).map(|t| pair[0] + cells[n] + t).collect(),
                cells: (pair[0]..pair[0] + cells[n]).collect(),
            })
            .collect(),
    })
}

/// Each node needs a non-negative share to ground and to each other net.
fn check_all(
    shares: &mut Shares,
    offsets: &[usize],
    nodes: &[Node],
    names: &[&str],
    floor: f64,
) -> Result<(), Error> {
    check_shares(&mut shares.ground, nodes, None, floor)?;
    for (&(i, j), to) in &mut shares.coupling {
        let from = &nodes[offsets[i]..offsets[i + 1]];
        check_shares(to, from, Some(names[j]), floor)?;
    }
    Ok(())
}

/// The shunt and coupling branches of `shares`, made by `element`.
fn branches(
    shares: &Shares,
    offsets: &[usize],
    nodes: &[Node],
    element: fn(&str, Option<&str>, f64) -> Element,
    elements: &mut Vec<Element>,
) {
    for (k, &value) in shares.ground.iter().enumerate() {
        if value > 0.0 {
            elements.push(element(&nodes[k].name, None, value));
        }
    }
    // Use both rounded totals in (2) so exchanging the nets gives the
    // same branches even when they lost different amounts to roundoff.
    for (&(i, j), to_ij) in &shares.coupling {
        if i > j {
            continue;
        }
        // The shares of `j` against `i` are missing only where no window
        // held the two together or where net `j` carries none of this
        // coupling: there is then no node of `j` to put a branch on.
        let Some(to_ji) = shares.coupling.get(&(j, i)) else {
            continue;
        };
        let from_i: f64 = to_ij.iter().sum();
        let from_j: f64 = to_ji.iter().sum();
        if from_i <= 0.0 || from_j <= 0.0 {
            continue;
        }
        let total = from_i.midpoint(from_j);
        for (k, &share_k) in to_ij.iter().enumerate() {
            for (m, &share_m) in to_ji.iter().enumerate() {
                // Divide the larger share first. Its ratio to the mean is
                // bounded by two, with the same evaluation in either net order.
                let (larger, smaller) = if share_k >= share_m {
                    (share_k, share_m)
                } else {
                    (share_m, share_k)
                };
                let value = (larger / total) * smaller;
                if value > 0.0 {
                    let k = offsets[i] + k;
                    let m = offsets[j] + m;
                    elements.push(element(&nodes[k].name, Some(&nodes[m].name), value));
                }
            }
        }
    }
}

/// Drop only roundoff, keeping larger negative panel shares in the sum.
fn rounded(value: f64, floor: f64) -> f64 {
    if value < 0.0 && value >= -floor {
        0.0
    } else {
        value
    }
}

/// Each node needs a non-negative sum to ground and to each other net.
fn check_shares(
    shares: &mut [f64],
    nodes: &[Node],
    other: Option<&str>,
    floor: f64,
) -> Result<(), Error> {
    for (share, node) in shares.iter_mut().zip(nodes) {
        *share = rounded(*share, floor);
        if *share < 0.0 {
            return Err(Error::NegativeShare {
                node: node.name.clone(),
                other: other.map(str::to_owned),
                value: *share,
                tolerance: floor,
            });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const NO_TERMINALS: &[String] = &[];

    /// The names of the `count` unknown cells of net `name`.
    fn cells(name: &str, count: usize) -> Vec<String> {
        (0..count).map(|k| format!("{name}:{k}")).collect()
    }

    /// A net without links, as the nets of [`filed`] are.
    type Unlinked = std::iter::Empty<(usize, usize, f64)>;

    /// Two nets, `a` of two cells and `b` of one, with the shares their
    /// nodes filed: `a` gives 2 and 4 F against `b`, `b` gives `v` F
    /// against `a`.
    fn filed(against_a: f64) -> (Vec<Part<'static, Unlinked>>, Layout, Shares) {
        let nets = vec![
            Part {
                conductor: "a",
                cells: cells("a", 2),
                terminals: NO_TERMINALS,
                links: std::iter::empty(),
            },
            Part {
                conductor: "b",
                cells: cells("b", 1),
                terminals: NO_TERMINALS,
                links: std::iter::empty(),
            },
        ];
        let layout = Layout::new(&nets);
        let mut shares = Shares::new(&layout);
        shares.ground = vec![10.0, 12.0, 5.0];
        shares.coupling = BTreeMap::from([((0, 1), vec![2.0, 4.0]), ((1, 0), vec![against_a])]);
        (nets, layout, shares)
    }

    /// A windowed solve of `a` and `b` whose matrix couples them by
    /// `coupling` farads.
    fn windowed(coupling: f64) -> (Windowed, Vec<usize>) {
        (
            Windowed {
                conductors: vec!["a".into(), "b".into()],
                matrix: vec![vec![1.0, -coupling], vec![-coupling, 1.0]],
                control: WindowControl {
                    halo_um: 1.0,
                    section_um: 1.0,
                    threads: 1,
                },
                windows: 2,
                largest_window: 2,
                complete: false,
                dropped: Vec::new(),
                asymmetry: None,
                cut_floating: Vec::new(),
            },
            vec![0, 1],
        )
    }

    #[test]
    fn shares_are_scaled_to_the_mean_coupling_and_the_ground_follows() {
        // 6 F from the windows of `a`, 3 F from those of `b`: the mean.
        let (nets, layout, mut shares) = filed(3.0);
        let (solve, sorted) = windowed(4.5);
        combine(
            &nets,
            &layout,
            &mut shares,
            &BTreeMap::new(),
            &solve.matrix,
            &sorted,
            1e-12,
        )
        .unwrap();
        assert_eq!(shares.coupling[&(0, 1)], [1.5, 3.0]);
        assert_eq!(shares.coupling[&(1, 0)], [4.5]);
        // Each node keeps the charge of its panels with their own net at
        // one volt: its ground share gives up what its share gained.
        assert_eq!(shares.ground, [10.5, 13.0, 3.5]);
        // Summed over the nodes of a net, ground and couplings are the
        // charge of its panels with their own net at one volt.
        assert_eq!(
            shares.ground[0] + shares.ground[1] + 4.5,
            10.0 + 12.0 + 2.0 + 4.0
        );
        assert_eq!(shares.ground[2] + 4.5, 5.0 + 3.0);
    }

    #[test]
    fn a_coupling_one_net_does_not_carry_is_an_error_only_if_the_matrix_has_it() {
        let (nets, layout, mut shares) = filed(3.0);
        shares.coupling.insert((0, 1), vec![-1.0, 0.5]);
        // The nodes of `a` carry −0.5 F: roundoff to a matrix of none.
        let (solve, sorted) = windowed(0.0);
        combine(
            &nets,
            &layout,
            &mut shares,
            &BTreeMap::new(),
            &solve.matrix,
            &sorted,
            1.0,
        )
        .unwrap();
        assert_eq!(shares.coupling[&(0, 1)], [-1.0, 0.5]);
        // Not to a matrix that couples the two.
        let (solve, sorted) = windowed(1.0);
        assert_eq!(
            combine(
                &nets,
                &layout,
                &mut shares,
                &BTreeMap::new(),
                &solve.matrix,
                &sorted,
                1e-12
            )
            .unwrap_err(),
            Error::InconsistentCoupling {
                net: 0,
                other: "b".into(),
                value: -0.5,
                coupling: 1.0,
            }
        );
        // The other way round names the other net.
        let (_, layout, mut shares) = filed(-1.0);
        assert!(matches!(
            combine(&nets, &layout, &mut shares, &BTreeMap::new(), &solve.matrix, &sorted, 1e-12).unwrap_err(),
            Error::InconsistentCoupling {
                net: 1,
                other,
                value: -1.0,
                coupling: 1.0,
            } if other == "a"
        ));
        // A pair the matrix does not couple, roundoff or not, is left alone.
        let (_, layout, mut shares) = filed(0.0);
        let (solve, sorted) = windowed(0.0);
        combine(
            &nets,
            &layout,
            &mut shares,
            &BTreeMap::new(),
            &solve.matrix,
            &sorted,
            0.0,
        )
        .unwrap();
        assert_eq!(shares.coupling[&(0, 1)], [2.0, 4.0]);
        assert_eq!(shares.ground, [10.0, 12.0, 5.0]);
    }

    #[test]
    fn the_links_of_each_net_are_read_once_as_its_conductances_are_emitted() {
        // Net `a` joins its two cells and its last cell to its terminal; a
        // link of no conductance is left out. Net `b` joins its two
        // terminals directly, among the nodes that follow those of `a`.
        let a_terminals = vec!["a_t".to_owned()];
        let b_terminals = ["b_s", "b_t"].map(String::from);
        let nets = vec![
            Part {
                conductor: "a",
                cells: cells("a", 2),
                terminals: &a_terminals,
                links: vec![(0, 1, 2.0), (1, 2, 3.0), (0, 2, 0.0)].into_iter(),
            },
            Part {
                conductor: "b",
                cells: cells("b", 1),
                terminals: &b_terminals,
                links: vec![(1, 2, 5.0)].into_iter(),
            },
        ];
        let layout = Layout::new(&nets);
        let shares = Shares::new(&layout);
        let found = finish(layout, nets, shares, 0.0, None).unwrap();
        assert_eq!(
            found.nets,
            [
                NetNodes {
                    terminals: vec![2],
                    cells: vec![0, 1],
                },
                NetNodes {
                    terminals: vec![4, 5],
                    cells: vec![3],
                },
            ]
        );
        // No share was filed, so every element is a conductance.
        assert_eq!(
            found.network.elements(),
            [
                Element::conductance("a:0", Some("a:1"), 2.0),
                Element::conductance("a:1", Some("a_t"), 3.0),
                Element::conductance("b_s", Some("b_t"), 5.0),
            ]
        );
    }
}
