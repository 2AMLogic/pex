//! Distributed RC network of nets. [`extract`] joins the single-layer
//! resistance mesh of each net, and [`extract_multilayer`] the stitched
//! meshes of nets that cross layers through vias, with the panel charges of
//! one capacitance solve of the same shapes, into one [`Network`] that a
//! caller reduces with [`Network::reduce`].
//!
//! # Input
//!
//! A [`Net`] is one conductor twice: the [`Extraction`](crate::resistance::Extraction) of its
//! sheet, whose mesh is kept, and the ID of its shapes among the conductors
//! of the [`PanelMesh`]. The [`Maxwell`] result is a solve of that mesh, in
//! any dielectric: what is used is the charge of every panel, which
//! [`capacitance::solve`](crate::capacitance::solve) and
//! [`solve_stratified`](crate::capacitance::solve_stratified) return. A
//! conductor of the solve that no net names is held quiet: with it at zero
//! volts, a net charges its self-capacitance, the diagonal entry of the
//! matrix.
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
//! centroid of the panel. For a panel of net `i`,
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
//! of `j` in proportion to their coupling back to `i`. Let `K_m` be the
//! sum of `c_p'i` over the panels `p'` of node `m` of `j`, and `K_j` the
//! sum of `K_m` over the nodes of `j`. The branch from `k` to `m` is
//!
//! ```text
//!   C_km = ( Σ_p∈k c_pj ) K_m / K_j                                  (2)
//! ```
//!
//! so the branches between the two nets sum to the coupling of the panels
//! of `i`, minus the entry of the Maxwell matrix in row `i`, column `j`.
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
//! # Errors
//!
//! Nothing is built on a fault: a `dbu_um` that is not finite and
//! positive; a [`Maxwell`] that is not a solve of the [`PanelMesh`]; a net
//! that names no conductor of the mesh, or the conductor of another net; a
//! panel off the sheet of its net; a layer the stackup does not hold or a
//! panel on two layers, in [`extract_multilayer`]; a negative node sum; and a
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
//! ```

use std::collections::BTreeMap;

use crate::capacitance::{Maxwell, Panel, PanelMesh};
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

/// Why no [`Network`] was built.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `dbu_um` is not finite and strictly positive.
    InvalidDatabaseUnit(f64),
    /// `maxwell` is not a solve of the panel mesh: its conductors differ,
    /// a matrix row or a charge column has another length, or an entry is
    /// not finite.
    SolveMismatch,
    /// Net `0` names the conductor `1`, which is no conductor of the panel
    /// mesh.
    UnknownConductor { net: usize, conductor: String },
    /// Net `net` names the conductor of net `first`.
    RepeatedConductor { net: usize, first: usize },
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
    /// to conductor `other`, below zero by more than `tolerance` farads.
    /// Refine the panels or grade them towards the edges.
    NegativeShare {
        node: String,
        other: Option<String>,
        value: f64,
        tolerance: f64,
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
            Self::RepeatedConductor { net, first } => {
                write!(f, "net {net} names the conductor of net {first}")
            }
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
    let locators: Vec<_> = nets.iter().map(|net| net.sheet.locator()).collect();
    let parts = nets
        .iter()
        .map(|net| Part {
            conductor: net.conductor,
            cells: (0..net.sheet.unknowns())
                .map(|k| format!("{}:{k}", net.conductor))
                .collect(),
            terminals: &net.sheet.terminals,
            links: net.sheet.links().collect(),
        })
        .collect();
    join(
        parts,
        panels,
        maxwell,
        dbu_um,
        |n, p, _, x, y| match locators[n].locate(x, y) {
            Some(Location::Unknown(k)) => Ok(k),
            Some(Location::Terminal(t)) => Ok(nets[n].sheet.unknowns() + t),
            None => Err(Error::PanelOffSheet { panel: p }),
        },
    )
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
    // The layer entries of each net, each with its height range in metres.
    let mut entries: Vec<Vec<(LayerLocator<'_>, [f64; 2])>> = Vec::with_capacity(nets.len());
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
            links: net.extraction.links().to_vec(),
        })
        .collect();
    join(parts, panels, maxwell, dbu_um, |n, p, panel, x, y| {
        let z = panel.centroid[2];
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
    })
}

/// The resistive part of one net. Its nodes are numbered from zero: the
/// unknowns `cells`, by name, then the `terminals`.
struct Part<'a> {
    conductor: &'a str,
    cells: Vec<String>,
    terminals: &'a [String],
    links: Vec<(usize, usize, f64)>,
}

/// Joins the resistive `nets` with the panel charges. `locate` gives the
/// node of net `n` that holds panel `p`, whose centroid is at `(x, y)` in
/// coordinate units.
fn join(
    nets: Vec<Part<'_>>,
    panels: &PanelMesh,
    maxwell: &Maxwell,
    dbu_um: f64,
    locate: impl Fn(usize, usize, &Panel, f64, f64) -> Result<usize, Error>,
) -> Result<Extraction, Error> {
    if !(dbu_um.is_finite() && dbu_um > 0.0) {
        return Err(Error::InvalidDatabaseUnit(dbu_um));
    }
    let conductors = panels.conductors.len();
    let finite = |values: &[f64]| values.iter().all(|v| v.is_finite());
    if maxwell.conductors != panels.conductors
        || maxwell.matrix.len() != conductors
        || maxwell
            .matrix
            .iter()
            .any(|row| row.len() != conductors || !finite(row))
        || maxwell.charges.len() != conductors
        || maxwell
            .charges
            .iter()
            .any(|column| column.len() != panels.panels.len() || !finite(column))
    {
        return Err(Error::SolveMismatch);
    }
    // Nets and conductors of the panel mesh are numbered independently:
    // `net_of_conductor` maps a conductor to its net, `conductor_of` a net
    // to its conductor, and every other index below is that of a net.
    let mut net_of_conductor = vec![None; conductors];
    let mut conductor_of = Vec::with_capacity(nets.len());
    for (n, net) in nets.iter().enumerate() {
        let Some(c) = panels.conductors.iter().position(|id| id == net.conductor) else {
            return Err(Error::UnknownConductor {
                net: n,
                conductor: net.conductor.to_owned(),
            });
        };
        if let Some(first) = net_of_conductor[c] {
            return Err(Error::RepeatedConductor { net: n, first });
        }
        net_of_conductor[c] = Some(n);
        conductor_of.push(c);
    }
    let floor = SHARE_FLOOR
        * conductor_of
            .iter()
            .map(|&c| maxwell.matrix[c][c])
            .fold(0.0, f64::max);

    // Node `offsets[n]` is the first cell of net `n`; its terminals follow.
    let cells: Vec<usize> = nets.iter().map(|net| net.cells.len()).collect();
    let terminals: Vec<usize> = nets.iter().map(|net| net.terminals.len()).collect();
    let mut offsets = vec![0];
    for n in 0..nets.len() {
        offsets.push(offsets[n] + cells[n] + terminals[n]);
    }
    let mut nodes = Vec::with_capacity(*offsets.last().unwrap());
    for net in &nets {
        nodes.extend(net.cells.iter().map(Node::new));
        nodes.extend(net.terminals.iter().map(Node::kept));
    }

    // Every panel in turn: the node that holds it, then its shares.
    let metres = dbu_um * MICROMETRE;
    let mut ground = vec![0.0; nodes.len()];
    // `coupling[(i, j)][k]`: the capacitance of node `k` of net `i` to net
    // `j`, summed over the panels at the node.
    let mut coupling: BTreeMap<(usize, usize), Vec<f64>> = BTreeMap::new();
    for (p, panel) in panels.panels.iter().enumerate() {
        let i = net_of_conductor[panel.conductor];
        let Some(i) = i else {
            continue;
        };
        let [x, y, _] = panel.centroid;
        let k = offsets[i] + locate(i, p, panel, x / metres, y / metres)?;
        let mut own = 0.0;
        for &c in &conductor_of {
            own += maxwell.charges[c][p];
        }
        ground[k] += rounded(own, floor);
        for (j, &c) in conductor_of.iter().enumerate() {
            if c != panel.conductor {
                let to = coupling
                    .entry((i, j))
                    .or_insert_with(|| vec![0.0; cells[i] + terminals[i]]);
                to[k - offsets[i]] += rounded(-maxwell.charges[c][p], floor);
            }
        }
    }

    // Check both directions before using either one as the weights in (2).
    check_shares(&mut ground, &nodes, None, floor)?;
    for (&(i, j), shares) in &mut coupling {
        let from = &nodes[offsets[i]..offsets[i + 1]];
        check_shares(shares, from, Some(nets[j].conductor), floor)?;
    }

    let mut elements = Vec::new();
    for (n, net) in nets.iter().enumerate() {
        for &(a, b, g) in &net.links {
            if g > 0.0 {
                let a = &nodes[offsets[n] + a].name;
                let b = &nodes[offsets[n] + b].name;
                elements.push(Element::conductance(a, Some(b), g));
            }
        }
    }
    for (k, &c) in ground.iter().enumerate() {
        if c > 0.0 {
            elements.push(Element::capacitance(&nodes[k].name, None, c));
        }
    }
    // Between nets `i` and `j`, the branch from `k` to `m` is (2): the
    // coupling at `k` times the part of it that `m` carries.
    for (&(i, j), to_ij) in &coupling {
        if i > j {
            continue;
        }
        // Every panel of a net files a share, zero or not, against every
        // other net, so `(j, i)` and a positive total are missing only when
        // net `j` carries none of this coupling: there is then no node of
        // `j` to put a branch on.
        let Some(to_ji) = coupling.get(&(j, i)) else {
            continue;
        };
        let total: f64 = to_ji.iter().sum();
        if total <= 0.0 {
            continue;
        }
        for (k, &c_k) in to_ij.iter().enumerate() {
            for (m, &c_m) in to_ji.iter().enumerate() {
                let value = c_k * c_m / total;
                if value > 0.0 {
                    let k = offsets[i] + k;
                    let m = offsets[j] + m;
                    elements.push(Element::capacitance(
                        &nodes[k].name,
                        Some(&nodes[m].name),
                        value,
                    ));
                }
            }
        }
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
