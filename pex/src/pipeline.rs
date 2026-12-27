//! A layout to a reduced RC network, its SPEF file, its SPICE subcircuit
//! and a JSON summary. [`extract`] resolves the [`Layout`] against the
//! [`Stackup`], cuts every region of every net into panels and solves them
//! once, densely, extracts the stitched resistance mesh of each net, joins
//! the two into one [`Network`] as [`rc::extract_multilayer`] does and
//! reduces it by a time-constant threshold; an [`Extraction`] holds the
//! reduced network, the [`spef::Design`] of its nets and the [`Summary`],
//! and writes each file.
//!
//! # Extraction
//!
//! The shapes of the whole layout, every net's, are meshed with
//! [`Nets::geometry`] in the `surface` convention and under the panel
//! [`MeshControl`](capacitance::MeshControl) of [`Options`], and solved in
//! the [`Dielectric`], a homogeneous [`Medium`] or the [`StratifiedMedium`]
//! of the stackup's slabs. A conductor of the solve that no net names is
//! held at zero volts, as [`rc`](crate::rc) says.
//!
//! Each net with two pins or more has its sheets from [`Nets::conductors`],
//! etched, and its cuts, and [`resistance::extract_multilayer_mesh`] keeps
//! the mesh of each; the sheets and the charges are joined into one
//! network, whose unknowns are named `<net>:<layer>:<k>` and whose kept
//! nodes are the pins, under their names. The network is reduced at
//! `threshold_s`: zero keeps every node, and the pins stay whatever the
//! threshold. The SPEF file lists one `*D_NET` per net, its connections
//! one per pin in the order of the net's pins, a `*P` record for a port and
//! an `*I` record for a pin of an instance; the SPICE subcircuit has the
//! pins as its ports. Each file is written by its writer and refuses what
//! the writer refuses.
//!
//! # Nets with fewer than two pins
//!
//! Resistance extraction needs two terminals, so a net with no pin or one
//! has no network: it is left out of every file and named in a
//! [`Summary::warnings`] entry instead. Its metal stays in the capacitance
//! solve, where it is held at zero volts, so its capacitance is counted as
//! its neighbours' capacitance to ground and its own pin has none: a net
//! that matters is to have its pins. The pins of a layout are unique, so
//! the nets in the files and the nets in the warnings are the nets of the
//! layout without rest.
//!
//! # Names
//!
//! A pin is a node under its
//! [`node_name`](crate::layout::Pin::node_name), and no two pins share
//! one, which [`Layout::resolve`] checks. A node named like an unknown of
//! a net, `<net>:<layer>:<k>` with a net of the layout, a conductor layer
//! of the stackup and a number, would be that node too, so it is
//! [`Error::PinNamesACell`] before anything is meshed. The SPICE node
//! names are the writer's rule of the pin names and are checked there.
//!
//! # Etch bias
//!
//! The panel mesh is that of the shapes as [`capacitance::mesh`] etches
//! them, so the sheets are [`Nets::conductors`] etched: under a bias both
//! engines see the same metal, and under none the sheets are as drawn.
//!
//! # Dense limit
//!
//! One solve takes up to 8192 panels. A mesh above it is
//! [`Error::TooManyPanels`], with the count and the limit, and nothing is
//! extracted: coarsen the panels. A windowed solve is not taken here.
//!
//! # Summary
//!
//! [`Extraction::json`] writes the summary as one JSON object: the design,
//! the panel count, the net and port counts, one object per net with its
//! pins, its node count, its capacitance to ground
//! (`ground_capacitance_f`), its capacitance to each other net
//! (`coupling_capacitance_f`, by net name) and the resistance in ohms
//! between each pair of its pins (`resistance_ohm`), what the reduction
//! did, and the warnings. The members are in a fixed order and the
//! couplings by net name, so that the same layout gives the same bytes
//! whatever the order of its shapes, cuts and pins.
//!
//! # Errors
//!
//! An [`Error`] names the stage that failed and what it reported: the
//! resolution of the layout, a pin named like an unknown, the panel mesh,
//! the dense limit, the solve, the resistance of a net, the join or the
//! reduction. Nothing is built on a fault.
//!
//! # Example
//!
//! Two wires on `M1`, each with a port at either end, in a dielectric of
//! 3.9 over a ground plane:
//!
//! ```
//! use pex::capacitance::{Boundary, Medium};
//! use pex::layout::{Direction, Layout, Pin, PinKind, Shape};
//! use pex::pipeline::{extract, Dielectric, Options};
//! use pex::resistance::Point;
//! use pex::stackup::{ConductorLayer, Stackup};
//!
//! let conductor = |name: &str, gds_layer: u32, sheet: f64| ConductorLayer {
//!     name: name.into(),
//!     gds_layer,
//!     gds_datatype: 20,
//!     z_bottom_um: 0.5,
//!     thickness_um: 0.3,
//!     sheet_resistance_ohm_per_sq: sheet,
//!     etch_bias_um: 0.0,
//! };
//! let stackup = Stackup {
//!     dielectrics: vec![],
//!     conductors: vec![conductor("M1", 68, 0.1)],
//!     vias: vec![],
//! };
//! let rect = |x0, y0, x1, y1| {
//!     vec![
//!         Point::new(x0, y0),
//!         Point::new(x1, y0),
//!         Point::new(x1, y1),
//!         Point::new(x0, y1),
//!     ]
//! };
//! let port = |name: &str, x: i64, y: i64| Pin {
//!     name: name.into(),
//!     kind: PinKind::Port,
//!     direction: Direction::InOut,
//!     layer: "M1".into(),
//!     min: Point::new(x, y),
//!     max: Point::new(x + 1000, y + 1000),
//! };
//! let layout = Layout {
//!     dbu_um: 0.001,
//!     shapes: vec![
//!         Shape { layer: "M1".into(), net: Some("a".into()), outline: rect(0, 0, 10_000, 2000), holes: vec![] },
//!         Shape { layer: "M1".into(), net: Some("b".into()), outline: rect(0, 4000, 10_000, 6000), holes: vec![] },
//!     ],
//!     cuts: vec![],
//!     pins: vec![
//!         port("a0", 0, 500),
//!         port("a1", 9000, 500),
//!         port("b0", 0, 4500),
//!         port("b1", 9000, 4500),
//!     ],
//! };
//! let medium = Medium {
//!     epsilon_r: 3.9,
//!     boundary: Boundary::GroundPlane { z_um: 0.0 },
//! };
//! let mut options = Options::default();
//! options.panels.max_edge_um = 1.0;
//! options.sheets.max_cell = 1000.0;
//! let extraction = extract(&layout, &stackup, &Dielectric::Homogeneous(medium), &options).unwrap();
//!
//! assert_eq!(extraction.summary.nets.len(), 2);
//! assert_eq!(extraction.summary.port_count, 4);
//! assert!(extraction.summary.warnings.is_empty());
//! // The wires couple: each net has a capacitance to the other.
//! assert!(extraction.summary.nets[0].coupling_capacitance_f["b"] > 0.0);
//! // One block per net, a connection per pin, and the pins as ports.
//! let spef = extraction.spef().unwrap();
//! assert_eq!(spef.lines().filter(|line| line.starts_with("*D_NET ")).count(), 2);
//! let spice = extraction.spice("wires").unwrap();
//! assert!(spice.contains(".subckt wires a0 a1 b0 b1\n"), "{spice}");
//! // The summary names the nets and their pins.
//! let json = extraction.json().unwrap();
//! assert!(json.contains(r#""schema": "pex-layout-extraction""#), "{json}");
//! ```

use std::collections::{BTreeMap, HashSet};
use std::fmt;

use serde::Serialize;

use crate::capacitance::{self, Maxwell, Medium, SolveError, StratifiedMedium, SurfaceConvention};
use crate::layout::{self, Layout, Net, NetPin, Nets, PinKind};
use crate::rc;
use crate::reduce::{self, Kind, Network};
use crate::resistance::{self, Conductor, MeshControl, MultilayerExtraction, Solver};
use crate::spef;
use crate::spice;
use crate::stackup::Stackup;

/// What [`extract`] is given beyond the layout, the stackup and the
/// dielectric: the settings of every stage.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// The name of the design, the `*DESIGN` of the SPEF file.
    pub design: String,
    /// How the surfaces of a shape are placed in height.
    pub surface: SurfaceConvention,
    /// The panel mesh of the capacitance solve.
    pub panels: capacitance::MeshControl,
    /// The mesh of every sheet of the resistance extraction.
    pub sheets: MeshControl,
    /// The solver of every resistance extraction.
    pub solver: Solver,
    /// The settings of the capacitance solve.
    pub solve: capacitance::SolveControl,
    /// The time-constant threshold of the reduction, in seconds: zero
    /// keeps every node.
    pub threshold_s: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            design: String::from("top"),
            surface: SurfaceConvention::FiniteThickness,
            panels: capacitance::MeshControl::default(),
            sheets: MeshControl::default(),
            solver: Solver::default(),
            solve: capacitance::SolveControl::default(),
            threshold_s: 0.0,
        }
    }
}

/// The dielectric of the capacitance solve: one [`Medium`] everywhere, or
/// the dielectric slabs of the stackup resolved into a
/// [`StratifiedMedium`].
#[derive(Debug, Clone)]
pub enum Dielectric {
    /// A homogeneous dielectric and its boundary.
    Homogeneous(Medium),
    /// Planar dielectric slabs, lossless as the solve is.
    Stratified(StratifiedMedium),
}

/// What [`extract`] returns: the reduced network, the nets and connections
/// the SPEF writer takes, and the summary.
#[derive(Debug, Clone, PartialEq)]
pub struct Extraction {
    /// The network of every net with two pins or more, reduced.
    pub network: Network,
    /// The design the SPEF file names: its nets, their nodes and pins.
    pub design: spef::Design,
    /// The counts, capacitances, resistances and warnings of the layout.
    pub summary: Summary,
}

impl Extraction {
    /// The [SPEF file](crate::spef) of the design, by [`spef::write`].
    ///
    /// # Errors
    ///
    /// A [`spef::Error`] for the first fault of the design, as
    /// [`spef::write`] names it.
    pub fn spef(&self) -> Result<String, spef::Error> {
        spef::write(&self.network, &self.design)
    }

    /// The [SPICE subcircuit](crate::spice#rc-networks) `name` of the
    /// network, its pins as ports, by [`spice::write_network_subckt`].
    ///
    /// # Errors
    ///
    /// A [`spice::Error`] for a name that cannot be written or two nodes
    /// that map to one SPICE node.
    pub fn spice(&self, name: &str) -> Result<String, spice::Error> {
        spice::write_network_subckt(&self.network, name)
    }

    /// The [summary](#summary) as JSON, one member per line, ending in one
    /// newline.
    ///
    /// # Errors
    ///
    /// A [`serde_json::Error`], which no summary of finite values gives.
    pub fn json(&self) -> Result<String, serde_json::Error> {
        let summary = &self.summary;
        let report = Report {
            schema: "pex-layout-extraction",
            schema_version: 1,
            pex_version: env!("CARGO_PKG_VERSION"),
            design: &self.design.name,
            dbu_um: summary.dbu_um,
            panels: summary.panels,
            net_count: summary.net_count,
            port_count: summary.port_count,
            nets: &summary.nets,
            reduction: Reduction {
                threshold_s: summary.reduction.threshold_s,
                nodes_before: summary.reduction.nodes_before,
                nodes_after: summary.reduction.nodes_after,
                elements_before: summary.reduction.elements_before,
                elements_after: summary.reduction.elements_after,
            },
            warnings: summary
                .warnings
                .iter()
                .map(|warning| WarningJson {
                    code: warning.code,
                    net: &warning.net,
                    pins: warning.pins,
                    message: warning.to_string(),
                })
                .collect(),
        };
        let mut text = serde_json::to_string_pretty(&report)?;
        text.push('\n');
        Ok(text)
    }
}

/// The counts, the capacitances, the resistances and the warnings of an
/// [`Extraction`]; the JSON summary writes them.
#[derive(Debug, Clone, PartialEq)]
pub struct Summary {
    /// Length of one coordinate unit of the layout, in micrometres.
    pub dbu_um: f64,
    /// The panels of the capacitance solve.
    pub panels: usize,
    /// The nets in the files: those with two pins or more.
    pub net_count: usize,
    /// The pins of those nets, the ports of the SPICE subcircuit.
    pub port_count: usize,
    /// One per net in the files, by name.
    pub nets: Vec<NetSummary>,
    /// What the reduction did.
    pub reduction: reduce::Report,
    /// One per net of the layout left out of the files, by name.
    pub warnings: Vec<Warning>,
}

/// One net of a [`Summary`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NetSummary {
    /// The name of the net.
    pub name: String,
    /// Its pins, the order of every resistance below: by layer, then by
    /// name.
    pub pins: Vec<String>,
    /// The nodes of the reduced network on the net, its pins included.
    pub nodes: usize,
    /// The capacitance of the net to ground in farads: the sum over its
    /// nodes, as reduced.
    pub ground_capacitance_f: f64,
    /// The capacitance of the net to each other net in farads, the sum over
    /// the nodes of both, as reduced; by the name of the other net, at its
    /// full value in the map of each of the two. A net that couples to none
    /// has an empty map.
    pub coupling_capacitance_f: BTreeMap<String, f64>,
    /// The resistance in ohms between each pair of the net's pins, the
    /// others floating: the resistance extraction's own, which the
    /// reduction keeps at direct current.
    pub resistance_ohm: Vec<Resistance>,
}

/// The resistance between two pins of a net.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Resistance {
    /// One pin, the lower in the order of the net's pins.
    pub a: String,
    /// The other pin.
    pub b: String,
    /// The resistance between them in ohms, the other pins floating.
    pub ohm: f64,
}

/// A net of the layout that is in no file, and why.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Warning {
    /// Which warning it is.
    pub code: Code,
    /// The name of the net.
    pub net: String,
    /// How many pins the net has.
    pub pins: usize,
}

/// The kinds of [`Warning`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Code {
    /// The net has no pin or one, so no network.
    TooFewPins,
}

impl fmt::Display for Code {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::TooFewPins => "too_few_pins",
        })
    }
}

impl fmt::Display for Warning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.code {
            Code::TooFewPins => write!(
                f,
                "net `{}` has {} pin{} and no network: at least two are needed. Its metal is \
                 held at zero volts in the capacitance solve, so its capacitance counts as its \
                 neighbours' to ground and its pin has none",
                self.net,
                self.pins,
                if self.pins == 1 { "" } else { "s" }
            ),
        }
    }
}

#[derive(Serialize)]
struct Report<'a> {
    schema: &'static str,
    schema_version: usize,
    pex_version: &'static str,
    design: &'a str,
    dbu_um: f64,
    panels: usize,
    net_count: usize,
    port_count: usize,
    nets: &'a [NetSummary],
    reduction: Reduction,
    warnings: Vec<WarningJson<'a>>,
}

#[derive(Serialize)]
struct WarningJson<'a> {
    code: Code,
    net: &'a str,
    pins: usize,
    message: String,
}

#[derive(Serialize)]
struct Reduction {
    threshold_s: f64,
    nodes_before: usize,
    nodes_after: usize,
    elements_before: usize,
    elements_after: usize,
}

/// Why nothing was extracted.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// [`Layout::resolve`] refused the layout, or the etch bias could not
    /// be applied to a sheet.
    Layout(layout::Error),
    /// The node name of a pin is `pin`, `<net>:<layer>:<k>`, the name of an
    /// unknown of a net.
    PinNamesACell { pin: String },
    /// The panel mesh could not be cut.
    Mesh(capacitance::Error),
    /// The panel mesh has `panels` panels, above the `limit` of one dense
    /// solve.
    TooManyPanels { panels: usize, limit: usize },
    /// The capacitance solve failed.
    Solve(SolveError),
    /// The resistance extraction of a net failed.
    Resistance(resistance::Error),
    /// The sheets and the charges could not be joined.
    Join(rc::Error),
    /// The network could not be reduced.
    Reduce(reduce::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Layout(error) => write!(f, "{error}"),
            Self::PinNamesACell { pin } => write!(
                f,
                "the node name of a pin, {pin:?}, is that of an unknown of a net, \
                 `<net>:<layer>:<k>`: rename it"
            ),
            Self::Mesh(error) => write!(f, "{error}"),
            Self::TooManyPanels { panels, limit } => write!(
                f,
                "the panel mesh has {panels} panels, above the limit of {limit} of a dense \
                 solve: coarsen the panels"
            ),
            Self::Solve(error) => write!(f, "{error}"),
            Self::Resistance(error) => write!(f, "{error}"),
            Self::Join(error) => write!(f, "{error}"),
            Self::Reduce(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for Error {}

/// Extracts the parasitic network of `layout` drawn against `stackup`, in
/// `dielectric` and under `options`: see [Extraction](#extraction).
///
/// # Errors
///
/// An [`Error`] for the first stage that fails; nothing is extracted.
pub fn extract(
    layout: &Layout,
    stackup: &Stackup,
    dielectric: &Dielectric,
    options: &Options,
) -> Result<Extraction, Error> {
    let nets = layout.resolve(stackup).map_err(Error::Layout)?;
    check_pin_names(&nets, stackup)?;
    let (extracted, warnings) = partition(&nets);
    let panels =
        capacitance::mesh(&nets.geometry(options.surface), &options.panels).map_err(Error::Mesh)?;
    let maxwell = solve(&panels, dielectric, &options.solve)?;
    let sheets = extracted
        .iter()
        .map(|&net| nets.conductors(net, true).map_err(Error::Layout))
        .collect::<Result<Vec<_>, _>>()?;
    let extractions = sheets
        .iter()
        .map(|sheet| {
            resistance::extract_multilayer_mesh(
                &layers(sheet),
                &sheet.cuts,
                nets.dbu_um(),
                &options.sheets,
                &options.solver,
            )
            .map_err(Error::Resistance)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let multilayer: Vec<rc::MultilayerNet<'_>> = extracted
        .iter()
        .zip(&extractions)
        .map(|(&net, extraction)| rc::MultilayerNet {
            conductor: &nets.nets()[net].name,
            extraction,
        })
        .collect();
    let joined = rc::extract_multilayer(&multilayer, &panels, &maxwell, stackup, nets.dbu_um())
        .map_err(Error::Join)?;
    let reduction = joined
        .network
        .reduce(options.threshold_s)
        .map_err(Error::Reduce)?;
    let design = design(
        &options.design,
        &nets,
        &extracted,
        &joined,
        &reduction.network,
    );
    let summary = summary(
        &nets,
        &extracted,
        &extractions,
        &joined,
        &reduction,
        panels.panels.len(),
        warnings,
    );
    Ok(Extraction {
        network: reduction.network,
        design,
        summary,
    })
}

/// Refuses a pin whose node name is that of an unknown of a net,
/// `<net>:<layer>:<k>` with a net of the layout, a conductor layer of the
/// stackup and a number.
fn check_pin_names(nets: &Nets<'_>, stackup: &Stackup) -> Result<(), Error> {
    let net_names: HashSet<&str> = nets.nets().iter().map(|net| net.name.as_str()).collect();
    let layer_names: HashSet<&str> = stackup
        .conductors
        .iter()
        .map(|layer| layer.name.as_str())
        .collect();
    for pin in nets.nets().iter().flat_map(Net::pins) {
        let node = pin.node_name();
        let mut parts = node.splitn(3, ':');
        if let (Some(net), Some(layer), Some(k)) = (parts.next(), parts.next(), parts.next()) {
            if net_names.contains(net) && layer_names.contains(layer) && k.parse::<usize>().is_ok()
            {
                return Err(Error::PinNamesACell { pin: node });
            }
        }
    }
    Ok(())
}

/// The nets with two pins or more, and a warning for each of the others.
fn partition(nets: &Nets<'_>) -> (Vec<usize>, Vec<Warning>) {
    let mut extracted = Vec::new();
    let mut warnings = Vec::new();
    for (index, net) in nets.nets().iter().enumerate() {
        let pins = net.pins().count();
        if pins < 2 {
            warnings.push(Warning {
                code: Code::TooFewPins,
                net: net.name.clone(),
                pins,
            });
        } else {
            extracted.push(index);
        }
    }
    (extracted, warnings)
}

/// The dense solve of `panels` in `dielectric`.
fn solve(
    panels: &capacitance::PanelMesh,
    dielectric: &Dielectric,
    control: &capacitance::SolveControl,
) -> Result<Maxwell, Error> {
    let result = match dielectric {
        Dielectric::Homogeneous(medium) => capacitance::solve(panels, medium, control),
        Dielectric::Stratified(medium) => capacitance::solve_stratified(panels, medium, control),
    };
    result.map_err(|error| match error {
        SolveError::TooManyPanels { panels, limit } => Error::TooManyPanels { panels, limit },
        error => Error::Solve(error),
    })
}

/// The sheets of a net as [`resistance::extract_multilayer_mesh`] takes them.
fn layers<'a>(sheet: &'a layout::Resistance<'_>) -> Vec<(&'a str, &'a Conductor)> {
    sheet
        .layers
        .iter()
        .map(|(name, conductor)| (name.as_str(), conductor))
        .collect()
}

/// The SPEF design: one net per extracted net, its nodes that the reduction
/// kept, terminals first, and one connection per pin.
fn design(
    name: &str,
    nets: &Nets<'_>,
    extracted: &[usize],
    joined: &rc::Extraction,
    reduced: &Network,
) -> spef::Design {
    let kept: HashSet<&str> = reduced
        .nodes()
        .iter()
        .map(|node| node.name.as_str())
        .collect();
    let mut design = Vec::with_capacity(joined.nets.len());
    for (nodes, &net) in joined.nets.iter().zip(extracted) {
        let net = &nets.nets()[net];
        let nodes: Vec<String> = nodes
            .terminals
            .iter()
            .chain(&nodes.cells)
            .filter_map(|&k| {
                let name = &joined.network.nodes()[k].name;
                kept.contains(name.as_str()).then(|| name.clone())
            })
            .collect();
        let connections = net.pins().map(connection).collect();
        design.push(spef::Net {
            name: net.name.clone(),
            nodes,
            connections,
        });
    }
    spef::Design {
        name: name.to_owned(),
        nets: design,
    }
}

/// The `*CONN` record of a pin: its kind, its direction and its node.
fn connection(pin: &NetPin) -> spef::Connection {
    let kind = match &pin.kind {
        PinKind::Port => spef::Pin::Port(pin.name.clone()),
        PinKind::Instance { path } => spef::Pin::Instance {
            path: path.clone(),
            pin: pin.name.clone(),
        },
    };
    spef::Connection {
        pin: kind,
        direction: pin.direction,
        node: pin.node_name(),
    }
}

/// The summary of the extraction: what the reduced network holds on each
/// net, what the resistance extraction says of its pins, and the warnings.
fn summary(
    nets: &Nets<'_>,
    extracted: &[usize],
    extractions: &[MultilayerExtraction],
    joined: &rc::Extraction,
    reduction: &reduce::Reduction,
    panels: usize,
    warnings: Vec<Warning>,
) -> Summary {
    let count = joined.nets.len();
    let mut net_of: BTreeMap<&str, usize> = BTreeMap::new();
    for (net, nodes) in joined.nets.iter().enumerate() {
        for &k in nodes.terminals.iter().chain(&nodes.cells) {
            net_of.insert(joined.network.nodes()[k].name.as_str(), net);
        }
    }
    let mut nodes_after = vec![0; count];
    let mut ground = vec![0.0; count];
    let mut coupling: Vec<BTreeMap<String, f64>> = vec![BTreeMap::new(); count];
    for node in reduction.network.nodes() {
        nodes_after[net_of[node.name.as_str()]] += 1;
    }
    for element in reduction.network.elements() {
        let Kind::Capacitance(farads) = element.kind else {
            continue;
        };
        let a = net_of[element.a.as_str()];
        match &element.b {
            None => ground[a] += farads,
            Some(b) => {
                let b = net_of[b.as_str()];
                let (name_a, name_b) = (
                    &nets.nets()[extracted[a]].name,
                    &nets.nets()[extracted[b]].name,
                );
                *coupling[a].entry(name_b.clone()).or_insert(0.0) += farads;
                if a != b {
                    *coupling[b].entry(name_a.clone()).or_insert(0.0) += farads;
                }
            }
        }
    }
    let summaries: Vec<NetSummary> = extracted
        .iter()
        .enumerate()
        .map(|(net, &index)| {
            let network = &extractions[net].network;
            let pins = &network.terminals;
            let mut resistance = Vec::with_capacity(pins.len() * (pins.len() - 1) / 2);
            for a in 0..pins.len() {
                for b in a + 1..pins.len() {
                    resistance.push(Resistance {
                        a: pins[a].clone(),
                        b: pins[b].clone(),
                        ohm: network.effective_resistance_at(a, b),
                    });
                }
            }
            NetSummary {
                name: nets.nets()[index].name.clone(),
                pins: pins.clone(),
                nodes: nodes_after[net],
                ground_capacitance_f: ground[net],
                coupling_capacitance_f: std::mem::take(&mut coupling[net]),
                resistance_ohm: resistance,
            }
        })
        .collect();
    let port_count = summaries.iter().map(|net| net.pins.len()).sum();
    Summary {
        dbu_um: nets.dbu_um(),
        panels,
        net_count: summaries.len(),
        port_count,
        nets: summaries,
        reduction: reduction.report.clone(),
        warnings,
    }
}
