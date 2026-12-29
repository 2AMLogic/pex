//! Assemble sheet and cut conductances in siemens before terminal reduction.

use super::cut_cells::{Landing, Node};
use super::{
    check_coordinate, check_mesh_control, check_terminals, layer_mesh, reduce, solve_interior,
    Conductor, Contact, Diagnostics, Error, Link, Location, Locator, Mesh, MeshControl,
    NodalSystem, Point, Solver, TerminalNetwork, EAST, MAX_CELLS, NORTH,
};
use crate::groups::Groups;
use crate::stackup::ViaLayer;

/// Solved potential and sheet current density at one cell of a multilayer extraction.
#[derive(Debug, Clone, PartialEq)]
pub struct MultilayerFieldSample {
    /// Zero-based layer index in the `layers` slice passed to [`solve_multilayer_field`].
    pub layer: usize,
    /// Cell centroid in layout coordinate units.
    pub centre: (f64, f64),
    /// Nodal potential in volts.
    pub potential: f64,
    /// Sheet current density `[jx, jy]` in amperes per coordinate unit of width.
    pub current_density: [f64; 2],
}

/// Solved multilayer interior field and terminal currents under prescribed terminal voltages.
#[derive(Debug, Clone, PartialEq)]
pub struct MultilayerField {
    pub samples: Vec<MultilayerFieldSample>,
    pub terminal_current: Vec<f64>,
}

/// One square cut centred at an integer layout coordinate. `layer` supplies
/// the two conductor names, the physical width and the resistance of this cut.
#[derive(Debug, Clone, Copy)]
pub struct ViaCut<'a> {
    pub layer: &'a ViaLayer,
    pub centre: Point,
}

/// Extracts one coupled network from named conductors and explicit cuts.
///
/// Each entry in `layers` supplies one connected conductor and its sheet
/// resistance. Separate regions on the same layer may be supplied as disjoint
/// polygons. Terminals are indexed in input order and must have unique names
/// across all layers. An intermediate conductor may have no external terminals.
///
/// `dbu_um` converts layout coordinates to micrometres. On each named
/// layer, all finite-volume nodes with positive-area metal under the square
/// footprint share its landing potential. Choose a mesh fine enough to resolve
/// the cut geometry. Each cut adds one resistor between its two landings.
///
/// # Errors
///
/// Returns [`Error::MissingLanding`] with the zero-based cut index and layer
/// name if a footprint misses metal. Geometry, shorted terminals and solver
/// failures are reported as for [`super::extract`]. When meshing an individual
/// conductor, geometry errors index its own vertices and terminals.
pub fn extract_multilayer(
    layers: &[(&str, &Conductor)],
    cuts: &[ViaCut<'_>],
    dbu_um: f64,
    mesh: &MeshControl,
    solver: &Solver,
) -> Result<TerminalNetwork, Error> {
    let assembled = assemble_multilayer(layers, cuts, dbu_um, mesh, 1, 2)?;
    reduce(
        &assembled.circuit,
        assembled.names,
        assembled.cells,
        1.0,
        solver,
    )
}

/// A multilayer extraction that keeps its meshes: what
/// [`extract_multilayer_mesh`] returns and [`pex::rc`](crate::rc) joins with
/// the charges of a capacitance solve.
///
/// Its nodes are the external terminals and the unknowns of the coupled
/// network. A node is not a cell: every cell and terminal under the footprint
/// of a cut on one layer is one node, a terminal when one is among them, and
/// each cut is a resistor between the node of its lower landing and that of
/// its upper one. Landings that share a cell are one node. The unknowns are
/// numbered in order of their first cell, layer entry by layer entry.
#[derive(Debug, Clone)]
pub struct MultilayerExtraction {
    /// The reduced terminal network, as [`extract_multilayer`] returns it.
    pub network: TerminalNetwork,
    layers: Vec<KeptLayer>,
    unknowns: usize,
    links: Vec<(usize, usize, f64)>,
}

/// The mesh of one layer entry and the node of each of its cells.
#[derive(Debug, Clone)]
struct KeptLayer {
    name: String,
    mesh: Mesh,
    /// The node of each cell of the mesh.
    cells: Vec<usize>,
    /// The index among all terminals of the first terminal of the entry.
    port_base: usize,
}

/// The nodes of one layer entry of a [`MultilayerExtraction`] by position.
pub(crate) struct LayerLocator<'a> {
    layer: &'a KeptLayer,
    locator: Locator<'a>,
    unknowns: usize,
}

impl LayerLocator<'_> {
    /// The name of the layer of the entry.
    pub(crate) fn layer(&self) -> &str {
        &self.layer.name
    }

    /// The node that holds the point `(x, y)` of the entry, in coordinate
    /// units, numbered as in [`MultilayerExtraction::links`].
    pub(crate) fn locate(&self, x: f64, y: f64) -> Option<usize> {
        self.locator.locate(x, y).map(|location| match location {
            Location::Unknown(k) => self.layer.cells[k],
            Location::Terminal(t) => self.unknowns + self.layer.port_base + t,
        })
    }
}

impl MultilayerExtraction {
    /// Every sheet and cut conductance in siemens. A `(a, b, g)` joins two
    /// nodes: node `k` below the number of unknowns is unknown `k`, and node
    /// `unknowns + t` the terminal `t` of the network.
    pub(crate) fn links(&self) -> &[(usize, usize, f64)] {
        &self.links
    }

    /// The layer name of each unknown.
    pub(crate) fn unknown_layers(&self) -> Vec<&str> {
        let mut names = vec![""; self.unknowns];
        for layer in &self.layers {
            for &node in &layer.cells {
                if node < self.unknowns {
                    names[node] = &layer.name;
                }
            }
        }
        names
    }

    /// One locator per layer entry, in input order.
    pub(crate) fn locators(&self) -> Vec<LayerLocator<'_>> {
        self.layers
            .iter()
            .map(|layer| LayerLocator {
                layer,
                locator: Locator::new(&layer.mesh),
                unknowns: self.unknowns,
            })
            .collect()
    }
}

/// [`extract_multilayer`] with the mesh of every layer kept, for
/// [`pex::rc`](crate::rc::extract_multilayer).
///
/// The entries of `layers` are to be one net: every entry is joined to the
/// others through cuts.
///
/// Unlike [`extract_multilayer`] it takes a net of one terminal. No current
/// flows between terminals there, so nothing is solved: the network is the
/// 1 by 1 zero matrix with no edge, its diagnostics of no iteration, and
/// the kept mesh is the distributed resistance from the terminal to every
/// cell.
///
/// # Errors
///
/// As [`extract_multilayer`], but [`Error::TooFewTerminals`] only with no
/// terminal, and [`Error::UnjoinedLayer`] for the first entry of `layers`
/// that no chain of cuts joins to the first entry.
pub fn extract_multilayer_mesh(
    layers: &[(&str, &Conductor)],
    cuts: &[ViaCut<'_>],
    dbu_um: f64,
    mesh: &MeshControl,
    solver: &Solver,
) -> Result<MultilayerExtraction, Error> {
    extract_multilayer_mesh_split(layers, cuts, dbu_um, mesh, 1, solver)
}

/// [`extract_multilayer_mesh`] with every cell of `mesh` cut into `split`
/// along each axis.
pub(crate) fn extract_multilayer_mesh_split(
    layers: &[(&str, &Conductor)],
    cuts: &[ViaCut<'_>],
    dbu_um: f64,
    mesh: &MeshControl,
    split: usize,
    solver: &Solver,
) -> Result<MultilayerExtraction, Error> {
    let mut assembled = assemble_multilayer(layers, cuts, dbu_um, mesh, split, 1)?;
    check_joined(&mut assembled)?;
    let network = if assembled.ports == 1 {
        one_terminal(
            std::mem::take(&mut assembled.names),
            assembled.cells,
            assembled.circuit.diag.len(),
        )
    } else {
        reduce(
            &assembled.circuit,
            std::mem::take(&mut assembled.names),
            assembled.cells,
            1.0,
            solver,
        )?
    };

    // The unknowns of the circuit, renumbered in cell order.
    let ports = assembled.ports;
    let unknowns = assembled.circuit.diag.len();
    let mut number = vec![usize::MAX; unknowns];
    let mut next = 0;
    let mut kept = Vec::with_capacity(layers.len());
    for (entry, &(name, _)) in assembled.layers.into_iter().zip(layers) {
        let cells = (0..entry.mesh.centres.len())
            .map(|k| {
                let root = assembled.nodes.root(entry.cell_base + k);
                if root < ports {
                    return unknowns + root;
                }
                // Joined to the terminals, so it has a branch.
                let u = assembled.interior_ids[root - ports].expect("a cell without a branch");
                if number[u] == usize::MAX {
                    number[u] = next;
                    next += 1;
                }
                number[u]
            })
            .collect();
        kept.push(KeptLayer {
            name: name.to_owned(),
            mesh: entry.mesh,
            cells,
            port_base: entry.port_base,
        });
    }

    let circuit = assembled.circuit;
    let interior = circuit
        .interior
        .iter()
        .map(|l| (number[l.a], number[l.b], l.g));
    let contacts = circuit
        .contacts
        .iter()
        .map(|c| (number[c.cell], unknowns + c.terminal, c.g));
    let terminal = circuit
        .terminal_links
        .iter()
        .map(|l| (unknowns + l.a, unknowns + l.b, l.g));
    Ok(MultilayerExtraction {
        network,
        layers: kept,
        unknowns,
        links: interior.chain(contacts).chain(terminal).collect(),
    })
}

/// The terminal network of a net with one terminal, which has nothing to
/// solve: see [`extract_multilayer_mesh`].
fn one_terminal(terminals: Vec<String>, cells: usize, unknowns: usize) -> TerminalNetwork {
    TerminalNetwork {
        terminals,
        conductance: vec![0.0],
        effective_resistance: vec![0.0],
        edges: Vec::new(),
        diagnostics: Diagnostics {
            cells,
            unknowns,
            iterations: Vec::new(),
            residuals: Vec::new(),
            symmetry_error: 0.0,
            passivity_correction: 0.0,
            row_sum_error: 0.0,
        },
    }
}

/// Every cell and terminal of every layer entry is joined to those of the
/// first through the conductances of the circuit.
fn check_joined(assembled: &mut AssembledMultilayer) -> Result<(), Error> {
    let ports = assembled.ports;
    // Components of the nodes left by the landing contractions.
    let mut components = Groups::default();
    components.allocate(assembled.nodes.len());
    let circuit = &assembled.circuit;
    let mut node_of = vec![0; circuit.diag.len()];
    for (node, id) in assembled.interior_ids.iter().enumerate() {
        if let Some(u) = *id {
            node_of[u] = ports + node;
        }
    }
    let branches = circuit
        .interior
        .iter()
        .map(|l| (node_of[l.a], node_of[l.b]))
        .chain(
            circuit
                .contacts
                .iter()
                .map(|c| (node_of[c.cell], c.terminal)),
        )
        .chain(circuit.terminal_links.iter().map(|l| (l.a, l.b)));
    for (a, b) in branches {
        components.join(a, b);
    }
    let mut first = None;
    for (index, entry) in assembled.layers.iter().enumerate() {
        let cells = entry.cell_base..entry.cell_base + entry.mesh.centres.len();
        let terminals = entry.port_base..entry.port_base + entry.port_count;
        for node in cells.chain(terminals) {
            let component = components.root(assembled.nodes.root(node));
            if *first.get_or_insert(component) != component {
                return Err(Error::UnjoinedLayer { layer: index });
            }
        }
    }
    Ok(())
}

/// Solves the coupled multilayer potentials and per-layer sheet current densities
/// under prescribed `terminal_voltages` (one voltage per external terminal, in
/// layer-then-terminal input order).
pub fn solve_multilayer_field(
    layers: &[(&str, &Conductor)],
    cuts: &[ViaCut<'_>],
    dbu_um: f64,
    mesh: &MeshControl,
    solver: &Solver,
    terminal_voltages: &[f64],
) -> Result<MultilayerField, Error> {
    let mut assembled = assemble_multilayer(layers, cuts, dbu_um, mesh, 1, 2)?;
    let ports = assembled.ports;
    assert_eq!(
        terminal_voltages.len(),
        ports,
        "one voltage per external terminal"
    );
    let mut b = vec![0.0; assembled.circuit.diag.len()];
    for c in &assembled.circuit.contacts {
        b[c.cell] += c.g * terminal_voltages[c.terminal];
    }
    let solved = solve_interior(&assembled.circuit, solver, &b, "multilayer_field")?;

    let mut terminal_current = vec![0.0; ports];
    for c in &assembled.circuit.contacts {
        terminal_current[c.terminal] += c.g * (terminal_voltages[c.terminal] - solved.x[c.cell]);
    }
    for &Link { a, b: tb, g } in &assembled.circuit.terminal_links {
        let i_ab = g * (terminal_voltages[a] - terminal_voltages[tb]);
        terminal_current[a] += i_ab;
        terminal_current[tb] -= i_ab;
    }

    let total_unknowns: usize = assembled.layers.iter().map(|l| l.mesh.centres.len()).sum();
    let mut samples = Vec::with_capacity(total_unknowns);
    for (layer_idx, entry) in assembled.layers.iter().enumerate() {
        let n_cells = entry.mesh.centres.len();
        let mut cell_potential = Vec::with_capacity(n_cells);
        for k in 0..n_cells {
            let root = assembled.nodes.root(entry.cell_base + k);
            let pot = if root < ports {
                terminal_voltages[root]
            } else if let Some(u) = assembled.interior_ids[root - ports] {
                solved.x[u]
            } else {
                0.0
            };
            cell_potential.push(pot);
        }
        let layer_v = &terminal_voltages[entry.port_base..entry.port_base + entry.port_count];
        let j_vec = entry.mesh.current_density(&cell_potential, layer_v);
        for k in 0..n_cells {
            samples.push(MultilayerFieldSample {
                layer: layer_idx,
                centre: entry.mesh.centres[k],
                potential: cell_potential[k],
                current_density: j_vec[k],
            });
        }
    }

    Ok(MultilayerField {
        samples,
        terminal_current,
    })
}

struct AssembledLayer {
    mesh: Mesh,
    cell_base: usize,
    port_base: usize,
    port_count: usize,
}

struct AssembledMultilayer {
    names: Vec<String>,
    ports: usize,
    cells: usize,
    nodes: Groups,
    interior_ids: Vec<Option<usize>>,
    circuit: Circuit,
    layers: Vec<AssembledLayer>,
}

fn assemble_multilayer(
    layers: &[(&str, &Conductor)],
    cuts: &[ViaCut<'_>],
    dbu_um: f64,
    mesh: &MeshControl,
    split: usize,
    minimum_terminals: usize,
) -> Result<AssembledMultilayer, Error> {
    if !dbu_um.is_finite() || dbu_um <= 0.0 {
        return Err(Error::InvalidCoordinateScale(dbu_um));
    }
    check_mesh_control(mesh)?;
    let terminals = layers.iter().flat_map(|(_, layer)| &layer.terminals);
    check_terminals(terminals.clone(), minimum_terminals)?;
    let names: Vec<_> = terminals.map(|t| t.name.clone()).collect();
    let ports = names.len();
    let mut nodes = Groups::default();
    nodes.allocate(ports + 2 * cuts.len());
    let mut links = Vec::new();
    // Endpoints follow the external terminals: lower, upper for each cut.
    let mut footprints = Vec::with_capacity(2 * cuts.len());
    for (i, cut) in cuts.iter().enumerate() {
        check_coordinate(cut.centre, i)?;
        let via = cut.layer;
        let g = via.resistance_per_cut_ohm.recip();
        if !(g > 0.0 && g.is_finite() && via.cut_width_um > 0.0 && via.cut_width_um.is_finite())
            || via.lower == via.upper
        {
            return Err(Error::InvalidViaCut(i));
        }
        let a = ports + 2 * i;
        links.push(Link { a, b: a + 1, g });
        for name in [&via.lower, &via.upper] {
            footprints.push((name, cut.centre, via.cut_width_um));
        }
    }

    let mut touched = vec![false; footprints.len()];
    let mut cells = 0;
    let mut port_base = 0;
    let mut assembled_layers = Vec::with_capacity(layers.len());
    for &(name, conductor) in layers {
        let mut landings: Vec<_> = footprints
            .iter()
            .enumerate()
            .filter(|(_, (layer, _, _))| layer.as_str() == name)
            .map(|(endpoint, &(_, centre, width_um))| Landing {
                endpoint,
                centre,
                width_um,
                dbu_um,
                nodes: Vec::new(),
            })
            .collect();
        let layer = layer_mesh(conductor, mesh, split, &mut landings)?;
        cells += layer.cells;
        if cells > MAX_CELLS {
            return Err(Error::MeshTooLarge(cells));
        }
        let cell_base = nodes.allocate(layer.diag.len());
        for landing in landings {
            for node in landing.nodes {
                let id = match node {
                    Node::Unknown(k) => cell_base + k,
                    Node::Port(t) => port_base + t,
                };
                join_landing(&mut nodes, ports + landing.endpoint, id, ports)?;
                touched[landing.endpoint] = true;
            }
        }
        append_sheet(&layer, cell_base, port_base, &mut links);
        let port_count = conductor.terminals.len();
        assembled_layers.push(AssembledLayer {
            mesh: layer,
            cell_base,
            port_base,
            port_count,
        });
        port_base += port_count;
    }
    if let Some(end) = touched.iter().position(|hit| !hit) {
        return Err(Error::MissingLanding {
            cut: end / 2,
            layer: footprints[end].0.clone(),
        });
    }
    let (circuit, interior_ids) = Circuit::assemble(&mut nodes, ports, links);
    Ok(AssembledMultilayer {
        names,
        ports,
        cells,
        nodes,
        interior_ids,
        circuit,
        layers: assembled_layers,
    })
}

/// Emit each finite-volume branch once, in siemens.
fn append_sheet(mesh: &Mesh, cell_base: usize, port_base: usize, links: &mut Vec<Link>) {
    for (k, neighbours) in mesh.nbr.iter().enumerate() {
        for face in [EAST, NORTH] {
            if neighbours[face] != u32::MAX {
                links.push(Link {
                    a: cell_base + k,
                    b: cell_base + neighbours[face] as usize,
                    g: mesh.nbr_g[k][face] * mesh.sheet_conductance,
                });
            }
        }
    }
    links.extend(mesh.contacts.iter().map(|c| Link {
        a: cell_base + c.cell,
        b: port_base + c.terminal,
        g: c.g * mesh.sheet_conductance,
    }));
}

/// Contracts an ideal landing connection. Keeping the smaller representative
/// preserves an external terminal's ID and makes a terminal short explicit.
fn join_landing(nodes: &mut Groups, a: usize, b: usize, ports: usize) -> Result<(), Error> {
    let (a, b) = (nodes.root(a), nodes.root(b));
    if a != b && a < ports && b < ports {
        return Err(Error::OverlappingTerminals(a.min(b), a.max(b)));
    }
    nodes.join(a, b);
    Ok(())
}

/// Landings can have any number of neighbours after contraction.
#[derive(Default)]
struct Circuit {
    diag: Vec<f64>,
    interior: Vec<Link>,
    contacts: Vec<Contact>,
    terminal_links: Vec<Link>,
}

impl Circuit {
    fn assemble(nodes: &mut Groups, ports: usize, links: Vec<Link>) -> (Self, Vec<Option<usize>>) {
        let mut circuit = Self::default();
        let mut interior_ids = vec![None; nodes.len() - ports];
        for Link { a, b, g } in links {
            let (a, b) = (nodes.root(a), nodes.root(b));
            if a == b {
                continue;
            }
            // Allocate an unknown only when it has a nonzero branch.
            let mut unknown = |node: usize| {
                let k = *interior_ids[node - ports].get_or_insert_with(|| {
                    circuit.diag.push(0.0);
                    circuit.diag.len() - 1
                });
                circuit.diag[k] += g;
                k
            };
            let (a, b) = (a.min(b), a.max(b));
            if b < ports {
                circuit.terminal_links.push(Link { a, b, g });
            } else if a < ports {
                circuit.contacts.push(Contact {
                    cell: unknown(b),
                    terminal: a,
                    g,
                    normal: [0.0; 2],
                });
            } else {
                circuit.interior.push(Link {
                    a: unknown(a),
                    b: unknown(b),
                    g,
                });
            }
        }
        (circuit, interior_ids)
    }
}

impl NodalSystem for Circuit {
    fn diagonal(&self) -> &[f64] {
        &self.diag
    }

    fn contacts(&self) -> &[Contact] {
        &self.contacts
    }

    fn terminal_links(&self) -> &[Link] {
        &self.terminal_links
    }

    fn apply(&self, x: &[f64]) -> Vec<f64> {
        let mut y: Vec<_> = self.diag.iter().zip(x).map(|(d, x)| d * x).collect();
        for &Link { a, b, g } in &self.interior {
            y[a] -= g * x[b];
            y[b] -= g * x[a];
        }
        y
    }
}
