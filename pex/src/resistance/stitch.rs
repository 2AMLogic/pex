//! Assemble sheet and cut conductances in siemens before terminal reduction.

use super::cut_cells::{Landing, Node};
use super::{
    check_coordinate, check_mesh_control, check_terminals, layer_mesh, reduce, solve_interior,
    Conductor, Contact, Error, Link, Mesh, MeshControl, NodalSystem, Point, Solver,
    TerminalNetwork, EAST, MAX_CELLS, NORTH,
};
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
    let assembled = assemble_multilayer(layers, cuts, dbu_um, mesh)?;
    reduce(
        &assembled.circuit,
        assembled.names,
        assembled.cells,
        1.0,
        solver,
    )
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
    let mut assembled = assemble_multilayer(layers, cuts, dbu_um, mesh)?;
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
        terminal_current[c.terminal] +=
            c.g * (terminal_voltages[c.terminal] - solved.x[c.cell]);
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
    nodes: NodeGroups,
    interior_ids: Vec<Option<usize>>,
    circuit: Circuit,
    layers: Vec<AssembledLayer>,
}

fn assemble_multilayer(
    layers: &[(&str, &Conductor)],
    cuts: &[ViaCut<'_>],
    dbu_um: f64,
    mesh: &MeshControl,
) -> Result<AssembledMultilayer, Error> {
    if !dbu_um.is_finite() || dbu_um <= 0.0 {
        return Err(Error::InvalidCoordinateScale(dbu_um));
    }
    check_mesh_control(mesh)?;
    let terminals = layers.iter().flat_map(|(_, layer)| &layer.terminals);
    check_terminals(terminals.clone())?;
    let names: Vec<_> = terminals.map(|t| t.name.clone()).collect();
    let ports = names.len();
    let mut nodes = NodeGroups::default();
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
        let layer = layer_mesh(conductor, mesh, &mut landings)?;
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
                nodes.join(ports + landing.endpoint, id, ports)?;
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

/// Contract ideal landing connections. Keeping the smaller representative
/// preserves an external terminal's ID and makes a terminal short explicit.
#[derive(Default)]
struct NodeGroups(Vec<usize>);

impl NodeGroups {
    fn allocate(&mut self, count: usize) -> usize {
        let start = self.0.len();
        self.0.extend(start..start + count);
        start
    }

    fn root(&mut self, mut node: usize) -> usize {
        while self.0[node] != node {
            self.0[node] = self.0[self.0[node]];
            node = self.0[node];
        }
        node
    }

    fn join(&mut self, a: usize, b: usize, ports: usize) -> Result<(), Error> {
        let (a, b) = (self.root(a), self.root(b));
        if a != b && a < ports && b < ports {
            return Err(Error::OverlappingTerminals(a.min(b), a.max(b)));
        }
        self.0[a.max(b)] = a.min(b);
        Ok(())
    }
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
    fn assemble(
        nodes: &mut NodeGroups,
        ports: usize,
        links: Vec<Link>,
    ) -> (Self, Vec<Option<usize>>) {
        let mut circuit = Self::default();
        let mut interior_ids = vec![None; nodes.0.len() - ports];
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
