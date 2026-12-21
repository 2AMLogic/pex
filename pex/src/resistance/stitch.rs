//! Assemble sheet and cut conductances in siemens before terminal reduction.

use super::cut_cells::{Landing, Node};
use super::{
    check_coordinate, check_mesh_control, check_terminals, layer_mesh, reduce, Conductor, Contact,
    Error, Link, Mesh, MeshControl, NodalSystem, Point, Solver, TerminalNetwork, EAST, MAX_CELLS,
    NORTH,
};
use crate::stackup::ViaLayer;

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
        let width = via.cut_width_um / dbu_um;
        let half_width = if width.is_infinite() {
            (0.5 * via.cut_width_um) / dbu_um
        } else {
            0.5 * width
        };
        let g = via.resistance_per_cut_ohm.recip();
        if !(g > 0.0 && g.is_finite() && half_width > 0.0 && half_width.is_finite())
            || via.lower == via.upper
        {
            return Err(Error::InvalidViaCut(i));
        }
        let a = ports + 2 * i;
        links.push(Link { a, b: a + 1, g });
        for name in [&via.lower, &via.upper] {
            footprints.push((name, cut.centre, half_width));
        }
    }

    let mut touched = vec![false; footprints.len()];
    let mut cells = 0;
    let mut port_base = 0;
    for &(name, conductor) in layers {
        let mut landings: Vec<_> = footprints
            .iter()
            .enumerate()
            .filter(|(_, (layer, _, _))| layer.as_str() == name)
            .map(|(endpoint, &(_, centre, half_width))| Landing {
                endpoint,
                centre,
                half_width,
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
        port_base += conductor.terminals.len();
    }
    if let Some(end) = touched.iter().position(|hit| !hit) {
        return Err(Error::MissingLanding {
            cut: end / 2,
            layer: footprints[end].0.clone(),
        });
    }
    let circuit = Circuit::assemble(&mut nodes, ports, links);
    reduce(&circuit, names, cells, 1.0, solver)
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
    fn assemble(nodes: &mut NodeGroups, ports: usize, links: Vec<Link>) -> Self {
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
        circuit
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
