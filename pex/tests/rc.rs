//! Acceptance tests for `pex::rc`, the distributed RC network joined from
//! a resistance mesh per net and one capacitance solve of the same shapes.
//!
//! Every length is a micrometre, drawn in a database unit of 1 nm. The
//! conductances are in siemens, the capacitances in farads and the delays
//! in seconds. Every matrix here is built from the elements of a network
//! by this file's own code, independently of the extraction. A wire is
//! 100 by 1 µm, 0.3 µm thick, of 10 ohm per square, 0.5 µm over a ground
//! plane in a dielectric of 3.9: 1 kohm, and 17 fF as a thick conductor
//! and 12 fF as a thin sheet, so its Elmore delay at the open end is
//! 8 or 6 ps.

use std::fmt::Write as _;
use std::path::Path;
use std::sync::OnceLock;

mod common;

use common::{ngspice_on_path, ngspice_raw};
use pex::capacitance::{
    mesh as cut_panels, solve, Boundary, Geometry, Maxwell, Medium,
    MeshControl as PanelMeshControl, PanelMesh, Shape, SolveControl, SurfaceConvention,
};
use pex::rc::{extract, Error, Extraction, Net};
use pex::reduce::{Element, Kind, Network};
use pex::resistance::{
    extract as sheet_of, Conductor, Extraction as Sheet, MeshControl, Point, Solver, Terminal,
};
use pex::stackup::Stackup;
use pex::verify;

const DBU_UM: f64 = 0.001;

const R_SQ: f64 = 10.0;

const EPSILON_R: f64 = 3.9;

const STACKUP: &str = r#"
vias = []

[[dielectrics]]
z_bottom_um = 0.0
thickness_um = 0.5
epsilon_r = 3.9

[[conductors]]
name = "M1"
gds_layer = 68
gds_datatype = 20
z_bottom_um = 0.5
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 10.0
etch_bias_um = 0.0
"#;

fn stackup() -> &'static Stackup {
    static ONCE: OnceLock<Stackup> = OnceLock::new();
    ONCE.get_or_init(|| Stackup::from_toml(STACKUP).unwrap())
}

fn dbu(um: f64) -> i64 {
    (um / DBU_UM).round() as i64
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point> {
    vec![
        Point::new(dbu(x0), dbu(y0)),
        Point::new(dbu(x1), dbu(y0)),
        Point::new(dbu(x1), dbu(y1)),
        Point::new(dbu(x0), dbu(y1)),
    ]
}

/// A wire `length` by 1 µm with its bottom edge at `y`, with full-width end
/// contacts named `<id>_in` and `<id>_out`.
fn wire(id: &str, y: f64, length: f64) -> Conductor {
    Conductor {
        sheet_resistance: R_SQ,
        outline: rect(0.0, y, length, y + 1.0),
        holes: Vec::new(),
        terminals: vec![
            Terminal::edge(
                format!("{id}_in"),
                Point::new(0, dbu(y)),
                Point::new(0, dbu(y + 1.0)),
            ),
            Terminal::edge(
                format!("{id}_out"),
                Point::new(dbu(length), dbu(y + 1.0)),
                Point::new(dbu(length), dbu(y)),
            ),
        ],
    }
}

/// The panel mesh and its solve over the ground plane: every shape on the
/// wire layer, meshed so that no panel is wider than `edge` µm.
fn solved(shapes: Vec<Shape>, edge: f64, surface: SurfaceConvention) -> (PanelMesh, Maxwell) {
    let geometry = Geometry {
        stackup: stackup(),
        dbu_um: DBU_UM,
        surface,
        shapes,
    };
    let panels = cut_panels(
        &geometry,
        &PanelMeshControl {
            max_edge_um: edge,
            edge_grading: 0,
        },
    )
    .unwrap();
    let medium = Medium {
        epsilon_r: EPSILON_R,
        boundary: Boundary::GroundPlane { z_um: 0.0 },
    };
    let maxwell = solve(&panels, &medium, &SolveControl::default()).unwrap();
    (panels, maxwell)
}

fn shape(conductor: &str, outline: Vec<Point>) -> Shape {
    Shape {
        layer: "M1".into(),
        conductor: conductor.into(),
        outline,
        holes: Vec::new(),
    }
}

/// A net of one wire: its resistance mesh cut so that no cell is wider
/// than `cell` µm.
fn net(id: &str, y: f64, length: f64, cell: f64) -> Sheet {
    sheet_of(
        &wire(id, y, length),
        &MeshControl {
            max_cell: dbu(cell) as f64,
            regions: Vec::new(),
        },
        &Solver::default(),
    )
    .unwrap()
}

fn index(network: &Network, name: &str) -> usize {
    network
        .nodes()
        .iter()
        .position(|node| node.name == name)
        .unwrap_or_else(|| panic!("no node {name}"))
}

/// The full nodal conductance matrix of `network`, with ground as the last
/// node.
fn conductance(network: &Network) -> Vec<Vec<f64>> {
    let n = network.nodes().len();
    let mut matrix = vec![vec![0.0; n + 1]; n + 1];
    for element in network.elements() {
        let Kind::Conductance(g) = element.kind else {
            continue;
        };
        let a = index(network, &element.a);
        let b = element.b.as_deref().map_or(n, |name| index(network, name));
        matrix[a][a] += g;
        matrix[b][b] += g;
        matrix[a][b] -= g;
        matrix[b][a] -= g;
    }
    matrix
}

/// The Maxwell capacitance matrix of `network` with ground omitted.
fn capacitance(network: &Network) -> Vec<Vec<f64>> {
    let n = network.nodes().len();
    let mut matrix = vec![vec![0.0; n]; n];
    for element in network.elements() {
        let Kind::Capacitance(c) = element.kind else {
            continue;
        };
        let a = index(network, &element.a);
        matrix[a][a] += c;
        if let Some(name) = &element.b {
            let b = index(network, name);
            matrix[b][b] += c;
            matrix[a][b] -= c;
            matrix[b][a] -= c;
        }
    }
    matrix
}

/// Solves `a x = b` by Gauss elimination with partial pivoting.
fn solve_dense(a: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let mut a = a.to_vec();
    let mut x = b.to_vec();
    for k in 0..n {
        let p = (k..n)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .unwrap();
        assert!(a[p][k].abs() > 0.0, "singular matrix");
        a.swap(k, p);
        x.swap(k, p);
        let (head, tail) = a.split_at_mut(k + 1);
        let pivot_row = &head[k];
        for (offset, row) in tail.iter_mut().enumerate() {
            let i = k + 1 + offset;
            let f = row[k] / pivot_row[k];
            for (dst, &src) in row[k..n].iter_mut().zip(&pivot_row[k..n]) {
                *dst -= f * src;
            }
            x[i] -= f * x[k];
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            x[i] -= a[i][j] * x[j];
        }
        x[i] /= a[i][i];
    }
    x
}

/// The Elmore delay at every node of `network` for a voltage step at
/// `driver`, the first moment of the step response, with every node of
/// `quiet` held at zero: `G d = c` over the other nodes, where `c` is the
/// capacitance of each node to every node that is not held, the driver
/// and the quiet nodes included.
fn elmore(network: &Network, driver: usize, quiet: &[usize]) -> Vec<f64> {
    let g = conductance(network);
    let c = capacitance(network);
    let n = network.nodes().len();
    let unknowns: Vec<usize> = (0..n)
        .filter(|i| *i != driver && !quiet.contains(i))
        .collect();
    let a: Vec<Vec<f64>> = unknowns
        .iter()
        .map(|&i| unknowns.iter().map(|&j| g[i][j]).collect())
        .collect();
    let b: Vec<f64> = unknowns
        .iter()
        .map(|&i| unknowns.iter().map(|&j| c[i][j]).sum())
        .collect();
    let x = solve_dense(&a, &b);
    let mut delays = vec![f64::NAN; n];
    delays[driver] = 0.0;
    for (&i, delay) in unknowns.iter().zip(x) {
        delays[i] = delay;
    }
    delays
}

/// Every node of the nets `nets` of `extraction`: the unknown cells and the
/// terminals.
fn nodes_of(extraction: &pex::rc::Extraction, nets: &[usize]) -> Vec<usize> {
    nets.iter()
        .flat_map(|&n| {
            extraction.nets[n]
                .cells
                .iter()
                .chain(&extraction.nets[n].terminals)
                .copied()
        })
        .collect()
}

/// Checks a network against the invariants: every element is non-negative,
/// its full nodal conductance matrix passes [`verify::conductance`] within
/// `g_tol` siemens and its Maxwell capacitance matrix
/// [`verify::capacitance`] within `c_tol` farads.
fn check_invariants(network: &Network, g_tol: f64, c_tol: f64) {
    assert!(
        network.elements().iter().all(|e| e.kind.value() >= 0.0),
        "negative element"
    );
    verify::conductance(&conductance(network), g_tol).unwrap();
    verify::capacitance(&capacitance(network), c_tol).unwrap();
}

/// The one-wire extraction: `count` cells of `length / count` µm, panel
/// columns of `panel` µm, `thickness` by `FiniteThickness` or thin.
struct Wire {
    sheet: Sheet,
    panels: PanelMesh,
    maxwell: Maxwell,
    extraction: pex::rc::Extraction,
}

fn wire_network(length: f64, cell: f64, panel: f64, surface: SurfaceConvention) -> Wire {
    let sheet = net("w", 0.0, length, cell);
    let (panels, maxwell) = solved(
        vec![shape("w", rect(0.0, 0.0, length, 1.0))],
        panel,
        surface,
    );
    let extraction = extract(
        &[Net {
            conductor: "w",
            sheet: &sheet,
        }],
        &panels,
        &maxwell,
        DBU_UM,
    )
    .unwrap();
    Wire {
        sheet,
        panels,
        maxwell,
        extraction,
    }
}

/// The cell of the wire nearest its midpoint: its node and the distance
/// of its centre from the midpoint, in coordinate units.
fn midpoint_node(wire: &Wire, length: f64) -> (usize, f64) {
    wire.extraction.nets[0]
        .cells
        .iter()
        .enumerate()
        .map(|(k, &node)| {
            (
                node,
                (wire.sheet.cell_centre(k).0 - dbu(length / 2.0) as f64).abs(),
            )
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
}

/// The relative error of the Elmore delay at `node` of the wire, driven at
/// its first terminal, against `expected`.
fn delay_error(wire: &Wire, node: usize, expected: f64) -> f64 {
    let driver = wire.extraction.nets[0].terminals[0];
    elmore(&wire.extraction.network, driver, &[])[node] / expected - 1.0
}

/// Tolerances of [`check_invariants`] from the scale of the network.
fn check(network: &Network) {
    let scale = |conductance: bool| {
        network
            .elements()
            .iter()
            .filter(|e| {
                matches!(
                    (conductance, e.kind),
                    (true, Kind::Conductance(_)) | (false, Kind::Capacitance(_))
                )
            })
            .map(|e| e.kind.value())
            .fold(0.0, f64::max)
    };
    check_invariants(network, 1e-12 * scale(true), 1e-12 * scale(false));
}

#[test]
fn wire_delay_is_rc_over_2_at_the_open_end_and_3rc_over_8_at_the_midpoint() {
    // The wire is driven at `w_in` and open at `w_out`, in `N` cells of one
    // row, with panel columns of the cell width (`ratio` 1, aligned) or two
    // cells to three columns (`ratio` 1.5, offset). `R` is the resistance
    // of the extraction and `C` the capacitance to ground of the solve, so
    // `R C / 2` at `w_out` and `3 R C / 8` at the midpoint are the delays
    // of the distributed line. The rows printed here are the table of the
    // module documentation of `pex::rc`.
    //
    // An aligned mesh is mirror-symmetric, so the open end is at `R C / 2`
    // within 1e-9 at every refinement. The cell nearest the midpoint is
    // the middle one for odd `N` and half a cell short of it for even `N`:
    // its delay is within 10 % of `3 R C / 8` from five cells on, where
    // `R C / 4`, the delay of half the capacitance at either end, is 33 %
    // away, and further off below. Offset columns put the panels off the
    // cell centres: the open end is within 5 % from ten cells on.
    const LENGTH: f64 = 100.0;
    const ROWS: [(usize, f64); 12] = [
        (1, 1.0),
        (2, 1.0),
        (4, 1.0),
        (5, 1.0),
        (10, 1.0),
        (20, 1.0),
        (25, 1.0),
        (50, 1.0),
        (4, 1.5),
        (10, 1.5),
        (20, 1.5),
        (50, 1.5),
    ];
    for surface in [
        SurfaceConvention::FiniteThickness,
        SurfaceConvention::ThinSheet,
    ] {
        for &(n, ratio) in &ROWS {
            let cell = LENGTH / n as f64;
            let wire = wire_network(LENGTH, cell, cell / ratio, surface);
            let network = &wire.extraction.network;
            check(network);
            assert_eq!(wire.extraction.nets[0].cells.len(), n, "{n} cells");
            let r = wire.sheet.effective_resistance_at(0, 1);
            let c: f64 = wire.maxwell.matrix[0].iter().sum();
            let far = wire.extraction.nets[0].terminals[1];
            let (middle, offset) = midpoint_node(&wire, LENGTH);
            let end = delay_error(&wire, far, r * c / 2.0);
            let mid = delay_error(&wire, middle, 3.0 * r * c / 8.0);
            eprintln!(
                "{surface:?} N={n} {}: {} panels, midpoint cell {offset:.0} off: \
                 open end {end:+.1e}, midpoint {mid:+.1e}",
                if ratio == 1.0 { "aligned" } else { "offset" },
                wire.panels.panels.len(),
            );
            if ratio == 1.0 {
                assert!(end.abs() <= 1e-9, "{surface:?} N={n}: open end {end:+e}");
            } else if n >= 10 {
                assert!(end.abs() <= 0.05, "{surface:?} N={n}: open end {end:+e}");
            }
            if n >= 5 {
                assert!(mid.abs() <= 0.10, "{surface:?} N={n}: midpoint {mid:+e}");
            } else {
                assert!(mid.abs() > 0.10, "{surface:?} N={n}: midpoint {mid:+e}");
            }
        }
    }
}

/// The two wires of the crosstalk cases: an aggressor `a` with its bottom
/// edge at `y = 0` and a victim `v` 0.5 µm away, as thin sheets, in `n`
/// cells of one row.
fn pair(n: usize) -> (Sheet, Sheet, PanelMesh, Maxwell, Extraction) {
    let length = 100.0;
    let cell = length / n as f64;
    let aggressor = net("a", 0.0, length, cell);
    let victim = net("v", 1.5, length, cell);
    let (panels, maxwell) = solved(
        vec![
            shape("a", rect(0.0, 0.0, length, 1.0)),
            shape("v", rect(0.0, 1.5, length, 2.5)),
        ],
        cell,
        SurfaceConvention::ThinSheet,
    );
    let extraction = extract(
        &[
            Net {
                conductor: "a",
                sheet: &aggressor,
            },
            Net {
                conductor: "v",
                sheet: &victim,
            },
        ],
        &panels,
        &maxwell,
        DBU_UM,
    )
    .unwrap();
    (aggressor, victim, panels, maxwell, extraction)
}

#[test]
fn the_network_sums_to_the_maxwell_matrix_and_keeps_the_dc_resistance() {
    let (aggressor, victim, _, maxwell, extraction) = pair(10);
    let network = &extraction.network;
    check(network);
    assert_eq!(network.nodes().len(), 24);
    assert_eq!(extraction.nets[0].cells, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]);
    assert_eq!(extraction.nets[0].terminals, [10, 11]);
    assert_eq!(
        extraction.nets[1].cells,
        [12, 13, 14, 15, 16, 17, 18, 19, 20, 21]
    );
    assert_eq!(extraction.nets[1].terminals, [22, 23]);
    for net in &extraction.nets {
        assert!(net.cells.iter().all(|&k| !network.nodes()[k].keep));
        assert!(net.terminals.iter().all(|&k| network.nodes()[k].keep));
    }

    // Summed over the nodes of each net, the capacitances are the Maxwell
    // matrix.
    let cap = capacitance(network);
    let scale = maxwell
        .matrix
        .iter()
        .flatten()
        .fold(0.0f64, |m, &c| m.max(c.abs()));
    let nets = [nodes_of(&extraction, &[0]), nodes_of(&extraction, &[1])];
    for (i, rows) in nets.iter().enumerate() {
        for (j, columns) in nets.iter().enumerate() {
            let lumped: f64 = rows
                .iter()
                .map(|&k| columns.iter().map(|&m| cap[k][m]).sum::<f64>())
                .sum();
            let expected = maxwell.matrix[i][j];
            assert!(
                (lumped - expected).abs() <= 1e-9 * scale,
                "({i}, {j}): {lumped:e} F against {expected:e} F"
            );
        }
    }

    // At direct current the terminals of each net draw what the resistance
    // extraction says, the other net floating as it only couples.
    let g = conductance(network);
    for (net, sheet) in [(0, &aggressor), (1, &victim)] {
        let terminals = &extraction.nets[net].terminals;
        let cells = &extraction.nets[net].cells;
        let matrix: Vec<Vec<f64>> = cells
            .iter()
            .map(|&k| cells.iter().map(|&m| g[k][m]).collect())
            .collect();
        let largest = (0..2)
            .map(|t| sheet.conductance_at(t, t))
            .fold(0.0, f64::max);
        for excited in 0..2 {
            let voltage = |t: usize| if t == excited { 1.0 } else { 0.0 };
            let rhs: Vec<f64> = cells
                .iter()
                .map(|&k| -(0..2).map(|t| g[k][terminals[t]] * voltage(t)).sum::<f64>())
                .collect();
            let x = solve_dense(&matrix, &rhs);
            for (t, &node) in terminals.iter().enumerate() {
                let current: f64 = g[node][node] * voltage(t)
                    + x.iter()
                        .zip(cells)
                        .map(|(&potential, &k)| g[node][k] * potential)
                        .sum::<f64>();
                let expected: f64 = (0..2)
                    .map(|s| sheet.conductance_at(t, s) * voltage(s))
                    .sum();
                assert!(
                    (current - expected).abs() <= 1e-9 * largest,
                    "net {net}, terminal {t}, excitation {excited}: {current:e} A against \
                     {expected:e} A"
                );
            }
            if excited == 0 {
                let current: f64 = g[terminals[0]][terminals[0]]
                    + x.iter()
                        .zip(cells)
                        .map(|(&potential, &k)| g[terminals[0]][k] * potential)
                        .sum::<f64>();
                let r = 1.0 / current;
                let expected = sheet.effective_resistance_at(0, 1);
                assert!(
                    (r - expected).abs() <= 1e-9 * expected,
                    "net {net}: {r} ohm against {expected} ohm"
                );
            }
        }
    }
}

#[test]
fn the_network_does_not_depend_on_the_order_of_the_nets() {
    // The victim listed before the aggressor, against the order of the
    // conductors of the panel mesh: the nodes of the nets change places and
    // every element is the one of the other order, between the same names.
    let (aggressor, victim, panels, maxwell, extraction) = pair(10);
    assert_eq!(panels.conductors, ["a", "v"]);
    let swapped = extract(
        &[
            Net {
                conductor: "v",
                sheet: &victim,
            },
            Net {
                conductor: "a",
                sheet: &aggressor,
            },
        ],
        &panels,
        &maxwell,
        DBU_UM,
    )
    .unwrap();
    check(&swapped.network);
    let names = |extraction: &Extraction, net: usize| {
        nodes_of(extraction, &[net])
            .into_iter()
            .map(|k| extraction.network.nodes()[k].name.clone())
            .collect::<Vec<_>>()
    };
    assert_eq!(names(&swapped, 0), names(&extraction, 1));
    assert_eq!(names(&swapped, 1), names(&extraction, 0));
    let elements = |network: &Network| {
        network
            .elements()
            .iter()
            .map(|e| {
                let capacitance = matches!(e.kind, Kind::Capacitance(_));
                let mut ends = [Some(e.a.clone()), e.b.clone()];
                ends.sort();
                ((capacitance, ends), e.kind.value())
            })
            .collect::<std::collections::BTreeMap<_, _>>()
    };
    let (expected, actual) = (elements(&extraction.network), elements(&swapped.network));
    assert_eq!(expected.len(), extraction.network.elements().len());
    assert_eq!(actual.len(), swapped.network.elements().len());
    assert!(actual.keys().eq(expected.keys()));
    for (key, &value) in &expected {
        assert!(
            (actual[key] - value).abs() <= 1e-9 * value,
            "{key:?}: {:e} against {value:e}",
            actual[key]
        );
    }
}

#[test]
fn the_capacitance_of_a_contact_rectangle_lands_on_its_terminal() {
    // The thick wire carries 10 µm deep full-width contact rectangles at
    // its ends. Their metal is the two terminal nodes, so the panels over
    // each rectangle charge its terminal and the rest is spread over the
    // eight cells between, a tenth of the capacitance each to within a
    // percent, and the sums are still the matrix. The open end is at
    // `R C / 2` within 2 %: the contact metal charges without delay at the
    // driven end and through the whole wire at the other.
    let length = 100.0;
    let sheet = sheet_of(
        &Conductor {
            sheet_resistance: R_SQ,
            outline: rect(0.0, 0.0, length, 1.0),
            holes: Vec::new(),
            terminals: vec![
                Terminal::rect("w_in", Point::new(0, 0), Point::new(dbu(10.0), dbu(1.0))),
                Terminal::rect(
                    "w_out",
                    Point::new(dbu(90.0), 0),
                    Point::new(dbu(length), dbu(1.0)),
                ),
            ],
        },
        &MeshControl {
            max_cell: dbu(10.0) as f64,
            regions: Vec::new(),
        },
        &Solver::default(),
    )
    .unwrap();
    assert_eq!(sheet.diagnostics.unknowns, 8);
    let (panels, maxwell) = solved(
        vec![shape("w", rect(0.0, 0.0, length, 1.0))],
        10.0,
        SurfaceConvention::FiniteThickness,
    );
    let extraction = extract(
        &[Net {
            conductor: "w",
            sheet: &sheet,
        }],
        &panels,
        &maxwell,
        DBU_UM,
    )
    .unwrap();
    let network = &extraction.network;
    check(network);
    assert_eq!(extraction.nets[0].cells, [0, 1, 2, 3, 4, 5, 6, 7]);
    assert_eq!(extraction.nets[0].terminals, [8, 9]);
    let ground = |name: &str| {
        network
            .elements()
            .iter()
            .filter(|e| e.a == name && e.b.is_none())
            .map(|e| e.kind.value())
            .sum::<f64>()
    };
    let c = maxwell.matrix[0][0];
    let total: f64 = network
        .elements()
        .iter()
        .filter(|e| e.b.is_none())
        .map(|e| e.kind.value())
        .sum();
    assert!((total - c).abs() <= 1e-9 * c, "{total:e} F against {c:e} F");
    for name in (0..8)
        .map(|k| format!("w:{k}"))
        .chain(["w_in".into(), "w_out".into()])
    {
        let share = ground(&name) / c;
        eprintln!("{name}: {share:.4} of the capacitance");
        assert!(share > 0.07 && share < 0.13, "{name}: {share}");
    }
    let r = sheet.effective_resistance_at(0, 1);
    let far = extraction.nets[0].terminals[1];
    let wire = Wire {
        sheet,
        panels,
        maxwell,
        extraction,
    };
    let end = delay_error(&wire, far, r * c / 2.0);
    eprintln!("open end {end:+.3e}");
    assert!(end.abs() <= 0.02, "open end {end:+e}");
}

#[test]
fn reduction_keeps_the_elmore_delay_at_every_kept_node() {
    // The wire alone, then the two nets: `a_in` drives the aggressor with
    // the victim held quiet, and `v_in` the victim with the aggressor
    // quiet. The threshold is one and a half times the smallest time
    // constant of a cell, so at least one cell goes and every node that
    // stays sees the same first moment within 1e-9.
    let wire = wire_network(100.0, 5.0, 5.0, SurfaceConvention::FiniteThickness);
    let driver = wire.extraction.nets[0].terminals[0];
    keep_delays(&wire.extraction.network, driver, &[]);
    let (_, _, _, _, extraction) = pair(20);
    let aggressor = nodes_of(&extraction, &[0]);
    let victim = nodes_of(&extraction, &[1]);
    keep_delays(
        &extraction.network,
        extraction.nets[0].terminals[0],
        &victim,
    );
    keep_delays(
        &extraction.network,
        extraction.nets[1].terminals[0],
        &aggressor,
    );
}

/// Reduces `network` with a threshold of one and a half times its smallest
/// time constant and checks that at least one node went, and that the
/// Elmore delay at every node that stays, for a step at `driver` with the
/// nodes `quiet` held at zero, is the same within 1e-9.
fn keep_delays(network: &Network, driver: usize, quiet: &[usize]) {
    let n = network.nodes().len();
    let mut smallest = f64::INFINITY;
    for k in 0..n {
        if quiet.contains(&k) || k == driver {
            continue;
        }
        let (c, g): (f64, f64) = network
            .elements()
            .iter()
            .filter(|e| {
                e.a == network.nodes()[k].name
                    || e.b.as_deref() == Some(network.nodes()[k].name.as_str())
            })
            .fold((0.0, 0.0), |(c, g), e| match e.kind {
                Kind::Capacitance(value) => (c + value, g),
                Kind::Conductance(value) => (c, g + value),
            });
        if c > 0.0 && g > 0.0 {
            smallest = smallest.min(c / g);
        }
    }
    let threshold = 1.5 * smallest;
    let reduction = network.reduce(threshold).unwrap();
    let eliminated = reduction.report.eliminated.len();
    assert!(eliminated >= 1, "nothing was eliminated at {threshold:e} s");
    assert!(eliminated < n, "everything was eliminated");
    check(&reduction.network);
    let before = elmore(network, driver, quiet);
    let name_of = |k: usize| network.nodes()[k].name.as_str();
    let after = elmore(
        &reduction.network,
        index(&reduction.network, name_of(driver)),
        &quiet
            .iter()
            .filter_map(|&k| {
                reduction
                    .network
                    .nodes()
                    .iter()
                    .position(|node| node.name == name_of(k))
            })
            .collect::<Vec<_>>(),
    );
    let kept = reduction
        .network
        .nodes()
        .iter()
        .map(|node| node.name.as_str())
        .collect::<Vec<_>>();
    assert_eq!(kept.len(), n - eliminated);
    for (k, node) in network.nodes().iter().enumerate() {
        if quiet.contains(&k) {
            continue;
        }
        if let Some(position) = kept.iter().position(|name| *name == node.name) {
            assert!(
                (after[position] - before[k]).abs()
                    <= 1e-9 * before[k].abs().max(f64::MIN_POSITIVE),
                "{}: {} s after, {} s before",
                node.name,
                after[position],
                before[k]
            );
        }
    }
    eprintln!(
        "{} nodes -> {}, {} eliminated at {threshold:e} s",
        n,
        reduction.network.nodes().len(),
        eliminated
    );
}

#[test]
fn capacitance_lumped_on_one_terminal_fails_the_elmore_delay() {
    // The same resistances and the same capacitance to ground, all of it
    // at one terminal: the open end sees no delay when it is the driven
    // terminal and the whole `R C` when it is the other one, and the
    // midpoint `R C / 2` or nothing, where `3 R C / 8` is 33 % below the
    // first. The wire has 25 cells, so its middle cell is at the midpoint,
    // and passes the test the two lumped ones fail.
    let wire = wire_network(100.0, 4.0, 4.0, SurfaceConvention::FiniteThickness);
    let network = &wire.extraction.network;
    let r = wire.sheet.effective_resistance_at(0, 1);
    let c = wire.maxwell.matrix[0][0];
    let (driver, far) = (
        wire.extraction.nets[0].terminals[0],
        wire.extraction.nets[0].terminals[1],
    );
    let middle = midpoint_node(&wire, 100.0).0;
    let delays = elmore(network, driver, &[]);
    assert!((delays[far] / (r * c / 2.0) - 1.0).abs() <= 1e-9);
    assert!((delays[middle] / (3.0 * r * c / 8.0) - 1.0).abs() <= 0.02);
    for (terminal, expected_end, expected_mid) in [(driver, 0.0, 0.0), (far, 1.0, 0.5)] {
        let name = &network.nodes()[terminal].name;
        let elements: Vec<Element> = network
            .elements()
            .iter()
            .map(|element| match element.kind {
                Kind::Capacitance(value) => Element::capacitance(name, None, value),
                Kind::Conductance(_) => element.clone(),
            })
            .collect();
        let lumped = Network::new(network.nodes().to_vec(), elements).unwrap();
        check(&lumped);
        let delays = elmore(&lumped, driver, &[]);
        let end = delays[far] / (r * c) - expected_end;
        let mid = delays[middle] / (r * c) - expected_mid;
        eprintln!(
            "all capacitance at {name}: open end {:+.3} of R C, midpoint {:+.3} of R C",
            delays[far] / (r * c),
            delays[middle] / (r * c)
        );
        assert!(end.abs() < 1e-9, "{end:e}");
        assert!(mid.abs() < 1e-9, "{mid:e}");
        assert!((delays[far] / (r * c / 2.0) - 1.0).abs() > 0.5);
        assert!((delays[middle] / (3.0 * r * c / 8.0) - 1.0).abs() > 0.3);
    }
}

/// A SPICE deck of `network`: a voltage source stepping `a_in` from 0 to
/// 1 V in 1 ps at 10 ps, every element as a resistor or a capacitor card,
/// and a transient analysis of 100 ps, whose far end of the aggressor and
/// both ends of the victim are written to `raw`.
fn deck(network: &Network, raw: &Path) -> String {
    let mut deck =
        String::from("* pex::rc acceptance test\nVin a_in 0 PULSE(0 1 10p 1p 1p 400p 1n)\n");
    for (i, element) in network.elements().iter().enumerate() {
        let b = element.b.as_deref().unwrap_or("0");
        match element.kind {
            Kind::Conductance(g) => writeln!(deck, "R{i} {} {b} {}", element.a, 1.0 / g).unwrap(),
            Kind::Capacitance(c) => writeln!(deck, "C{i} {} {b} {c}", element.a).unwrap(),
        }
    }
    write!(
        deck,
        ".tran 0.02p 100p\n.control\nrun\nset filetype=ascii\nwrite {} v(a_out) v(v_in) v(v_out)\n.endc\n.end\n",
        raw.display()
    )
    .unwrap();
    deck
}

/// The transient ngspice ran on the deck of `network`: for each time in
/// seconds, the voltages `[v(a_out), v(v_in), v(v_out)]`.
fn ngspice_tran(network: &Network) -> Vec<(f64, [f64; 3])> {
    let text = ngspice_raw(|raw| deck(network, raw));
    assert!(text.contains("Flags: real\n"), "{text}");
    let count: usize = text
        .split_once("No. Variables: ")
        .expect("no variable count")
        .1
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert_eq!(count, 4, "{text}");
    let tokens: Vec<&str> = text
        .split_once("Values:\n")
        .expect("no Values section")
        .1
        .split_whitespace()
        .collect();
    // Each point is its index and then one value a variable.
    assert_eq!(tokens.len() % (count + 1), 0, "{text}");
    tokens
        .chunks(count + 1)
        .map(|point| {
            let v: Vec<f64> = point[1..].iter().map(|t| t.parse().unwrap()).collect();
            (v[0], [v[1], v[2], v[3]])
        })
        .collect()
}

#[test]
fn ngspice_two_net_noise_and_delay_of_the_full_and_the_reduced_network() {
    // ngspice runs the aggressor and the victim of a step on `a_in`, 1 V
    // in 1 ps at 10 ps, with the other three ends open, as the full
    // network of 44 nodes and as its reduction at a threshold of 1e-13 s,
    // which leaves the four terminals and four cells of each net. The
    // victim's peak noise at either end and the 50 % delay of the far end
    // of the aggressor are recorded for both: the reduction repeats the
    // peak within 1e-6 and the delay within 1e-4. Skipped without ngspice
    // on `PATH`.
    if !ngspice_on_path() {
        eprintln!("skipped: ngspice is not on PATH");
        return;
    }
    let (_, _, _, _, extraction) = pair(20);
    let full = &extraction.network;
    let reduction = full.reduce(1e-13).unwrap();
    assert_eq!(reduction.report.eliminated.len(), 32);
    assert_eq!(reduction.network.nodes().len(), 12);
    check(&reduction.network);
    let measure = |network: &Network| {
        let points = ngspice_tran(network);
        let peak = |k: usize| points.iter().map(|p| p.1[k]).fold(0.0f64, f64::max);
        let crossing = |k: usize, level: f64| {
            points
                .windows(2)
                .find(|w| w[0].1[k] < level && w[1].1[k] >= level)
                .map(|w| w[0].0 + (level - w[0].1[k]) / (w[1].1[k] - w[0].1[k]) * (w[1].0 - w[0].0))
                .unwrap_or_else(|| panic!("no crossing of {level} V"))
        };
        [peak(1), peak(2), crossing(0, 0.5)]
    };
    let whole = measure(full);
    let reduced = measure(&reduction.network);
    for (label, measured, nodes, elements) in [
        ("full", whole, full.nodes().len(), full.elements().len()),
        (
            "reduced",
            reduced,
            reduction.network.nodes().len(),
            reduction.network.elements().len(),
        ),
    ] {
        eprintln!(
            "{label}: {nodes} nodes, {elements} elements: peak noise at v_in {:.6} V, at v_out \
             {:.6} V; 50 % delay at a_out {:.5} ps",
            measured[0],
            measured[1],
            measured[2] * 1e12
        );
    }
    for k in 0..3 {
        let tolerance = if k < 2 { 1e-6 } else { 1e-4 };
        assert!(
            (reduced[k] - whole[k]).abs() <= tolerance * whole[k],
            "{k}: {reduced:?} against {whole:?}"
        );
    }
}

#[test]
fn faults_are_refused() {
    let (aggressor, victim, panels, maxwell, _) = pair(10);
    let nets = [
        Net {
            conductor: "a",
            sheet: &aggressor,
        },
        Net {
            conductor: "v",
            sheet: &victim,
        },
    ];
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        match extract(&nets, &panels, &maxwell, bad).unwrap_err() {
            Error::InvalidDatabaseUnit(unit) => {
                assert!(unit == bad || (bad.is_nan() && unit.is_nan()), "{unit}")
            }
            error => panic!("{error:?}"),
        }
    }

    // A conductor of the solve that is no net is held quiet: with the
    // victim at zero volts the aggressor charges its self-capacitance, the
    // diagonal entry, and no element couples two nodes.
    let alone = extract(&nets[..1], &panels, &maxwell, DBU_UM).unwrap();
    let ground: f64 = alone
        .network
        .elements()
        .iter()
        .filter(|e| e.b.is_none())
        .map(|e| e.kind.value())
        .sum();
    let self_capacitance = maxwell.matrix[0][0];
    assert!((ground - self_capacitance).abs() <= 1e-9 * self_capacitance);
    assert!(alone
        .network
        .elements()
        .iter()
        .all(|e| e.b.is_some() == matches!(e.kind, Kind::Conductance(_))));

    assert_eq!(
        extract(
            &[Net {
                conductor: "x",
                sheet: &aggressor
            }],
            &panels,
            &maxwell,
            DBU_UM
        )
        .unwrap_err(),
        Error::UnknownConductor {
            net: 0,
            conductor: "x".into()
        }
    );
    assert_eq!(
        extract(
            &[
                nets[0],
                Net {
                    conductor: "a",
                    sheet: &victim
                }
            ],
            &panels,
            &maxwell,
            DBU_UM
        )
        .unwrap_err(),
        Error::RepeatedConductor { net: 1, first: 0 }
    );

    // A solve of another mesh, or with a value that is not finite.
    let mut other = maxwell.clone();
    other.conductors = vec!["a".into()];
    assert_eq!(
        extract(&nets, &panels, &other, DBU_UM).unwrap_err(),
        Error::SolveMismatch
    );
    let mut other = maxwell.clone();
    other.charges[0].pop();
    assert_eq!(
        extract(&nets, &panels, &other, DBU_UM).unwrap_err(),
        Error::SolveMismatch
    );
    let mut other = maxwell.clone();
    other.matrix[0][0] = f64::NAN;
    assert_eq!(
        extract(&nets, &panels, &other, DBU_UM).unwrap_err(),
        Error::SolveMismatch
    );

    // A sheet shorter than its shape, and a drawing unit that is not the
    // one the panels were cut in: the panels are off the sheet.
    let short = net("a", 0.0, 90.0, 10.0);
    assert!(matches!(
        extract(
            &[Net {
                conductor: "a",
                sheet: &short
            }],
            &panels,
            &maxwell,
            DBU_UM
        ),
        Err(Error::PanelOffSheet { panel: 9 })
    ));
    assert!(matches!(
        extract(&nets, &panels, &maxwell, 0.002),
        Err(Error::PanelOffSheet { .. })
    ));

    // Thick wires side by side: the wall on the far side of a wire carries
    // a positive charge when the other wire is at one volt, and the first
    // panel of the south wall of the aggressor, panel 20, has a negative
    // share.
    let (thick, solve_thick) = solved(
        vec![
            shape("a", rect(0.0, 0.0, 100.0, 1.0)),
            shape("v", rect(0.0, 1.5, 100.0, 2.5)),
        ],
        10.0,
        SurfaceConvention::FiniteThickness,
    );
    let error = extract(&nets, &thick, &solve_thick, DBU_UM).unwrap_err();
    eprintln!("{error}");
    assert!(matches!(
        error,
        Error::NegativeShare {
            panel: 20,
            other: Some(ref other),
            ..
        } if other == "v"
    ));

    // A terminal name that repeats across the nets.
    let mut conductor = wire("v", 1.5, 100.0);
    conductor.terminals[0].name = "a_in".into();
    let renamed = sheet_of(
        &conductor,
        &MeshControl {
            max_cell: dbu(10.0) as f64,
            regions: Vec::new(),
        },
        &Solver::default(),
    )
    .unwrap();
    let error = extract(
        &[
            nets[0],
            Net {
                conductor: "v",
                sheet: &renamed,
            },
        ],
        &panels,
        &maxwell,
        DBU_UM,
    )
    .unwrap_err();
    assert_eq!(
        error,
        Error::Network(pex::reduce::Error::DuplicateNode {
            index: 22,
            first: 10
        })
    );
    for error in [
        Error::InvalidDatabaseUnit(0.0),
        Error::SolveMismatch,
        Error::UnknownConductor {
            net: 0,
            conductor: "x".into(),
        },
        Error::RepeatedConductor { net: 1, first: 0 },
        Error::PanelOffSheet { panel: 7 },
        Error::NegativeShare {
            panel: 3,
            other: None,
            value: -1e-18,
            tolerance: 1e-26,
        },
        Error::NegativeShare {
            panel: 3,
            other: Some("v".into()),
            value: -1e-18,
            tolerance: 1e-26,
        },
        error,
    ] {
        let message = error.to_string();
        assert!(!message.is_empty(), "{message}");
    }
}

#[test]
fn a_tapered_wire_locates_its_panels_along_its_sloped_edges() {
    // A trapezoid 100 µm long, 1 µm wide at `w_in` and 4 µm at `w_out`, as
    // a thick conductor in 2.5 µm cells: both long edges slope, so the
    // cells under them are clipped polygons and the wall panels along them
    // have their centroids on the sloped outline. With panels of at most
    // 1.25 µm every panel is located and every cell charges, the
    // capacitances sum to the matrix, and the direct current is that of
    // the resistance extraction.
    let p = Point::new;
    let outline = vec![
        p(0, 0),
        p(dbu(100.0), 0),
        p(dbu(100.0), dbu(4.0)),
        p(0, dbu(1.0)),
    ];
    let conductor = Conductor {
        sheet_resistance: R_SQ,
        outline: outline.clone(),
        holes: Vec::new(),
        terminals: vec![
            Terminal::edge("w_in", p(0, 0), p(0, dbu(1.0))),
            Terminal::edge("w_out", p(dbu(100.0), dbu(4.0)), p(dbu(100.0), 0)),
        ],
    };
    let sheet = sheet_of(
        &conductor,
        &MeshControl {
            max_cell: dbu(2.5) as f64,
            regions: Vec::new(),
        },
        &Solver::default(),
    )
    .unwrap();
    let (panels, maxwell) = solved(
        vec![shape("w", outline)],
        1.25,
        SurfaceConvention::FiniteThickness,
    );
    let extraction = extract(
        &[Net {
            conductor: "w",
            sheet: &sheet,
        }],
        &panels,
        &maxwell,
        DBU_UM,
    )
    .unwrap();
    let network = &extraction.network;
    check(network);
    let cells = &extraction.nets[0].cells;
    let charging = cells
        .iter()
        .filter(|&&k| {
            network.elements().iter().any(|e| {
                e.a == network.nodes()[k].name
                    && e.b.is_none()
                    && matches!(e.kind, Kind::Capacitance(_))
            })
        })
        .count();
    eprintln!(
        "{} panels on {} cells, {} of them charging",
        panels.panels.len(),
        cells.len(),
        charging
    );
    assert_eq!(charging, cells.len());
    assert_eq!(panels.panels.len(), 568);
    let ground: f64 = network
        .elements()
        .iter()
        .filter(|e| e.b.is_none())
        .map(|e| e.kind.value())
        .sum();
    assert!((ground - maxwell.matrix[0][0]).abs() <= 1e-9 * maxwell.matrix[0][0]);
    let g = conductance(network);
    let near = extraction.nets[0].terminals[0];
    let matrix: Vec<Vec<f64>> = cells
        .iter()
        .map(|&k| cells.iter().map(|&m| g[k][m]).collect())
        .collect();
    let x = solve_dense(
        &matrix,
        &cells.iter().map(|&k| -g[k][near]).collect::<Vec<_>>(),
    );
    let current: f64 = g[near][near]
        + x.iter()
            .zip(cells)
            .map(|(&potential, &k)| g[near][k] * potential)
            .sum::<f64>();
    let expected = sheet.effective_resistance_at(0, 1);
    assert!(((1.0 / current) - expected).abs() <= 1e-9 * expected);
}
