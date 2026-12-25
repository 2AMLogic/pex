//! Acceptance tests for `pex::rc`, the distributed RC network joined from
//! a resistance mesh per net and one capacitance solve of the same shapes.
//!
//! Every length is a micrometre, drawn in a database unit of 1 nm. The
//! conductances are in siemens, the capacitances in farads and the delays
//! in seconds. Every matrix here is built from the elements of a network
//! by this crate's own code, independently of the extraction. A wire is
//! 100 by 1 µm, 0.3 µm thick, of 10 ohm per square, 0.5 µm over a ground
//! plane in a dielectric of 3.9: 1 kohm, and 17 fF as a thick conductor
//! and 12 fF as a thin sheet, so its Elmore delay at the open end is
//! 8 or 6 ps.

use std::fmt::Write as _;
use std::path::Path;
use std::sync::OnceLock;

mod common;

#[path = "common/network.rs"]
mod network;

use common::{ngspice_on_path, ngspice_raw, parse_raw, Raw};
use network::{capacitance, check_invariants, conductance, index, solve_dense};
use pex::capacitance::{
    mesh as cut_panels, solve, Boundary, Geometry, Maxwell, Medium,
    MeshControl as PanelMeshControl, PanelMesh, Shape, SolveControl, SurfaceConvention,
};
use pex::rc::{extract, Error, Extraction, Net, NetNodes};
use pex::reduce::{Element, Kind, Network};
use pex::resistance::{
    extract as sheet_of, Conductor, Extraction as Sheet, MeshControl, Point, Solver, Terminal,
};
use pex::stackup::Stackup;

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
fn solved(
    shapes: Vec<Shape>,
    edge: f64,
    edge_grading: u32,
    surface: SurfaceConvention,
) -> (PanelMesh, Maxwell) {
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
            edge_grading,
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
        0,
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
    let cell = 100.0 / n as f64;
    let (a, v, panels, maxwell) = wires(100.0, 0.5, cell, cell, 0, SurfaceConvention::ThinSheet);
    let extraction = extract(&pair_nets(&a, &v), &panels, &maxwell, DBU_UM).unwrap();
    (a, v, panels, maxwell, extraction)
}

fn wires(
    length: f64,
    gap: f64,
    cell: f64,
    edge: f64,
    edge_grading: u32,
    surface: SurfaceConvention,
) -> (Sheet, Sheet, PanelMesh, Maxwell) {
    let aggressor = net("a", 0.0, length, cell);
    let victim = net("v", 1.0 + gap, length, cell);
    let (panels, maxwell) = solved(
        vec![
            shape("a", rect(0.0, 0.0, length, 1.0)),
            shape("v", rect(0.0, 1.0 + gap, length, 2.0 + gap)),
        ],
        edge,
        edge_grading,
        surface,
    );
    (aggressor, victim, panels, maxwell)
}

fn pair_nets<'a>(aggressor: &'a Sheet, victim: &'a Sheet) -> [Net<'a>; 2] {
    [
        Net {
            conductor: "a",
            sheet: aggressor,
        },
        Net {
            conductor: "v",
            sheet: victim,
        },
    ]
}

fn maxwell_tolerance(maxwell: &Maxwell) -> f64 {
    1e-9 * maxwell
        .matrix
        .iter()
        .flatten()
        .fold(0.0f64, |m, &c| m.max(c.abs()))
}

/// Sum the nodal matrix over the two nets and compare all four entries.
fn check_maxwell(extraction: &Extraction, maxwell: &Maxwell) {
    check(&extraction.network);
    let cap = capacitance(&extraction.network);
    let tolerance = maxwell_tolerance(maxwell);
    let nets = [nodes_of(extraction, &[0]), nodes_of(extraction, &[1])];
    for (i, rows) in nets.iter().enumerate() {
        for (j, columns) in nets.iter().enumerate() {
            let lumped: f64 = rows
                .iter()
                .map(|&k| columns.iter().map(|&m| cap[k][m]).sum::<f64>())
                .sum();
            let expected = maxwell.matrix[i][j];
            assert!(
                (lumped - expected).abs() <= tolerance,
                "({i}, {j}): {lumped:e} F against {expected:e} F"
            );
        }
    }
}

#[test]
fn thick_wires_sum_to_the_maxwell_matrix() {
    // One cell across at three gaps, then two cells across with panels
    // matching the cells, then panels graded towards the conductor edges.
    for (length, gap, edge, grading, cells) in [
        (100.0, 0.5, 10.0, 0, 10),
        (100.0, 0.2, 10.0, 0, 10),
        (100.0, 2.0, 10.0, 0, 10),
        (10.0, 0.5, 0.5, 0, 40),
        (100.0, 0.5, 10.0, 2, 10),
    ] {
        let (a, v, panels, maxwell) = wires(
            length,
            gap,
            edge,
            edge,
            grading,
            SurfaceConvention::FiniteThickness,
        );
        let extraction = extract(&pair_nets(&a, &v), &panels, &maxwell, DBU_UM).unwrap();
        assert!(extraction.nets.iter().all(|net| net.cells.len() == cells));
        check_maxwell(&extraction, &maxwell);
    }
}

#[test]
fn clamping_negative_panel_shares_overstates_the_coupling_of_thick_wires() {
    // With the victim at one volt, panel 20 of the aggressor carries a
    // positive charge. Dropping such panels would fail the same sum test.
    let (_, _, panels, maxwell) = wires(
        100.0,
        0.5,
        10.0,
        10.0,
        0,
        SurfaceConvention::FiniteThickness,
    );
    assert!(maxwell.charges[1][20] > 0.0);
    let clamped: f64 = panels
        .panels
        .iter()
        .enumerate()
        .filter(|(_, panel)| panel.conductor == 0)
        .map(|(p, _)| (-maxwell.charges[1][p]).max(0.0))
        .sum();
    let expected = -maxwell.matrix[0][1];
    assert!(clamped - expected > maxwell_tolerance(&maxwell));
}

#[test]
fn thick_wires_with_cells_finer_than_panels_can_leave_a_negative_node_sum() {
    let (a, v, panels, maxwell) = wires(10.0, 0.5, 0.5, 1.0, 0, SurfaceConvention::FiniteThickness);
    let error = extract(&pair_nets(&a, &v), &panels, &maxwell, DBU_UM).unwrap_err();
    eprintln!("{error}");
    assert!(matches!(
        error,
        Error::NegativeShare { node, other: Some(other), value, tolerance }
            if node == "a:1" && other == "v" && value < -tolerance
    ));
    // Match only the aggressor to the panels. The victim still has a
    // negative sum, even though it only supplies the weights in (2).
    let coarse = net("a", 0.0, 10.0, 1.0);
    let error = extract(&pair_nets(&coarse, &v), &panels, &maxwell, DBU_UM).unwrap_err();
    eprintln!("{error}");
    assert!(matches!(
        error,
        Error::NegativeShare { node, other: Some(other), value, tolerance }
            if node.starts_with("v:") && other == "a" && value < -tolerance
    ));
}

#[test]
fn ground_shares_round_per_panel_and_check_the_sum_at_the_node() {
    // Two thin panels on one node. Substitute charges to exercise the
    // rounding boundary independently of the field solve.
    let wire = wire_network(10.0, 10.0, 5.0, SurfaceConvention::ThinSheet);
    let nets = [Net {
        conductor: "w",
        sheet: &wire.sheet,
    }];
    let c = wire.maxwell.matrix[0][0];
    let floor = 1e-12 * c;
    let with_charges = |charges: [f64; 2]| {
        let mut maxwell = wire.maxwell.clone();
        maxwell.charges[0].copy_from_slice(&charges);
        extract(&nets, &wire.panels, &maxwell, DBU_UM)
    };
    let reference = with_charges([0.0, c]).unwrap();
    assert_eq!(with_charges([-floor, c]).unwrap(), reference);
    assert_eq!(with_charges([-c, 2.0 * c]).unwrap(), reference);
    assert_eq!(
        with_charges([-2.0 * c, c]).unwrap_err(),
        Error::NegativeShare {
            node: "w:0".into(),
            other: None,
            value: -c,
            tolerance: floor
        }
    );
}

#[test]
fn the_network_sums_to_the_maxwell_matrix_and_keeps_the_dc_resistance() {
    let (aggressor, victim, _, maxwell, extraction) = pair(10);
    let network = &extraction.network;
    check_maxwell(&extraction, &maxwell);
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
        0,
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
    let Raw { names, points } = parse_raw(&text);
    assert_eq!(names.len(), 4, "{text}");
    points
        .iter()
        .map(|v| (v[0][0], [v[1][0], v[2][0], v[3][0]]))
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
    check_noise_and_delay(full, &reduction.network);
}

#[test]
fn ngspice_thick_wires_keep_noise_and_delay_after_reduction() {
    if !ngspice_on_path() {
        eprintln!("skipped: ngspice is not on PATH");
        return;
    }
    let (a, v, panels, maxwell) =
        wires(100.0, 0.5, 5.0, 5.0, 0, SurfaceConvention::FiniteThickness);
    let extraction = extract(&pair_nets(&a, &v), &panels, &maxwell, DBU_UM).unwrap();
    check_maxwell(&extraction, &maxwell);
    let full = &extraction.network;
    let reduction = full.reduce(1e-13).unwrap();
    assert!(!reduction.report.eliminated.is_empty());
    check_noise_and_delay(full, &reduction.network);
}

fn check_noise_and_delay(full: &Network, reduced_network: &Network) {
    check(reduced_network);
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
    let reduced = measure(reduced_network);
    for (label, measured, nodes, elements) in [
        ("full", whole, full.nodes().len(), full.elements().len()),
        (
            "reduced",
            reduced,
            reduced_network.nodes().len(),
            reduced_network.elements().len(),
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
    let nets = pair_nets(&aggressor, &victim);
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
            node: "a:3".into(),
            other: None,
            value: -1e-18,
            tolerance: 1e-26,
        },
        Error::NegativeShare {
            node: "a:3".into(),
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
        0,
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

/// Nets across layers: two wires, `M1` under `M2`, and a third layer `M3`.
mod multilayer {
    use super::*;
    use pex::rc::{extract_multilayer, MultilayerNet};
    use pex::resistance::{
        extract_multilayer as terminal_network, extract_multilayer_mesh, Error as SheetError,
        MultilayerExtraction, RefineRegion, ViaCut,
    };
    use pex::spef::{self, Connection, Design, Direction, Pin};
    use pex::spice::write_network_subckt;
    use pex::stackup::ViaLayer;

    const RSQ: [f64; 3] = [10.0, 5.0, 2.0];
    const R_VIA: f64 = 100.0;

    /// Thin sheets are at 0.5, 1.3 and 2.1 µm above the ground plane.
    fn process() -> &'static Stackup {
        static ONCE: OnceLock<Stackup> = OnceLock::new();
        ONCE.get_or_init(|| {
            let mut text = String::from(
                "[[dielectrics]]\nz_bottom_um = 0.0\nthickness_um = 0.35\nepsilon_r = 3.9\n",
            );
            for (i, rsq) in RSQ.iter().enumerate() {
                write!(
                    text,
                    "[[conductors]]\nname = \"M{n}\"\ngds_layer = {n}\ngds_datatype = 0\n\
                     z_bottom_um = {z}\nthickness_um = 0.3\n\
                     sheet_resistance_ohm_per_sq = {rsq}\netch_bias_um = 0.0\n",
                    n = i + 1,
                    z = 0.35 + 0.8 * i as f64,
                )
                .unwrap();
            }
            for n in 1..3 {
                write!(
                    text,
                    "[[vias]]\nlower = \"M{n}\"\nupper = \"M{}\"\n\
                     resistance_per_cut_ohm = {R_VIA}\ncut_width_um = 1.0\n",
                    n + 1
                )
                .unwrap();
            }
            Stackup::from_toml(&text).unwrap()
        })
    }

    /// One wire 1 µm wide of a net: its layer (from 0), its ends along `x`,
    /// its bottom edge `y`, and the terminals at its left and right ends.
    #[derive(Clone, Copy)]
    struct Run {
        layer: usize,
        x: [f64; 2],
        y: f64,
        terminals: [Option<&'static str>; 2],
    }

    fn run(layer: usize, x0: f64, x1: f64, y: f64) -> Run {
        Run {
            layer,
            x: [x0, x1],
            y,
            terminals: [None, None],
        }
    }

    impl Run {
        fn left(mut self, name: &'static str) -> Self {
            self.terminals[0] = Some(name);
            self
        }

        fn right(mut self, name: &'static str) -> Self {
            self.terminals[1] = Some(name);
            self
        }

        fn name(&self) -> String {
            format!("M{}", self.layer + 1)
        }

        fn conductor(&self) -> Conductor {
            let [x0, x1] = self.x;
            let (low, high) = (dbu(self.y), dbu(self.y + 1.0));
            let mut terminals = Vec::new();
            if let Some(name) = self.terminals[0] {
                terminals.push(Terminal::edge(
                    name,
                    Point::new(dbu(x0), low),
                    Point::new(dbu(x0), high),
                ));
            }
            if let Some(name) = self.terminals[1] {
                terminals.push(Terminal::edge(
                    name,
                    Point::new(dbu(x1), high),
                    Point::new(dbu(x1), low),
                ));
            }
            Conductor {
                sheet_resistance: RSQ[self.layer],
                outline: rect(x0, self.y, x1, self.y + 1.0),
                holes: Vec::new(),
                terminals,
            }
        }

        fn shape(&self, conductor: &str) -> Shape {
            Shape {
                layer: self.name(),
                conductor: conductor.into(),
                outline: rect(self.x[0], self.y, self.x[1], self.y + 1.0),
                holes: Vec::new(),
            }
        }
    }

    /// The cuts `(lower layer from 0, x of the centre, y of the wire)`, and
    /// the mesh of `cell` µm with grid lines on the edges of every cut.
    fn cuts_and_mesh(cuts: &[(usize, f64, f64)], cell: f64) -> (Vec<ViaCut<'static>>, MeshControl) {
        let vias: &'static [ViaLayer] = &process().vias;
        let max_cell = dbu(cell) as f64;
        let regions = cuts
            .iter()
            .map(|&(_, x, y)| {
                RefineRegion::new(
                    Point::new(dbu(x - 0.5), dbu(y)),
                    Point::new(dbu(x + 0.5), dbu(y + 1.0)),
                    max_cell,
                )
            })
            .collect();
        let cuts = cuts
            .iter()
            .map(|&(lower, x, y)| ViaCut {
                layer: &vias[lower],
                centre: Point::new(dbu(x), dbu(y + 0.5)),
            })
            .collect();
        (cuts, MeshControl { max_cell, regions })
    }

    fn build(
        runs: &[Run],
        cuts: &[(usize, f64, f64)],
        cell: f64,
    ) -> Result<MultilayerExtraction, SheetError> {
        let conductors: Vec<_> = runs.iter().map(|r| (r.name(), r.conductor())).collect();
        let layers: Vec<_> = conductors.iter().map(|(n, c)| (n.as_str(), c)).collect();
        let (cuts, mesh) = cuts_and_mesh(cuts, cell);
        extract_multilayer_mesh(&layers, &cuts, DBU_UM, &mesh, &Solver::default())
    }

    fn solved_runs(nets: &[(&str, &[Run])], edge: f64) -> (PanelMesh, Maxwell) {
        let geometry = Geometry {
            stackup: process(),
            dbu_um: DBU_UM,
            surface: SurfaceConvention::ThinSheet,
            shapes: nets
                .iter()
                .flat_map(|(id, runs)| runs.iter().map(|r| r.shape(id)))
                .collect(),
        };
        let control = PanelMeshControl {
            max_edge_um: edge,
            edge_grading: 0,
        };
        let panels = cut_panels(&geometry, &control).unwrap();
        let medium = Medium {
            epsilon_r: EPSILON_R,
            boundary: Boundary::GroundPlane { z_um: 0.0 },
        };
        let maxwell = solve(&panels, &medium, &SolveControl::default()).unwrap();
        (panels, maxwell)
    }

    fn join(
        nets: &[(&str, &MultilayerExtraction)],
        panels: &PanelMesh,
        maxwell: &Maxwell,
    ) -> Result<Extraction, Error> {
        let nets: Vec<_> = nets
            .iter()
            .map(|&(conductor, extraction)| MultilayerNet {
                conductor,
                extraction,
            })
            .collect();
        extract_multilayer(&nets, panels, maxwell, process(), DBU_UM)
    }

    /// `M1` from 0 to 50 µm and `M2` from 49 to 99 µm, one cut where they
    /// overlap: 49 µm of each wire is outside the landings.
    fn two_layer() -> ([Run; 2], [(usize, f64, f64); 1]) {
        (
            [
                run(0, 0.0, 50.0, 0.0).left("a_in"),
                run(1, 49.0, 99.0, 0.0).right("a_out"),
            ],
            [(0, 49.5, 0.0)],
        )
    }

    /// `M1`, then `M2` above it, then `M3`, with two cuts and a third
    /// terminal at the far end of the middle layer's stub.
    fn three_layer() -> ([Run; 3], [(usize, f64, f64); 2]) {
        (
            [
                run(0, 0.0, 20.0, 0.0).left("b_in"),
                run(1, 19.0, 45.0, 0.0).right("b_tap"),
                run(2, 29.0, 60.0, 0.0).right("b_out"),
            ],
            [(0, 19.5, 0.0), (1, 29.5, 0.0)],
        )
    }

    /// The terminal conductance matrix of the resistors of `net`, by Gauss
    /// elimination of its unknowns.
    fn terminal_matrix(extraction: &Extraction, net: usize) -> Vec<f64> {
        let g = conductance(&extraction.network);
        let NetNodes {
            terminals, cells, ..
        } = &extraction.nets[net];
        let inner: Vec<Vec<f64>> = cells
            .iter()
            .map(|&k| cells.iter().map(|&m| g[k][m]).collect())
            .collect();
        let columns: Vec<Vec<f64>> = terminals
            .iter()
            .map(|&s| {
                let x = solve_dense(&inner, &cells.iter().map(|&k| -g[k][s]).collect::<Vec<_>>());
                terminals
                    .iter()
                    .map(|&t| {
                        g[t][s] + cells.iter().zip(&x).map(|(&k, x)| g[t][k] * x).sum::<f64>()
                    })
                    .collect()
            })
            .collect();
        let n = terminals.len();
        (0..n * n).map(|i| columns[i % n][i / n]).collect()
    }

    #[test]
    fn direct_current_is_that_of_the_multilayer_resistance_extraction() {
        let (two, two_cuts) = two_layer();
        let (three, three_cuts) = three_layer();
        let chain = [run(0, 0.0, 12.0, 0.0).left("c_in"), run(1, 8.0, 20.0, 0.0)];
        let top = run(0, 16.0, 30.0, 0.0).right("c_out");
        // A two-layer via chain, down to `M1` again.
        let chain = [chain[0], chain[1], top];
        let chain_cuts = [(0, 10.0, 0.0), (0, 18.0, 0.0)];
        for (label, runs, cuts) in [
            ("two layers", &two[..], &two_cuts[..]),
            ("via chain", &chain[..], &chain_cuts[..]),
            ("three layers", &three[..], &three_cuts[..]),
        ] {
            let sheet = build(runs, cuts, 1.0).unwrap();
            let conductors: Vec<_> = runs.iter().map(|r| (r.name(), r.conductor())).collect();
            let layers: Vec<_> = conductors.iter().map(|(n, c)| (n.as_str(), c)).collect();
            let (vias, mesh) = cuts_and_mesh(cuts, 1.0);
            let reference =
                terminal_network(&layers, &vias, DBU_UM, &mesh, &Solver::default()).unwrap();
            assert_eq!(sheet.network.conductance, reference.conductance, "{label}");
            let (panels, maxwell) = solved_runs(&[("n", runs)], 1.0);
            let extraction = join(&[("n", &sheet)], &panels, &maxwell).unwrap();
            check(&extraction.network);
            let actual = terminal_matrix(&extraction, 0);
            let largest = reference
                .conductance
                .iter()
                .fold(0.0f64, |m, g| m.max(g.abs()));
            for (a, e) in actual.iter().zip(&reference.conductance) {
                assert!(
                    (a - e).abs() <= 1e-9 * largest,
                    "{label}: {a:e} against {e:e}"
                );
            }
        }
    }

    #[test]
    fn nodes_state_their_layer_and_are_deterministic() {
        let (runs, cuts) = two_layer();
        let sheet = build(&runs, &cuts, 7.0).unwrap();
        let (panels, maxwell) = solved_runs(&[("n", &runs)], 7.0);
        let extraction = join(&[("n", &sheet)], &panels, &maxwell).unwrap();
        let names: Vec<_> = extraction
            .network
            .nodes()
            .iter()
            .map(|n| n.name.as_str())
            .collect();
        // Seven cells and the landing on each layer, then the terminals.
        let expected: Vec<String> = (0..16)
            .map(|k| format!("n:M{}:{k}", 1 + k / 8))
            .chain(["a_in".into(), "a_out".into()])
            .collect();
        assert_eq!(names, expected);
        let again = join(
            &[("n", &build(&runs, &cuts, 7.0).unwrap())],
            &panels,
            &maxwell,
        );
        assert_eq!(again.unwrap(), extraction);
        // The cut is the one resistor between the layers.
        let elements = extraction.network.elements();
        let across: Vec<_> = elements
            .iter()
            .filter(|e| {
                matches!(e.kind, Kind::Conductance(_))
                    && e.a.starts_with("n:M1")
                    && e.b.as_deref().is_some_and(|b| b.starts_with("n:M2"))
            })
            .collect();
        assert_eq!(across.len(), 1);
        assert!((across[0].kind.value() * R_VIA - 1.0).abs() < 1e-12);
    }

    #[test]
    fn coupled_nets_sum_to_the_maxwell_matrix() {
        let (a, a_cuts) = two_layer();
        let v = [run(0, 0.0, 99.0, 1.5).left("v_in").right("v_out")];
        let aggressor = build(&a, &a_cuts, 5.0).unwrap();
        let victim = build(&v, &[], 5.0).unwrap();
        let (panels, maxwell) = solved_runs(&[("a", &a), ("v", &v)], 5.0);
        let extraction = join(&[("a", &aggressor), ("v", &victim)], &panels, &maxwell).unwrap();
        check(&extraction.network);
        let cap = capacitance(&extraction.network);
        let nets = [nodes_of(&extraction, &[0]), nodes_of(&extraction, &[1])];
        for (i, rows) in nets.iter().enumerate() {
            for (j, columns) in nets.iter().enumerate() {
                let lumped: f64 = rows
                    .iter()
                    .map(|&k| columns.iter().map(|&m| cap[k][m]).sum::<f64>())
                    .sum();
                let expected = maxwell.matrix[i][j];
                assert!(
                    (lumped - expected).abs() <= 1e-9 * maxwell.matrix[0][0],
                    "({i}, {j}): {lumped:e} F against {expected:e} F"
                );
            }
        }
    }

    /// `Σ_p C_p R(x_p)` of the two-layer wire: the Elmore delay at `a_out`
    /// with the resistance from the driver to each panel, the landings
    /// equipotential.
    fn hand_delay(panels: &PanelMesh, maxwell: &Maxwell) -> f64 {
        panels
            .panels
            .iter()
            .enumerate()
            .map(|(p, panel)| {
                let x = panel.centroid[0] * 1e6;
                let r = if panel.centroid[2] < 0.9e-6 {
                    RSQ[0] * x.min(49.0)
                } else {
                    RSQ[0] * 49.0 + R_VIA + RSQ[1] * (x - 50.0).max(0.0)
                };
                maxwell.charges[0][p] * r
            })
            .sum()
    }

    #[test]
    fn two_layer_wire_delay_converges_to_the_hand_calculation() {
        let (runs, cuts) = two_layer();
        let (panels, maxwell) = solved_runs(&[("n", &runs)], 1.0);
        let expected = hand_delay(&panels, &maxwell);
        let mut previous = f64::INFINITY;
        for (cell, bound) in [(1.0, 0.015), (0.5, 0.0075), (0.25, 0.004)] {
            let sheet = build(&runs, &cuts, cell).unwrap();
            let extraction = join(&[("n", &sheet)], &panels, &maxwell).unwrap();
            let [driver, far] = [0, 1].map(|t| extraction.nets[0].terminals[t]);
            let delay = elmore(&extraction.network, driver, &[])[far];
            let error = (delay / expected - 1.0).abs();
            eprintln!(
                "cells of {cell} um: {:.6} ps against {:.6} ps, error {error:.2e}",
                delay * 1e12,
                expected * 1e12
            );
            assert!(error <= bound, "{cell}: {error:e}");
            assert!(error < previous, "{cell}: {error:e} after {previous:e}");
            previous = error;
        }
    }

    /// The capacitance to ground of the nodes whose name starts with
    /// `prefix`.
    fn ground_of(network: &Network, prefix: &str) -> f64 {
        network
            .elements()
            .iter()
            .filter(|e| e.b.is_none() && e.a.starts_with(prefix))
            .map(|e| e.kind.value())
            .sum()
    }

    #[test]
    fn shapes_one_above_another_keep_their_own_panels() {
        // `M2` runs back over the whole of `M1`, joined at the far end. The
        // terminals are edges, so no panel falls on one, and the capacitance
        // of the nodes of each layer is that of the panels at its height. A
        // locator that took the first sheet under the centroid, whatever the
        // layer, would put all of it on `M1`.
        let runs = [
            run(0, 0.0, 40.0, 0.0).left("u_in"),
            run(1, 0.0, 40.0, 0.0).left("u_out"),
        ];
        let sheet = build(&runs, &[(0, 39.5, 0.0)], 2.0).unwrap();
        let (panels, maxwell) = solved_runs(&[("n", &runs)], 2.0);
        let extraction = join(&[("n", &sheet)], &panels, &maxwell).unwrap();
        check(&extraction.network);
        let of_height = |low: bool| {
            panels
                .panels
                .iter()
                .zip(&maxwell.charges[0])
                .filter(|(panel, _)| (panel.centroid[2] < 0.9e-6) == low)
                .map(|(_, q)| q)
                .sum::<f64>()
        };
        for (prefix, low) in [("n:M1:", true), ("n:M2:", false)] {
            let (actual, expected) = (ground_of(&extraction.network, prefix), of_height(low));
            assert!(expected > 0.1 * maxwell.matrix[0][0]);
            assert!(
                (actual - expected).abs() <= 1e-9 * expected,
                "{prefix}: {actual:e} F against {expected:e} F"
            );
        }
    }

    #[test]
    fn faults_are_typed() {
        // No cut joins the two wires, with terminals on the second or not.
        let apart = [
            run(0, 0.0, 10.0, 0.0).left("p").right("q"),
            run(1, 0.0, 10.0, 0.0),
        ];
        assert_eq!(
            build(&apart, &[], 1.0).unwrap_err(),
            SheetError::UnjoinedLayer { layer: 1 }
        );
        let apart = [apart[0], apart[1].left("r").right("s")];
        assert_eq!(
            build(&apart, &[], 1.0).unwrap_err(),
            SheetError::UnjoinedLayer { layer: 1 }
        );

        // The panels of an `M2` shape longer than its sheet, and of a shape
        // on a layer the net has no sheet on.
        let (runs, cuts) = two_layer();
        let sheet = build(&runs, &cuts, 5.0).unwrap();
        let longer = [runs[0], run(1, 49.0, 120.0, 0.0)];
        let elsewhere = [runs[0], runs[1], run(2, 49.0, 99.0, 0.0)];
        for shapes in [&longer[..], &elsewhere[..]] {
            let (panels, maxwell) = solved_runs(&[("n", shapes)], 5.0);
            let error = join(&[("n", &sheet)], &panels, &maxwell).unwrap_err();
            let Error::PanelOffSheet { panel } = error else {
                panic!("{error:?}");
            };
            let [x, _, z] = panels.panels[panel].centroid;
            assert!(x > 99e-6 || z > 1.7e-6, "panel {panel} at {x}, {z}");
        }

        // A stackup without the layer of a sheet.
        let (panels, maxwell) = solved_runs(&[("n", &runs)], 5.0);
        let nets = [MultilayerNet {
            conductor: "n",
            extraction: &sheet,
        }];
        let error = extract_multilayer(&nets, &panels, &maxwell, stackup(), DBU_UM).unwrap_err();
        assert_eq!(
            error,
            Error::UnknownLayer {
                net: 0,
                layer: "M2".into()
            }
        );
        assert!(!error.to_string().is_empty());
        assert!(!Error::AmbiguousLayer { panel: 1 }.to_string().is_empty());
    }

    /// The reduced coupled pair of a two-layer aggressor and a victim.
    fn reduced_pair() -> (Network, Network) {
        let (a, a_cuts) = two_layer();
        let v = [run(0, 0.0, 99.0, 1.5).left("v_in").right("v_out")];
        let aggressor = build(&a, &a_cuts, 5.0).unwrap();
        let victim = build(&v, &[], 5.0).unwrap();
        let (panels, maxwell) = solved_runs(&[("a", &a), ("v", &v)], 5.0);
        let full = join(&[("a", &aggressor), ("v", &victim)], &panels, &maxwell)
            .unwrap()
            .network;
        let reduced = full.reduce(5e-14).unwrap().network;
        assert!(reduced.nodes().len() < full.nodes().len());
        assert!(reduced.nodes().len() > 4, "nothing internal is left");
        (full, reduced)
    }

    #[test]
    fn reduced_multilayer_net_is_written_as_spice_and_spef() {
        let (_, reduced) = reduced_pair();
        let spice = write_network_subckt(&reduced, "pair").unwrap();
        assert!(
            spice.contains("\n.subckt pair a_in a_out v_in v_out\n"),
            "{spice}"
        );
        let cards = spice
            .lines()
            .filter(|l| l.starts_with('R') || l.starts_with('C'))
            .count();
        assert_eq!(cards, reduced.elements().len());
        assert!(spice.contains("a_M2_"), "{spice}");

        let net = |name: &str, prefix: &str| spef::Net {
            name: name.into(),
            nodes: reduced
                .nodes()
                .iter()
                .filter(|n| n.name.starts_with(prefix))
                .map(|n| n.name.clone())
                .collect(),
            connections: [("in", Direction::Input), ("out", Direction::Output)]
                .map(|(end, direction)| Connection {
                    pin: Pin::Port(format!("{name}_{end}")),
                    direction,
                    node: format!("{name}_{end}"),
                })
                .to_vec(),
        };
        let design = Design {
            name: "pair".into(),
            nets: vec![net("a", "a:"), net("v", "v:")],
        };
        let text = spef::write(&reduced, &design).unwrap();
        assert!(
            text.contains("*D_NET a ") && text.contains("*D_NET v "),
            "{text}"
        );
    }

    #[test]
    fn ngspice_delay_of_the_written_multilayer_subcircuit() {
        // A step on `a_in`, the victim's ends at zero volts. The area between
        // the input and the far end of a linear network's step response is
        // its Elmore delay, which the network gives by one solve. Skipped
        // without ngspice on `PATH`.
        if !ngspice_on_path() {
            eprintln!("skipped: ngspice is not on PATH");
            return;
        }
        let (full, reduced) = reduced_pair();
        for network in [&full, &reduced] {
            let subckt = write_network_subckt(network, "pair").unwrap();
            let text = ngspice_raw(|raw| {
                format!(
                    "* multilayer pex::rc\n{subckt}X1 a_in a_out v_in v_out pair\n\
                     Vin a_in 0 PULSE(0 1 1p 1p 1p 2n 4n)\nVv v_in 0 0\nVw v_out 0 0\n\
                     .tran 0.05p 600p 0 0.05p\n.control\nrun\nset filetype=ascii\n\
                     write {} v(a_in) v(a_out)\n.endc\n.end\n",
                    raw.display()
                )
            });
            let Raw { points, .. } = parse_raw(&text);
            let area: f64 = points
                .windows(2)
                .map(|w| {
                    let gap = |p: &[[f64; 2]]| p[1][0] - p[2][0];
                    0.5 * (gap(&w[0]) + gap(&w[1])) * (w[1][0][0] - w[0][0][0])
                })
                .sum();
            // Every node of the victim starts and ends at zero volts, so its
            // nodes are all held for the first moment of the aggressor.
            let quiet: Vec<usize> = network
                .nodes()
                .iter()
                .enumerate()
                .filter(|(_, n)| n.name.starts_with("v:") || n.name.starts_with("v_"))
                .map(|(k, _)| k)
                .collect();
            let expected = elmore(network, index(network, "a_in"), &quiet)[index(network, "a_out")];
            eprintln!(
                "{} nodes: {:.5} ps against {:.5} ps",
                network.nodes().len(),
                area * 1e12,
                expected * 1e12
            );
            assert!(
                (area / expected - 1.0).abs() <= 1e-3,
                "{area:e} {expected:e}"
            );
        }
    }
}
