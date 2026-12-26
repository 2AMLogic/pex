//! Acceptance tests for the `pex::rc` network built from a windowed
//! capacitance solve: `extract_windowed` and its stratified and
//! multilayer forms, against the dense network of the same nets, against
//! the windowed matrix of the same controls, and against its refusals.
//! Lengths are micrometres, drawn in a database unit of 1 nm;
//! conductances are siemens and capacitances farads. Every matrix here is
//! built from the elements of a network by this crate's own code,
//! independently of the extraction.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::sync::OnceLock;

#[path = "common/network.rs"]
mod network;

use network::{capacitance, check_invariants, conductance, solve_dense};
use pex::capacitance::{
    mesh as cut_panels, solve, solve_stratified, solve_windowed, solve_windowed_stratified,
    Backside, Boundary, Geometry, Maxwell, Medium, MeshControl as PanelMeshControl, PanelMesh,
    Shape, SolveControl, SolveError, StratifiedMedium, SurfaceConvention, WindowControl,
    WindowError,
};
use pex::rc::{
    extract, extract_multilayer, extract_windowed, extract_windowed_multilayer,
    extract_windowed_multilayer_stratified, extract_windowed_stratified, Error, Extraction,
    MultilayerNet, Net, NetNodes, WindowedExtraction,
};
use pex::reduce::{Element, Kind, Network};
use pex::resistance::{
    extract as sheet_of, Conductor, Extraction as Sheet, MeshControl, Point, Solver, Terminal,
};
use pex::stackup::Stackup;

const DBU_UM: f64 = 0.001;

const R_SQ: f64 = 10.0;

const STACKUP: &str = r#"
vias = []

[[dielectrics]]
z_bottom_um = 0.0
thickness_um = 0.5
epsilon_r = 4.0

[[dielectrics]]
z_bottom_um = 0.5
thickness_um = 0.5
epsilon_r = 3.0

[[conductors]]
name = "M1"
gds_layer = 68
gds_datatype = 20
z_bottom_um = 0.5
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 10.0
etch_bias_um = 0.0
"#;

const GROUNDED: Medium = Medium {
    epsilon_r: 3.9,
    boundary: Boundary::GroundPlane { z_um: 0.0 },
};

const OPEN: Medium = Medium {
    epsilon_r: 3.9,
    boundary: Boundary::Open,
};

/// Relative tolerance of an element of a windowed network against the
/// dense one, and of a net's capacitances against the windowed matrix:
/// the measured values are printed by the tests and lie far below.
const TOLERANCE: f64 = 1e-9;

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

/// A thin sheet on M1 from `(x0, y0)` to `(x1, y1)` micrometres.
fn rect_shape(conductor: &str, x0: f64, y0: f64, x1: f64, y1: f64) -> Shape {
    Shape {
        layer: "M1".to_owned(),
        conductor: conductor.to_owned(),
        outline: rect(x0, y0, x1, y1),
        holes: Vec::new(),
    }
}

/// `count` lines along `x`, `length` long, `width` wide, `pitch` apart,
/// named `n0000`, `n0001`, ... across the bus, so that byte order is the
/// order across the bus.
fn bus(count: usize, length: f64, width: f64, pitch: f64) -> Vec<Shape> {
    (0..count)
        .map(|i| {
            let y = i as f64 * pitch;
            rect_shape(&format!("n{i:04}"), 0.0, y, length, y + width)
        })
        .collect()
}

fn cut(shapes: Vec<Shape>, cell: f64, surface: SurfaceConvention) -> PanelMesh {
    let geometry = Geometry {
        stackup: stackup(),
        dbu_um: DBU_UM,
        surface,
        shapes,
    };
    cut_panels(
        &geometry,
        &PanelMeshControl {
            max_edge_um: cell,
            edge_grading: 0,
        },
    )
    .unwrap()
}

fn thin(shapes: Vec<Shape>, cell: f64) -> PanelMesh {
    cut(shapes, cell, SurfaceConvention::ThinSheet)
}

fn window(halo_um: f64, section_um: f64) -> WindowControl {
    WindowControl {
        halo_um,
        section_um,
    }
}

fn dense(panels: &PanelMesh, medium: &Medium) -> Maxwell {
    solve(panels, medium, &SolveControl::default()).unwrap()
}

/// The resistance sheet of a line `id`: `length` by `width` µm with its
/// bottom edge at `y`, cut so that no cell is wider than `cell` µm, with
/// full-width end contacts `<id>_in` and `<id>_out`.
fn sheet(id: &str, y: f64, length: f64, width: f64, cell: f64) -> Sheet {
    sheet_of(
        &Conductor {
            sheet_resistance: R_SQ,
            outline: rect(0.0, y, length, y + width),
            holes: Vec::new(),
            terminals: vec![
                Terminal::edge(
                    format!("{id}_in"),
                    Point::new(0, dbu(y)),
                    Point::new(0, dbu(y + width)),
                ),
                Terminal::edge(
                    format!("{id}_out"),
                    Point::new(dbu(length), dbu(y + width)),
                    Point::new(dbu(length), dbu(y)),
                ),
            ],
        },
        &MeshControl {
            max_cell: dbu(cell) as f64,
            regions: Vec::new(),
        },
        &Solver::default(),
    )
    .unwrap()
}

/// The sheets of the lines `lines` of a bus of `length` by `width` µm at
/// `pitch`, each cut in `cell` µm cells.
fn sheets(lines: &[usize], length: f64, width: f64, pitch: f64, cell: f64) -> Vec<Sheet> {
    lines
        .iter()
        .map(|&i| sheet(&format!("n{i:04}"), i as f64 * pitch, length, width, cell))
        .collect()
}

/// The conductor IDs of the lines `lines` of a bus, in that order.
fn ids(lines: &[usize]) -> Vec<String> {
    lines.iter().map(|i| format!("n{i:04}")).collect()
}

fn nets<'a>(ids: &'a [String], sheets: &'a [Sheet]) -> Vec<Net<'a>> {
    ids.iter()
        .zip(sheets)
        .map(|(id, sheet)| Net {
            conductor: id,
            sheet,
        })
        .collect()
}

/// Largest element of `network` of each kind: the scale of the tolerances
/// of [`check_invariants`].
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

/// The node names of `network`, in order.
fn names(network: &Network) -> Vec<&str> {
    network.nodes().iter().map(|n| n.name.as_str()).collect()
}

/// The elements of `network` by kind and ends, ground first.
fn elements(network: &Network) -> BTreeMap<(bool, [Option<String>; 2]), f64> {
    network
        .elements()
        .iter()
        .map(|e| {
            let capacitance = matches!(e.kind, Kind::Capacitance(_));
            let mut ends = [Some(e.a.clone()), e.b.clone()];
            ends.sort();
            ((capacitance, ends), e.kind.value())
        })
        .collect()
}

/// The largest relative difference of an element of `b` against `a`, which
/// has the same nodes and the same elements.
fn difference(a: &Network, b: &Network) -> f64 {
    assert_eq!(names(a), names(b));
    let (x, y) = (elements(a), elements(b));
    assert_eq!(x.len(), a.elements().len(), "a joins no two elements");
    assert_eq!(y.len(), b.elements().len(), "b joins no two elements");
    assert!(y.keys().eq(x.keys()), "other elements");
    common_difference(a, b)
}

/// The largest relative difference over the elements `a` and `b` share,
/// by the names of their nodes: elements of `b` that `a` lacks, as those
/// of a dropped pair, are not looked at.
fn common_difference(a: &Network, b: &Network) -> f64 {
    let (x, y) = (elements(a), elements(b));
    x.iter()
        .filter_map(|(key, &value)| y.get(key).map(|other| (other - value).abs() / value))
        .fold(0.0, f64::max)
}

/// The Maxwell matrix of the network summed over the nodes of each net,
/// in the order of the nets.
fn net_matrix(extraction: &Extraction) -> Vec<Vec<f64>> {
    let cap = capacitance(&extraction.network);
    let of = |net: &NetNodes| {
        net.cells
            .iter()
            .copied()
            .chain(net.terminals.iter().copied())
            .collect::<Vec<usize>>()
    };
    let nets: Vec<Vec<usize>> = extraction.nets.iter().map(of).collect();
    nets.iter()
        .map(|rows| {
            nets.iter()
                .map(|columns| {
                    rows.iter()
                        .map(|&k| columns.iter().map(|&m| cap[k][m]).sum::<f64>())
                        .sum()
                })
                .collect()
        })
        .collect()
}

/// The capacitances of the network summed over the nodes of each net are
/// the windowed matrix of the solve, on the conductors `conductors` in the
/// order of the nets and the others held quiet, within [`TOLERANCE`] of
/// its largest diagonal entry. Returns the largest difference over that
/// entry.
fn sums_to_matrix(extraction: &WindowedExtraction, conductors: &[String]) -> f64 {
    let solve = &extraction.solve;
    let index: Vec<usize> = conductors
        .iter()
        .map(|id| solve.conductors.iter().position(|c| c == id).unwrap())
        .collect();
    let scale = index
        .iter()
        .map(|&i| solve.matrix[i][i])
        .fold(0.0, f64::max);
    let found = net_matrix(&extraction.extraction);
    let mut worst = 0.0_f64;
    for (i, &p) in index.iter().enumerate() {
        for (j, &q) in index.iter().enumerate() {
            let (value, expected) = (found[i][j], solve.matrix[p][q]);
            assert!(
                (value - expected).abs() <= TOLERANCE * scale,
                "({i}, {j}): {value:e} F against {expected:e} F"
            );
            worst = worst.max((value - expected).abs() / scale);
        }
    }
    worst
}

/// The capacitance between the nodes of two nets in `network`, the sum of
/// every branch that joins them.
fn between(network: &Network, first: &str, second: &str) -> f64 {
    network
        .elements()
        .iter()
        .filter(|e| {
            matches!(e.kind, Kind::Capacitance(_))
                && Some(&e.a).zip(e.b.as_ref()).is_some_and(|(a, b)| {
                    (a.starts_with(first) && b.starts_with(second))
                        || (a.starts_with(second) && b.starts_with(first))
                })
        })
        .map(|e| e.kind.value())
        .sum()
}

fn nine_lines() -> PanelMesh {
    thin(bus(9, 10.0, 0.5, 1.0), 0.5)
}

#[test]
fn a_bus_above_the_dense_limit_gives_a_network() {
    let lines = 260;
    let panels = thin(bus(lines, 4.0, 0.5, 1.0), 0.25);
    assert!(panels.panels.len() > 8192);
    let control = SolveControl::default();
    // Three neighbouring lines, the middle one between the other two.
    let ids = ids(&[100, 101, 102]);
    let sheets = sheets(&[100, 101, 102], 4.0, 0.5, 1.0, 0.5);
    let found = extract_windowed(
        &nets(&ids, &sheets),
        &panels,
        &GROUNDED,
        &window(2.5, f64::INFINITY),
        &control,
        DBU_UM,
    )
    .unwrap();
    let network = &found.extraction.network;
    check(network);
    // Eight cells and two terminals a line.
    assert_eq!(network.nodes().len(), 30);
    assert_eq!(found.extraction.nets[1].cells.len(), 8);
    assert_eq!(found.extraction.nets[1].terminals, [18, 19]);
    assert_eq!(found.solve.windows, lines);
    assert!(!found.solve.complete);
    // Every pair of the three shares a window, and each carries a branch.
    assert!(found
        .solve
        .dropped_pairs()
        .all(|[a, b]| !(ids.iter().any(|id| id == a) && ids.iter().any(|id| id == b))));
    for (a, b) in [(0, 1), (1, 2), (0, 2)] {
        assert!(
            between(network, &ids[a], &ids[b]) > 0.0,
            "{} and {}",
            ids[a],
            ids[b]
        );
    }
    let error = sums_to_matrix(&found, &ids);
    println!("against the windowed matrix: {error:.2e}");
    // The couplings the network carries are those the windowed solve
    // reports for the three lines.
    let c = &found.solve.matrix;
    let place: Vec<usize> = ids
        .iter()
        .map(|id| found.solve.conductors.iter().position(|x| x == id).unwrap())
        .collect();
    println!(
        "bus of {lines} lines, {} panels: self {:.4} fF, neighbours {:.4} fF, next {:.4} fF",
        panels.panels.len(),
        c[place[1]][place[1]] * 1e15,
        -c[place[0]][place[1]] * 1e15,
        -c[place[0]][place[2]] * 1e15,
    );
}

#[test]
fn an_infinite_halo_gives_the_dense_network_whole_and_in_sections() {
    let panels = nine_lines();
    let ids = ids(&(0..9).collect::<Vec<_>>());
    let sheets = sheets(&(0..9).collect::<Vec<_>>(), 10.0, 0.5, 1.0, 2.5);
    let nets = nets(&ids, &sheets);
    let control = SolveControl::default();
    for medium in [GROUNDED, OPEN] {
        let reference = extract(&nets, &panels, &dense(&panels, &medium), DBU_UM).unwrap();
        assert_eq!(reference.network.nodes().len(), 54);
        let whole = extract_windowed(
            &nets,
            &panels,
            &medium,
            &window(f64::INFINITY, f64::INFINITY),
            &control,
            DBU_UM,
        )
        .unwrap();
        assert!(whole.solve.complete);
        let error = difference(&reference.network, &whole.extraction.network);
        println!("{medium:?}: whole, {error:.2e}");
        assert!(error <= TOLERANCE, "whole: {error:e}");
        for section in [2.5, 1.0] {
            let found = extract_windowed(
                &nets,
                &panels,
                &medium,
                &window(f64::INFINITY, section),
                &control,
                DBU_UM,
            )
            .unwrap();
            check(&found.extraction.network);
            assert_eq!(found.solve.windows, 9 * (10.0 / section) as usize);
            assert!(found.solve.complete);
            let error = difference(&reference.network, &found.extraction.network);
            println!("{medium:?}: sections of {section} um, {error:.2e}");
            assert!(error <= TOLERANCE, "sections of {section}: {error:e}");
            sums_to_matrix(&found, &ids);
        }
    }
}

/// Two wires 1 mm apart couple so weakly that the dense join rounds some
/// negative panel shares to zero; the windowed join rounds the same ones.
#[test]
fn a_complete_window_rounds_panel_shares_as_the_dense_join() {
    let lines = [0, 1];
    let panels = cut(
        bus(2, 10.0, 1.0, 1000.0),
        1.0,
        SurfaceConvention::FiniteThickness,
    );
    let ids = ids(&lines);
    let control = SolveControl::default();
    let maxwell = dense(&panels, &GROUNDED);
    // The fixture does exercise the rounding: some coupling share of a
    // panel of the first wire is negative and within roundoff.
    let floor = 1e-12 * maxwell.matrix[0][0].max(maxwell.matrix[1][1]);
    assert!(panels
        .panels
        .iter()
        .zip(&maxwell.charges[1])
        .any(|(panel, &q)| panel.conductor == 0 && q > 0.0 && q <= floor));
    // Whole conductors, then sections of 2.5 um.
    let sheets = sheets(&lines, 10.0, 1.0, 1000.0, 2.5);
    let nets = nets(&ids, &sheets);
    let reference = extract(&nets, &panels, &maxwell, DBU_UM).unwrap();
    for section in [f64::INFINITY, 2.5] {
        let found = extract_windowed(
            &nets,
            &panels,
            &GROUNDED,
            &window(f64::INFINITY, section),
            &control,
            DBU_UM,
        )
        .unwrap();
        check(&found.extraction.network);
        assert!(found.solve.complete);
        let error = difference(&reference.network, &found.extraction.network);
        println!("weak coupling, sections of {section} um: {error:.2e}");
        assert!(error <= TOLERANCE, "sections of {section}: {error:e}");
    }
}

/// A stored centroid computed another way is one bit off the one the solver
/// derives, and here lies on the face between two cells. Both joins go by
/// the vertices, so neither moves a capacitor to the other cell.
#[test]
fn both_joins_put_a_panel_in_the_same_cell() {
    let mut panels = thin(bus(1, 4.0, 0.5, 1.0), 2.0);
    let ids = ids(&[0]);
    let sheets = sheets(&[0], 4.0, 0.5, 1.0, 1.0);
    let nets = nets(&ids, &sheets);
    let control = SolveControl::default();
    let original = extract(&nets, &panels, &dense(&panels, &GROUNDED), DBU_UM).unwrap();
    for panel in &mut panels.panels {
        let x = panel.vertices.iter().map(|v| v[0]);
        let low = x.clone().fold(f64::INFINITY, f64::min);
        let high = x.fold(f64::NEG_INFINITY, f64::max);
        panel.centroid[0] = low.midpoint(high);
    }
    let reference = extract(&nets, &panels, &dense(&panels, &GROUNDED), DBU_UM).unwrap();
    assert_eq!(original, reference);
    for section in [f64::INFINITY, 1.0] {
        let found = extract_windowed(
            &nets,
            &panels,
            &GROUNDED,
            &window(f64::INFINITY, section),
            &control,
            DBU_UM,
        )
        .unwrap();
        let keys = |network: &Network| elements(network).into_keys().collect::<Vec<_>>();
        assert_eq!(keys(&reference.network), keys(&found.extraction.network));
        let error = difference(&reference.network, &found.extraction.network);
        assert!(error <= TOLERANCE, "sections of {section}: {error:e}");
    }
}

/// Unequal wires 1 mm apart lose different amounts to panel rounding.
/// The weak branches must agree by name even when the nets trade places.
#[test]
fn weak_coupling_is_independent_of_net_order() {
    let a = sheet("a", 0.0, 10.0, 1.0, 2.5);
    let b = sheet("b", 1000.0, 6.0, 0.5, 2.5);
    let nets = [
        Net {
            conductor: "a",
            sheet: &a,
        },
        Net {
            conductor: "b",
            sheet: &b,
        },
    ];
    let reversed = [nets[1], nets[0]];
    let mut shapes = vec![
        rect_shape("a", 0.0, 0.0, 10.0, 1.0),
        rect_shape("b", 0.0, 1000.0, 6.0, 1000.5),
    ];
    let panels = cut(shapes.clone(), 1.0, SurfaceConvention::FiniteThickness);
    let maxwell = dense(&panels, &GROUNDED);
    let dense_ab = extract(&nets, &panels, &maxwell, DBU_UM).unwrap();
    let dense_ba = extract(&reversed, &panels, &maxwell, DBU_UM).unwrap();

    // The finite halo sees both nets but excludes a third, quiet wire.
    shapes.push(rect_shape("quiet", 0.0, 3000.0, 10.0, 3001.0));
    let with_quiet = cut(shapes, 1.0, SurfaceConvention::FiniteThickness);
    for (mesh, halo) in [(&panels, f64::INFINITY), (&with_quiet, 1002.0)] {
        let run = |order: &[Net<'_>]| {
            let found = extract_windowed(
                order,
                mesh,
                &GROUNDED,
                &window(halo, 2.5),
                &SolveControl::default(),
                DBU_UM,
            )
            .unwrap();
            check(&found.extraction.network);
            let ids = order
                .iter()
                .map(|net| net.conductor.to_owned())
                .collect::<Vec<_>>();
            sums_to_matrix(&found, &ids);
            found
        };
        let ab = run(&nets);
        let ba = run(&reversed);
        assert_eq!(ab.solve, ba.solve);
        assert_eq!(ab.solve.complete, halo.is_infinite());
        assert_eq!(
            elements(&ab.extraction.network),
            elements(&ba.extraction.network)
        );
        let error_ab = difference(&dense_ab.network, &ab.extraction.network);
        let error_ba = difference(&dense_ba.network, &ba.extraction.network);
        println!("unequal wires, halo {halo} um, against dense: {error_ab:.2e}, {error_ba:.2e}");
        assert!(error_ab <= TOLERANCE && error_ba <= TOLERANCE);
    }
    assert_eq!(elements(&dense_ab.network), elements(&dense_ba.network));
}

#[test]
fn representable_coupling_survives_extreme_permittivities() {
    let lines = [0, 1];
    let panels = thin(bus(2, 4.0, 0.5, 1.0), 0.5);
    let ids = ids(&lines);
    let sheets = sheets(&lines, 4.0, 0.5, 1.0, 1.0);
    let nets = nets(&ids, &sheets);
    let reversed = [nets[1], nets[0]];
    let reversed_ids = [ids[1].clone(), ids[0].clone()];
    let control = SolveControl::default();
    let window = window(0.75, 2.0);

    // The branch values fit in f64, while multiplying the two shares
    // before dividing underflows at the first scale and overflows at the second.
    for epsilon_r in [1e-155, 1e175] {
        let medium = Medium {
            epsilon_r,
            ..GROUNDED
        };
        let ab = extract_windowed(&nets, &panels, &medium, &window, &control, DBU_UM).unwrap();
        assert!(ab.solve.matrix[0][1] < 0.0);
        let error = sums_to_matrix(&ab, &ids);
        println!("epsilon_r {epsilon_r:e}, relative error against the windowed matrix: {error:e}");
        check(&ab.extraction.network);

        let ba = extract_windowed(&reversed, &panels, &medium, &window, &control, DBU_UM).unwrap();
        sums_to_matrix(&ba, &reversed_ids);
        assert_eq!(
            elements(&ab.extraction.network),
            elements(&ba.extraction.network)
        );
    }
}

/// The reported asymmetry is a ratio, the same at every permittivity, also
/// where the product of two diagonal entries leaves the range of f64.
#[test]
fn asymmetry_survives_extreme_permittivities() {
    let panels = thin(bus(3, 4.0, 0.5, 1.0), 0.5);
    let relative = |epsilon_r: f64| {
        let medium = Medium {
            epsilon_r,
            ..GROUNDED
        };
        let control = SolveControl::default();
        let solve = solve_windowed(&panels, &medium, &window(0.75, 2.0), &control).unwrap();
        solve.asymmetry.unwrap().relative
    };
    let expected = relative(GROUNDED.epsilon_r);
    assert!(expected > 1e-4, "{expected:e}");
    for epsilon_r in [1e-155, 1e175] {
        let found = relative(epsilon_r);
        assert!(
            (found - expected).abs() <= 1e-9 * expected,
            "epsilon_r {epsilon_r:e}: asymmetry {found:e}, expected {expected:e}"
        );
    }
}

#[test]
fn translated_panel_vertices_put_panels_off_the_resistance_sheet() {
    let mut panels = thin(bus(1, 4.0, 0.5, 1.0), 0.5);
    let sheet = sheet("n0000", 0.0, 4.0, 0.5, 1.0);
    let nets = [Net {
        conductor: "n0000",
        sheet: &sheet,
    }];
    let window = window(1.5, 2.0);
    let control = SolveControl::default();
    let extract =
        |panels: &PanelMesh| extract_windowed(&nets, panels, &GROUNDED, &window, &control, DBU_UM);
    extract(&panels).unwrap();

    for panel in &mut panels.panels {
        for vertex in &mut panel.vertices {
            vertex[0] += 20e-6;
        }
    }
    // The translated panels still solve. Their cached centroids point to
    // the original sheet, but the translated vertices lie well outside it.
    solve_windowed(&panels, &GROUNDED, &window, &control).unwrap();
    assert_eq!(
        extract(&panels).unwrap_err(),
        Error::PanelOffSheet { panel: 0 }
    );
}

/// A mesh built by hand, which the mesher's checks never saw: a panel of a
/// conductor beyond the list, and an ID held twice.
#[test]
fn a_hand_built_mesh_with_bad_conductors_is_refused() {
    let lines = [0, 1];
    let panels = thin(bus(3, 4.0, 0.5, 1.0), 0.5);
    let ids = ids(&lines);
    let sheets = sheets(&lines, 4.0, 0.5, 1.0, 1.0);
    let nets = nets(&ids, &sheets);
    let run = |panels: &PanelMesh| {
        extract_windowed(
            &nets,
            panels,
            &GROUNDED,
            &window(0.75, f64::INFINITY),
            &SolveControl::default(),
            DBU_UM,
        )
        .unwrap_err()
    };
    let mut beyond = panels.clone();
    beyond.panels[5].conductor = 3;
    assert_eq!(
        run(&beyond),
        Error::Window(WindowError::Solve {
            conductor: None,
            error: SolveError::UnknownConductor {
                panel: 5,
                conductor: 3
            },
        })
    );
    // The ID of either net, repeated.
    for (place, id) in [(2, &ids[0]), (2, &ids[1])] {
        let mut repeated = panels.clone();
        repeated.conductors[place] = id.clone();
        assert_eq!(
            run(&repeated),
            Error::DuplicateConductorId {
                conductor: id.clone()
            }
        );
    }
    // The ID of no net, repeated: it would still name dropped pairs.
    let mut unnamed = thin(bus(4, 4.0, 0.5, 1.0), 0.5);
    unnamed.conductors[3] = unnamed.conductors[2].clone();
    assert_eq!(
        run(&unnamed),
        Error::DuplicateConductorId {
            conductor: unnamed.conductors[2].clone()
        }
    );
}

#[test]
fn a_finite_halo_sums_to_the_windowed_matrix() {
    // Four lines of nine, the others quiet: the ends and the middle.
    let panels = nine_lines();
    let lines = [0, 1, 4, 8];
    let ids = ids(&lines);
    let sheets = sheets(&lines, 10.0, 0.5, 1.0, 2.5);
    let nets = nets(&ids, &sheets);
    let control = SolveControl::default();
    for (halo, section) in [(1.5, f64::INFINITY), (1.5, 2.5), (0.5, 2.5)] {
        let found = extract_windowed(
            &nets,
            &panels,
            &GROUNDED,
            &window(halo, section),
            &control,
            DBU_UM,
        )
        .unwrap();
        check(&found.extraction.network);
        // The network is built from the solve the caller gets: the same
        // one `solve_windowed` returns, bit for bit.
        let same = solve_windowed(&panels, &GROUNDED, &window(halo, section), &control).unwrap();
        assert_eq!(found.solve, same);
        let asymmetry = found.solve.asymmetry.unwrap().relative;
        let error = sums_to_matrix(&found, &ids);
        println!(
            "halo {halo} um, sections of {section} um: {} windows, asymmetry {asymmetry:.2e}, \
             {} pairs dropped, against the windowed matrix {error:.2e}",
            found.solve.windows,
            found.solve.dropped.len()
        );
        // Against the dense network of the same nets, over the elements
        // the halo kept: the error of the halo, and not the dropped pairs.
        let reference = extract(&nets, &panels, &dense(&panels, &GROUNDED), DBU_UM).unwrap();
        let error = common_difference(&reference.network, &found.extraction.network);
        let (kept, all) = (
            found.extraction.network.elements().len(),
            reference.network.elements().len(),
        );
        println!("against the dense network: {error:.2e}, {kept} of {all} elements");
        assert!(error < 0.2, "{error:e}");
    }
}

#[test]
fn dropped_pairs_are_named_by_conductor_and_have_no_branch() {
    let panels = thin(bus(3, 4.0, 0.5, 1.0), 0.5);
    let ids = ids(&[0, 1, 2]);
    let sheets = sheets(&[0, 1, 2], 4.0, 0.5, 1.0, 1.0);
    let nets = nets(&ids, &sheets);
    let control = SolveControl::default();
    for (halo, dropped) in [
        (
            0.25,
            vec![["n0000", "n0001"], ["n0000", "n0002"], ["n0001", "n0002"]],
        ),
        (0.5, vec![["n0000", "n0002"]]),
    ] {
        let found = extract_windowed(
            &nets,
            &panels,
            &GROUNDED,
            &window(halo, f64::INFINITY),
            &control,
            DBU_UM,
        )
        .unwrap();
        let named: Vec<[&str; 2]> = found.solve.dropped_pairs().collect();
        assert_eq!(named, dropped, "halo {halo}");
        let network = &found.extraction.network;
        check(network);
        for [a, b] in &dropped {
            assert_eq!(between(network, a, b), 0.0, "{a} and {b}");
        }
        // A pair is dropped exactly when the network joins none of it.
        for (i, a) in ids.iter().enumerate() {
            for (j, b) in ids.iter().enumerate().skip(i + 1) {
                let pair = [a.as_str(), b.as_str()];
                let named = found.solve.dropped_pairs().any(|[x, y]| x == a && y == b);
                assert_eq!(named, dropped.contains(&pair), "{pair:?}");
                assert_eq!(
                    between(network, a, b) > 0.0,
                    found.solve.matrix[i][j] < 0.0 && !named,
                    "{a} and {b}"
                );
            }
        }
        sums_to_matrix(&found, &ids);
    }
}

#[test]
fn conductors_out_of_byte_order_are_matched_by_name() {
    // Drawn `m`, `a`, `z`: the order of the mesh is not byte order, which
    // is that of the windowed matrix.
    let shapes = vec![
        rect_shape("m", 0.0, 0.0, 10.0, 0.5),
        rect_shape("a", 0.0, 1.0, 10.0, 1.5),
        rect_shape("z", 0.0, 2.0, 10.0, 2.5),
    ];
    let panels = thin(shapes, 0.5);
    assert_eq!(panels.conductors, ["m", "a", "z"]);
    // The nets in another order again.
    let order = ["z".to_owned(), "m".to_owned(), "a".to_owned()];
    let sheets = [
        sheet("z", 2.0, 10.0, 0.5, 2.5),
        sheet("m", 0.0, 10.0, 0.5, 2.5),
        sheet("a", 1.0, 10.0, 0.5, 2.5),
    ];
    let nets = nets(&order, &sheets);
    let control = SolveControl::default();
    let reference = extract(&nets, &panels, &dense(&panels, &GROUNDED), DBU_UM).unwrap();
    let whole = extract_windowed(
        &nets,
        &panels,
        &GROUNDED,
        &window(f64::INFINITY, 2.5),
        &control,
        DBU_UM,
    )
    .unwrap();
    let error = difference(&reference.network, &whole.extraction.network);
    println!("byte order against mesh order: {error:.2e}");
    assert!(error <= TOLERANCE, "{error:e}");
    sums_to_matrix(&whole, &order);

    let found = extract_windowed(
        &nets,
        &panels,
        &GROUNDED,
        &window(0.75, 2.5),
        &control,
        DBU_UM,
    )
    .unwrap();
    check(&found.extraction.network);
    // `z` is two pitches from `m`: dropped; each reaches `a` between them.
    assert_eq!(
        found.solve.dropped_pairs().collect::<Vec<_>>(),
        [["m", "z"]]
    );
    // Each net's capacitance is its own row of the matrix, by name: the
    // middle line `a` couples to both outer lines, `m` and `z`, which do
    // not couple.
    let matrix = net_matrix(&found.extraction);
    assert_eq!(matrix[0][1], 0.0);
    assert!(matrix[0][2] < 0.0 && matrix[1][2] < 0.0, "{matrix:?}");
    assert_eq!(between(&found.extraction.network, "m", "z"), 0.0);
    assert!(between(&found.extraction.network, "a", "z") > 0.0);
    assert!(between(&found.extraction.network, "a", "m") > 0.0);
    // And its capacitance to ground is the row sum of its own row.
    let place: Vec<usize> = order
        .iter()
        .map(|id| found.solve.conductors.iter().position(|c| c == id).unwrap())
        .collect();
    let own: f64 = found
        .extraction
        .network
        .elements()
        .iter()
        .filter(|e| {
            matches!(e.kind, Kind::Capacitance(_)) && e.a.starts_with("z:") && e.b.is_none()
        })
        .map(|e| e.kind.value())
        .sum();
    let ground = found.solve.matrix[place[0]].iter().sum::<f64>();
    assert!(
        (own - ground).abs() <= TOLERANCE * found.solve.matrix[place[1]][place[1]],
        "{own:e} against {ground:e}"
    );
}

#[test]
fn a_negative_node_share_and_an_inconsistent_matrix_are_errors() {
    let control = SolveControl::default();
    // Two thick wires 10 µm long, 0.5 µm apart, in 0.5 µm cells under
    // 1 µm panels: a node of each keeps a negative sum, as in the dense
    // path, with every window the whole mesh.
    let panels = cut(
        vec![
            rect_shape("a", 0.0, 0.0, 10.0, 1.0),
            rect_shape("v", 0.0, 1.5, 10.0, 2.5),
        ],
        1.0,
        SurfaceConvention::FiniteThickness,
    );
    let pair = ["a".to_owned(), "v".to_owned()];
    let sheets = [
        sheet("a", 0.0, 10.0, 1.0, 0.5),
        sheet("v", 1.5, 10.0, 1.0, 0.5),
    ];
    let wires = nets(&pair, &sheets);
    for (halo, section) in [(f64::INFINITY, f64::INFINITY), (10.0, 5.0)] {
        let error = extract_windowed(
            &wires,
            &panels,
            &GROUNDED,
            &window(halo, section),
            &control,
            DBU_UM,
        )
        .unwrap_err();
        assert!(
            matches!(
                &error,
                Error::NegativeShare { node, other: Some(other), value, tolerance }
                    if node == "a:1" && other == "v" && value < tolerance
            ),
            "{error}"
        );
    }
    // One panel a sheet, a 1 by 1 sheet 0.05 under the middle of a 2 by 2
    // sheet, gives a negative capacitance to infinity: refused, not clamped.
    let mut panels = thin(vec![rect_shape("large", 0.0, 0.0, 2.0, 2.0)], f64::INFINITY);
    let mut small = thin(vec![rect_shape("small", 0.5, 0.5, 1.5, 1.5)], f64::INFINITY);
    let mut panel = small.panels.remove(0);
    panel.conductor = 1;
    for vertex in &mut panel.vertices {
        vertex[2] -= 0.05e-6;
    }
    panels.panels.push(panel);
    panels.conductors.push("small".to_owned());
    let large = ["large".to_owned()];
    let sheets = [sheet("large", 0.0, 2.0, 2.0, 2.0)];
    let one = nets(&large, &sheets);
    let error = extract_windowed(
        &one,
        &panels,
        &OPEN,
        &window(f64::INFINITY, f64::INFINITY),
        &control,
        DBU_UM,
    )
    .unwrap_err();
    assert!(
        matches!(
            &error,
            Error::Window(WindowError::Inconsistent { row: 1, column: 1, value }) if *value < 0.0
        ),
        "{error}"
    );
}

#[test]
fn the_faults_of_the_nets_and_of_the_control_are_those_of_the_dense_path() {
    // Each is found before any window is solved.
    let control = SolveControl::default();
    let panels = thin(bus(2, 2.0, 0.5, 1.0), 0.5);
    let sheets = [
        sheet("n0000", 0.0, 2.0, 0.5, 1.0),
        sheet("n0001", 1.0, 2.0, 0.5, 1.0),
    ];
    let both = ids(&[0, 1]);
    let one = ids(&[0]);
    assert_eq!(
        extract_windowed(
            &[Net {
                conductor: "none",
                sheet: &sheets[0],
            }],
            &panels,
            &GROUNDED,
            &window(1.0, f64::INFINITY),
            &control,
            DBU_UM,
        )
        .unwrap_err(),
        Error::UnknownConductor {
            net: 0,
            conductor: "none".into()
        }
    );
    assert_eq!(
        extract_windowed(
            &nets(&both, &sheets),
            &panels,
            &GROUNDED,
            &window(1.0, f64::INFINITY),
            &control,
            0.0
        )
        .unwrap_err(),
        Error::InvalidDatabaseUnit(0.0)
    );
    // A sheet of other shapes puts the panels off it.
    let elsewhere = sheet("n0000", 5.0, 2.0, 0.5, 1.0);
    assert_eq!(
        extract_windowed(
            &[Net {
                conductor: "n0000",
                sheet: &elsewhere
            }],
            &panels,
            &GROUNDED,
            &window(1.0, f64::INFINITY),
            &control,
            DBU_UM
        )
        .unwrap_err(),
        Error::PanelOffSheet { panel: 0 }
    );
    assert!(matches!(
        extract_windowed(
            &nets(&one, &sheets),
            &panels,
            &GROUNDED,
            &window(-1.0, f64::INFINITY),
            &control,
            DBU_UM
        )
        .unwrap_err(),
        Error::Window(WindowError::InvalidHalo(-1.0))
    ));
}

/// The elements in network order, with the exact bits of each value.
fn bits(found: &WindowedExtraction) -> Vec<(u64, String, Option<String>)> {
    found
        .extraction
        .network
        .elements()
        .iter()
        .map(|e| (e.kind.value().to_bits(), e.a.clone(), e.b.clone()))
        .collect()
}

#[test]
fn the_network_does_not_depend_on_the_order_of_the_shapes_or_of_the_nets() {
    let shapes = bus(4, 4.0, 0.5, 1.0);
    let ids = ids(&[0, 1, 2]);
    let sheets = sheets(&[0, 1, 2], 4.0, 0.5, 1.0, 1.0);
    let lines = || ids.clone();
    let control = window(1.5, 2.0);
    let run = |shapes: &[Shape], nets: &[Net<'_>]| {
        extract_windowed(
            nets,
            &thin(shapes.to_vec(), 0.5),
            &GROUNDED,
            &control,
            &SolveControl::default(),
            DBU_UM,
        )
        .unwrap()
    };
    let first = run(&shapes, &nets(&ids, &sheets));
    let mut shuffled: Vec<Shape> = [3, 0, 2, 1].map(|i| shapes[i].clone()).to_vec();
    for _ in 0..4 {
        shuffled.rotate_left(1);
        let other = run(&shuffled, &nets(&ids, &sheets));
        // The network, its nodes and the solve: the same bits.
        assert_eq!(first, other);
        assert_eq!(bits(&first), bits(&other));
    }
    // The nets in another order: the nodes of the nets change places and
    // every element is the one of the other order, between the same names.
    let other = lines();
    let other = [other[2].clone(), other[0].clone(), other[1].clone()];
    let swapped = run(
        &shapes,
        &nets(
            &other,
            &[sheets[2].clone(), sheets[0].clone(), sheets[1].clone()],
        ),
    );
    assert_eq!(
        names(&swapped.extraction.network)[0..6],
        names(&first.extraction.network)[12..18]
    );
    let keys = |found: &WindowedExtraction| {
        elements(&found.extraction.network)
            .into_keys()
            .collect::<Vec<_>>()
    };
    assert_eq!(keys(&first), keys(&swapped), "other elements");
    let error = common_difference(&first.extraction.network, &swapped.extraction.network);
    println!("nets in another order: {error:.2e}");
    assert!(error <= TOLERANCE, "{error:e}");
    assert_eq!(swapped.solve, first.solve);
    check(&swapped.extraction.network);
}

mod multilayer {
    use super::*;
    use pex::resistance::{extract_multilayer_mesh, MultilayerExtraction, RefineRegion, ViaCut};
    use pex::stackup::ViaLayer;

    const RSQ: [f64; 3] = [10.0, 5.0, 2.0];
    const R_VIA: f64 = 100.0;

    /// A via cut: the lower layer from 0, and the `x` of its centre and
    /// the `y` of the wire.
    type Cut = (usize, f64, f64);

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

    /// One wire 1 µm wide of a net: its layer (from 0), its ends along
    /// `x`, its bottom edge `y`, and the terminals at its left and right
    /// ends.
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

    /// The stitched extraction of the `layers` joined by `cuts`, the
    /// `(lower layer from 0, x of the centre, y of the wire)`, in a mesh
    /// of `cell` µm.
    fn stitch(layers: &[(&str, &Conductor)], cuts: &[Cut], cell: f64) -> MultilayerExtraction {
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
        let cuts: Vec<ViaCut> = cuts
            .iter()
            .map(|&(lower, x, y)| ViaCut {
                layer: &vias[lower],
                centre: Point::new(dbu(x), dbu(y + 0.5)),
            })
            .collect();
        extract_multilayer_mesh(
            layers,
            &cuts,
            DBU_UM,
            &MeshControl { max_cell, regions },
            &Solver::default(),
        )
        .unwrap()
    }

    /// The stitched extraction of a net of `runs` joined by `cuts`, in a
    /// mesh of `cell` µm.
    fn build(runs: &[Run], cuts: &[Cut], cell: f64) -> MultilayerExtraction {
        let conductors: Vec<_> = runs.iter().map(|r| (r.name(), r.conductor())).collect();
        let layers: Vec<_> = conductors.iter().map(|(n, c)| (n.as_str(), c)).collect();
        stitch(&layers, cuts, cell)
    }

    /// The panel mesh of the `nets`, each its conductor ID and its runs,
    /// as thin sheets with no panel wider than `edge` µm.
    fn mesh_of(nets: &[(&str, &[Run])], edge: f64) -> PanelMesh {
        let geometry = Geometry {
            stackup: process(),
            dbu_um: DBU_UM,
            surface: SurfaceConvention::ThinSheet,
            shapes: nets
                .iter()
                .flat_map(|(id, runs)| runs.iter().map(|r| r.shape(id)))
                .collect(),
        };
        cut_panels(
            &geometry,
            &PanelMeshControl {
                max_edge_um: edge,
                edge_grading: 0,
            },
        )
        .unwrap()
    }

    /// `M1` from 0 to 50 µm and `M2` from 49 to 99 µm, one cut where they
    /// overlap, and a victim on `M1` beside them the whole way.
    fn aggressor_and_victim() -> (Vec<Run>, Vec<Run>, Vec<Cut>) {
        (
            vec![
                run(0, 0.0, 50.0, 0.0).left("a_in"),
                run(1, 49.0, 99.0, 0.0).right("a_out"),
            ],
            vec![run(0, 0.0, 99.0, 1.5).left("v_in").right("v_out")],
            vec![(0, 49.5, 0.0)],
        )
    }

    #[test]
    fn a_shared_via_landing_is_independent_of_shape_order() {
        // Both M1 strips contribute ground capacitance to the same landing.
        let mut runs = [
            run(0, 0.0, 2.4, 0.0).left("a_in"),
            run(0, 2.6, 5.0, 0.0).right("a_out"),
            run(1, 1.5, 3.5, 0.0),
        ];
        let extraction = build(&runs, &[(0, 2.5, 0.0)], 0.5);
        let nets = [MultilayerNet {
            conductor: "a",
            extraction: &extraction,
        }];
        let join = |runs: &[Run]| {
            extract_windowed_multilayer(
                &nets,
                &mesh_of(&[("a", runs)], 0.25),
                &GROUNDED,
                &window(1.5, 2.5),
                &SolveControl::default(),
                process(),
                DBU_UM,
            )
            .unwrap()
        };
        let first = join(&runs);
        runs.swap(0, 1);
        let swapped = join(&runs);
        check(&first.extraction.network);
        sums_to_matrix(&first, &["a".into()]);
        assert_eq!(bits(&first), bits(&swapped));
        assert_eq!(first, swapped);
    }

    #[test]
    fn a_link_between_two_terminals_is_an_element_between_them_in_both_joins() {
        // A rectangle terminal lies under the landing of each of two cuts
        // whose footprints touch on `M1`: the sheet from one landing to the
        // other joins the two terminals, the last of the links of the
        // extraction. It is one branch between the two kept nodes, in the
        // dense join and from windows alike.
        let runs = [run(0, 0.0, 2.0, 5.0), run(1, 0.0, 2.0, 5.0)];
        let cuts = [(0, 0.5, 5.0), (0, 1.5, 5.0)];
        let patch = |name: &str, x: f64| {
            Terminal::rect(
                name,
                Point::new(dbu(x), dbu(5.1)),
                Point::new(dbu(x + 0.3), dbu(5.9)),
            )
        };
        let mut low = runs[0].conductor();
        low.terminals = vec![patch("p", 0.1), patch("q", 1.6)];
        let high = runs[1].conductor();
        let extraction = stitch(&[("M1", &low), ("M2", &high)], &cuts, 0.25);
        let nets = [MultilayerNet {
            conductor: "a",
            extraction: &extraction,
        }];
        let panels = mesh_of(&[("a", &runs)], 1.0);
        let control = SolveControl::default();
        let dense = extract_multilayer(
            &nets,
            &panels,
            &solve(&panels, &GROUNDED, &control).unwrap(),
            process(),
            DBU_UM,
        )
        .unwrap();
        let whole = extract_windowed_multilayer(
            &nets,
            &panels,
            &GROUNDED,
            &window(f64::INFINITY, 20.0),
            &control,
            process(),
            DBU_UM,
        )
        .unwrap()
        .extraction;
        let conductances_of = |network: &Network| -> Vec<Element> {
            network
                .elements()
                .into_iter()
                .filter(|e| matches!(e.kind, Kind::Conductance(_)))
                .collect()
        };
        for found in [&dense, &whole] {
            check(&found.network);
            assert_eq!(names(&found.network), ["a:M2:0", "a:M2:1", "p", "q"]);
            assert_eq!(
                found.nets,
                [NetNodes {
                    terminals: vec![2, 3],
                    cells: vec![0, 1]
                }]
            );
            let resistive = conductances_of(&found.network);
            let branches: Vec<_> = resistive
                .iter()
                .map(|e| (e.a.as_str(), e.b.as_deref()))
                .collect();
            // The landings on `M2`, each cut from its landing, and `p` to `q`.
            assert_eq!(
                branches,
                [
                    ("a:M2:0", Some("a:M2:1")),
                    ("a:M2:0", Some("p")),
                    ("a:M2:1", Some("q")),
                    ("p", Some("q")),
                ]
            );
            for cut in &resistive[1..3] {
                assert!((cut.kind.value() * R_VIA - 1.0).abs() <= 1e-12);
            }
            // At direct current the resistance from `p` to `q` is that of
            // the resistance extraction.
            let g = conductance(&found.network);
            let inner: Vec<Vec<f64>> = (0..2).map(|k| (0..2).map(|m| g[k][m]).collect()).collect();
            let x = solve_dense(&inner, &[-g[0][2], -g[1][2]]);
            let current = g[2][2] + x.iter().zip(0..2).map(|(&v, k)| g[2][k] * v).sum::<f64>();
            let expected = extraction.network.effective_resistance_at(0, 1);
            assert!((1.0 / current - expected).abs() <= 1e-9 * expected);
        }
        // The resistive elements are the same in both joins, bit for bit.
        assert_eq!(
            conductances_of(&dense.network),
            conductances_of(&whole.network)
        );
    }

    #[test]
    fn the_vertices_supply_the_panel_height_for_layer_lookup() {
        let runs = [
            run(0, 0.0, 4.0, 0.0).left("a_in"),
            run(1, 2.0, 6.0, 0.0).right("a_out"),
        ];
        let extraction = build(&runs, &[(0, 3.0, 0.0)], 1.0);
        let nets = [MultilayerNet {
            conductor: "a",
            extraction: &extraction,
        }];
        let join = |panels: &PanelMesh| {
            extract_windowed_multilayer(
                &nets,
                panels,
                &GROUNDED,
                &window(1.5, 2.0),
                &SolveControl::default(),
                process(),
                DBU_UM,
            )
            .unwrap()
        };
        let mut panels = mesh_of(&[("a", &runs)], 0.5);
        let original = join(&panels);
        for panel in &mut panels.panels {
            panel.centroid[2] = 0.0;
        }
        assert_eq!(original, join(&panels));
    }

    #[test]
    fn a_multilayer_net_is_joined_from_windows_in_each_medium() {
        let (a, v, cuts) = aggressor_and_victim();
        let aggressor = build(&a, &cuts, 5.0);
        let victim = build(&v, &[], 5.0);
        let nets = [
            MultilayerNet {
                conductor: "a",
                extraction: &aggressor,
            },
            MultilayerNet {
                conductor: "v",
                extraction: &victim,
            },
        ];
        let panels = mesh_of(&[("a", &a), ("v", &v)], 5.0);
        let control = SolveControl::default();
        let layered = StratifiedMedium::new(process(), 3.0, Backside::Ground).unwrap();
        for layered in [None, Some(&layered)] {
            // The dense network of the same nets, in the same medium.
            let maxwell = match layered {
                None => solve(&panels, &GROUNDED, &control),
                Some(medium) => solve_stratified(&panels, medium, &control),
            }
            .unwrap();
            let reference =
                extract_multilayer(&nets, &panels, &maxwell, process(), DBU_UM).unwrap();
            check(&reference.network);
            let whole = match layered {
                None => extract_windowed_multilayer(
                    &nets,
                    &panels,
                    &GROUNDED,
                    &window(f64::INFINITY, f64::INFINITY),
                    &control,
                    process(),
                    DBU_UM,
                ),
                Some(medium) => extract_windowed_multilayer_stratified(
                    &nets,
                    &panels,
                    medium,
                    &window(f64::INFINITY, f64::INFINITY),
                    &control,
                    process(),
                    DBU_UM,
                ),
            }
            .unwrap();
            assert_eq!(names(&whole.extraction.network), names(&reference.network));
            let error = difference(&reference.network, &whole.extraction.network);
            println!(
                "multilayer, {}: whole, {error:.2e}",
                if layered.is_some() {
                    "stratified"
                } else {
                    "homogeneous"
                }
            );
            assert!(error <= TOLERANCE, "{error:e}");

            // Sections of 20 µm, so that the far end of the aggressor is
            // in no window of its near end, and a halo that lacks the far
            // end of the victim.
            for (halo, section) in [(f64::INFINITY, 20.0), (10.0, 20.0)] {
                let found = match layered {
                    None => extract_windowed_multilayer(
                        &nets,
                        &panels,
                        &GROUNDED,
                        &window(halo, section),
                        &control,
                        process(),
                        DBU_UM,
                    ),
                    Some(medium) => extract_windowed_multilayer_stratified(
                        &nets,
                        &panels,
                        medium,
                        &window(halo, section),
                        &control,
                        process(),
                        DBU_UM,
                    ),
                }
                .unwrap();
                check(&found.extraction.network);
                sums_to_matrix(&found, &["a".to_owned(), "v".to_owned()]);
                // At direct current the terminals of the aggressor draw
                // what its resistance extraction says: the cut is the one
                // resistor between the layers, and the victim floats.
                let g = conductance(&found.extraction.network);
                let NetNodes { terminals, cells } = &found.extraction.nets[0];
                let inner: Vec<Vec<f64>> = cells
                    .iter()
                    .map(|&k| cells.iter().map(|&m| g[k][m]).collect())
                    .collect();
                let x = solve_dense(
                    &inner,
                    &cells
                        .iter()
                        .map(|&k| -g[k][terminals[0]])
                        .collect::<Vec<_>>(),
                );
                let current: f64 = g[terminals[0]][terminals[0]]
                    + x.iter()
                        .zip(cells)
                        .map(|(&v, &k)| g[terminals[0]][k] * v)
                        .sum::<f64>();
                let (r, expected) = (
                    1.0 / current,
                    aggressor.network.effective_resistance_at(0, 1),
                );
                assert!(
                    (r - expected).abs() <= 1e-9 * expected,
                    "{r} against {expected}"
                );
                let error = difference(&reference.network, &found.extraction.network);
                println!(
                    "multilayer, {}: halo {halo}, sections of {section} um, against dense {error:.2e}",
                    if layered.is_some() { "stratified" } else { "homogeneous" }
                );
            }
        }
    }

    #[test]
    fn a_stratified_medium_is_joined_from_windows() {
        let panels = thin(bus(4, 4.0, 0.5, 1.0), 0.5);
        let ids = ids(&[0, 1, 2, 3]);
        let sheets = sheets(&[0, 1, 2, 3], 4.0, 0.5, 1.0, 1.0);
        let nets = nets(&ids, &sheets);
        let medium = StratifiedMedium::new(stackup(), 3.0, Backside::Ground).unwrap();
        let control = SolveControl::default();
        let maxwell = solve_stratified(&panels, &medium, &control).unwrap();
        let reference = extract(&nets, &panels, &maxwell, DBU_UM).unwrap();
        let whole = extract_windowed_stratified(
            &nets,
            &panels,
            &medium,
            &window(f64::INFINITY, 2.0),
            &control,
            DBU_UM,
        )
        .unwrap();
        assert_eq!(whole.solve.windows, 8);
        let error = difference(&reference.network, &whole.extraction.network);
        println!("stratified, sections of 2 um: {error:.2e}");
        assert!(error <= TOLERANCE, "{error:e}");

        // A halo of 0.75 µm reaches the next line and not the one beyond.
        let found = extract_windowed_stratified(
            &nets,
            &panels,
            &medium,
            &window(0.75, f64::INFINITY),
            &control,
            DBU_UM,
        )
        .unwrap();
        check(&found.extraction.network);
        let same =
            solve_windowed_stratified(&panels, &medium, &window(0.75, f64::INFINITY), &control)
                .unwrap();
        assert_eq!(found.solve, same);
        assert_eq!(
            found.solve.dropped_pairs().collect::<Vec<_>>(),
            [["n0000", "n0002"], ["n0000", "n0003"], ["n0001", "n0003"]]
        );
        assert_eq!(between(&found.extraction.network, "n0000", "n0003"), 0.0);
        sums_to_matrix(&found, &ids);
    }
}

#[test]
fn the_dc_resistance_of_a_net_is_that_of_its_sheet() {
    // At direct current the terminals of each net draw what its resistance
    // extraction says, the other nets floating as they only couple.
    let panels = nine_lines();
    let lines = [0, 4, 8];
    let ids = ids(&lines);
    let sheets = sheets(&lines, 10.0, 0.5, 1.0, 2.5);
    let found = extract_windowed(
        &nets(&ids, &sheets),
        &panels,
        &GROUNDED,
        &window(1.5, 2.5),
        &SolveControl::default(),
        DBU_UM,
    )
    .unwrap();
    let g = conductance(&found.extraction.network);
    for (net, sheet) in sheets.iter().enumerate() {
        let NetNodes { terminals, cells } = &found.extraction.nets[net];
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
        }
    }
}
