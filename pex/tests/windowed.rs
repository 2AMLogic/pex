//! Windowed capacitance extraction against the dense solve of the same mesh.
//! Lengths are micrometres, drawn in a database unit of 1 nm.

use pex::capacitance::{
    mesh, solve, solve_stratified, solve_windowed, solve_windowed_stratified, Backside, Boundary,
    Geometry, Maxwell, Medium, MeshControl, PanelMesh, Shape, SolveControl, SolveError,
    StratifiedMedium, SurfaceConvention, WindowControl, WindowError, Windowed,
};
use pex::resistance::Point;
use pex::stackup::Stackup;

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
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = 0.0
"#;

/// Largest error allowed at each halo, over ground and open, and at each
/// section side: the measured values, rounded up.
const BOUNDS_GROUNDED: [f64; 6] = [2.2e-2, 9.6e-3, 5.1e-3, 2.0e-3, 1.2e-3, 1e-9];
const BOUNDS_OPEN: [f64; 6] = [8.9e-2, 4.6e-2, 2.9e-2, 2.1e-2, 2.1e-2, 1e-9];
const BOUNDS_SECTION: [f64; 4] = [1e-9, 4e-4, 9e-4, 1.5e-3];

const GROUNDED: Medium = Medium {
    epsilon_r: 3.9,
    boundary: Boundary::GroundPlane { z_um: 0.0 },
};

const OPEN: Medium = Medium {
    epsilon_r: 3.9,
    boundary: Boundary::Open,
};

fn stackup() -> Stackup {
    Stackup::from_toml(STACKUP).unwrap()
}

/// A rectangle on M1 from `(x0, y0)` to `(x1, y1)` micrometres.
fn rect(conductor: &str, x0: f64, y0: f64, x1: f64, y1: f64) -> Shape {
    let at = |x: f64, y: f64| Point::new((x * 1000.0).round() as i64, (y * 1000.0).round() as i64);
    Shape {
        layer: "M1".to_owned(),
        conductor: conductor.to_owned(),
        outline: vec![at(x0, y0), at(x1, y0), at(x1, y1), at(x0, y1)],
        holes: Vec::new(),
    }
}

/// `count` lines along `x`, `length` long, `width` wide, `pitch` apart,
/// named so that byte order is the order across the bus.
fn bus(count: usize, length: f64, width: f64, pitch: f64) -> Vec<Shape> {
    (0..count)
        .map(|i| {
            let y = i as f64 * pitch;
            rect(&format!("n{i:04}"), 0.0, y, length, y + width)
        })
        .collect()
}

fn thin(shapes: Vec<Shape>, cell: f64) -> PanelMesh {
    let stackup = stackup();
    let geometry = Geometry {
        stackup: &stackup,
        dbu_um: 0.001,
        surface: SurfaceConvention::ThinSheet,
        floating: Default::default(),
        shapes,
    };
    let control = MeshControl {
        max_edge_um: cell,
        edge_grading: 0,
    };
    mesh(&geometry, &control).unwrap()
}

fn window(halo_um: f64, section_um: f64) -> WindowControl {
    WindowControl {
        halo_um,
        section_um,
        threads: 1,
    }
}

fn dense(panels: &PanelMesh, medium: &Medium) -> Maxwell {
    solve(panels, medium, &SolveControl::default()).unwrap()
}

fn windowed(panels: &PanelMesh, medium: &Medium, control: WindowControl) -> Windowed {
    let result = solve_windowed(panels, medium, &control, &SolveControl::default()).unwrap();
    check_invariants(&result);
    result
}

/// Symmetric, no positive coupling and no negative row sum.
fn check_invariants(result: &Windowed) {
    let c = &result.matrix;
    let floor = 1e-12 * (0..c.len()).map(|i| c[i][i]).fold(0.0, f64::max);
    for (i, row) in c.iter().enumerate() {
        assert!(row.iter().sum::<f64>() >= -floor, "row {i}");
        for (j, &value) in row.iter().enumerate() {
            assert_eq!(value.to_bits(), c[j][i].to_bits(), "C[{i}][{j}]");
            assert!(i == j || value <= floor, "C[{i}][{j}] = {value:e}");
        }
    }
}

/// Largest `|a − b| / √(b_ii b_jj)`, rows and columns matched by conductor.
fn error(result: &Windowed, reference: &Maxwell) -> f64 {
    let index: Vec<usize> = result
        .conductors
        .iter()
        .map(|name| reference.conductors.iter().position(|r| r == name).unwrap())
        .collect();
    let b = &reference.matrix;
    let mut worst = 0.0_f64;
    for (i, &p) in index.iter().enumerate() {
        for (j, &q) in index.iter().enumerate() {
            let scale = (b[p][p] * b[q][q]).sqrt();
            worst = worst.max((result.matrix[i][j] - b[p][q]).abs() / scale);
        }
    }
    worst
}

fn nine_lines() -> PanelMesh {
    thin(bus(9, 10.0, 0.5, 1.0), 0.5)
}

#[test]
fn a_halo_over_the_whole_layout_reproduces_the_dense_matrix() {
    let panels = nine_lines();
    assert_eq!(panels.panels.len(), 180);
    for medium in [GROUNDED, OPEN] {
        let reference = dense(&panels, &medium);
        for section in [f64::INFINITY, 2.5] {
            let result = windowed(&panels, &medium, window(f64::INFINITY, section));
            assert!(result.complete && result.dropped.is_empty());
            assert_eq!(result.largest_window, 180);
            assert!(error(&result, &reference) < 1e-9);
        }
    }
}

#[test]
fn a_stratified_medium_is_windowed_too() {
    let panels = thin(bus(4, 4.0, 0.5, 1.0), 0.5);
    let medium = StratifiedMedium::new(&stackup(), 3.0, Backside::Ground).unwrap();
    let control = SolveControl::default();
    let reference = solve_stratified(&panels, &medium, &control).unwrap();
    let full = window(f64::INFINITY, f64::INFINITY);
    let result = solve_windowed_stratified(&panels, &medium, &full, &control).unwrap();
    check_invariants(&result);
    assert!(error(&result, &reference) < 1e-9);
}

#[test]
fn the_error_falls_as_the_halo_grows() {
    let panels = nine_lines();
    for (name, medium, bounds) in [
        ("ground plane at z = 0", GROUNDED, BOUNDS_GROUNDED),
        ("open", OPEN, BOUNDS_OPEN),
    ] {
        let reference = dense(&panels, &medium);
        let mut last = f64::INFINITY;
        for (halo, bound) in [0.5, 1.5, 2.5, 4.5, 6.5, 7.5].into_iter().zip(bounds) {
            let result = windowed(&panels, &medium, window(halo, f64::INFINITY));
            let found = error(&result, &reference);
            let asymmetry = result.asymmetry.unwrap().relative;
            println!(
                "{name}: halo {halo} um, error {found:.2e}, asymmetry {asymmetry:.2e}, \
                 largest window {}",
                result.largest_window
            );
            assert!(found <= bound, "{name} halo {halo}: {found:e}");
            assert!(found <= last + 1e-12, "{name} halo {halo}: {found:e}");
            last = found;
        }
        assert!(last < 1e-9);
    }
}

#[test]
fn a_long_conductor_divided_into_sections_adds_up() {
    // The halo takes all three lines across the bus, so what a window
    // lacks is the far length of the lines alone.
    let panels = thin(bus(3, 40.0, 0.5, 1.0), 0.5);
    let reference = dense(&panels, &GROUNDED);
    let sides = [40.0, 20.0, 10.0, 5.0];
    for (section, bound) in sides.into_iter().zip(BOUNDS_SECTION) {
        let result = windowed(&panels, &GROUNDED, window(4.0, section));
        let found = error(&result, &reference);
        println!(
            "section {section} um: {} windows, largest {}, error {found:.2e}",
            result.windows, result.largest_window
        );
        assert_eq!(result.windows, 3 * (40.0 / section) as usize);
        assert!(result.dropped.is_empty());
        assert!(found <= bound, "section {section}: {found:e}");
    }
}

#[test]
fn a_bus_above_the_dense_limit_is_extracted() {
    let lines = 260;
    let panels = thin(bus(lines, 4.0, 0.5, 1.0), 0.25);
    assert!(panels.panels.len() > 8192);
    let control = SolveControl::default();
    assert!(matches!(
        solve(&panels, &GROUNDED, &control),
        Err(SolveError::TooManyPanels { .. })
    ));
    // A halo of the whole bus is a window above the limit, and is refused.
    assert!(matches!(
        solve_windowed(
            &panels,
            &GROUNDED,
            &window(f64::INFINITY, f64::INFINITY),
            &control
        ),
        Err(WindowError::Solve {
            conductor: Some(_),
            error: SolveError::TooManyPanels { .. }
        })
    ));

    let result = windowed(&panels, &GROUNDED, window(2.5, f64::INFINITY));
    // Nine lines solved dense, on the same cells; line 4 is an inner line.
    let small = dense(&thin(bus(9, 4.0, 0.5, 1.0), 0.25), &GROUNDED);
    let c = &result.matrix;
    let (own, next) = (small.matrix[4][4], small.matrix[4][5]);
    let mut spread = [0.0_f64; 2];
    let mut against = [0.0_f64; 2];
    for i in 4..lines - 4 {
        for (k, (value, first, reference)) in
            [(c[i][i], c[4][4], own), (c[i][i + 1], c[4][5], next)]
                .into_iter()
                .enumerate()
        {
            spread[k] = spread[k].max((value / first - 1.0).abs());
            against[k] = against[k].max((value / reference - 1.0).abs());
        }
    }
    println!(
        "bus of {lines} lines, {} panels: self spread {:.1e}, neighbour spread {:.1e}; \
         against dense: self {:.2e}, neighbour {:.2e}",
        panels.panels.len(),
        spread[0],
        spread[1],
        against[0],
        against[1]
    );
    assert!(spread[0] < 1e-8 && spread[1] < 1e-8, "{spread:?}");
    assert!(against[0] < 1e-4 && against[1] < 6e-4, "{against:?}");
}

#[test]
fn a_halo_short_of_the_nearest_neighbour_drops_the_coupling_and_says_so() {
    let panels = thin(bus(3, 4.0, 0.5, 1.0), 0.5);
    let result = windowed(&panels, &GROUNDED, window(0.25, f64::INFINITY));
    assert_eq!(result.control.halo_um, 0.25);
    assert!(!result.complete);
    assert_eq!(result.dropped, [[0, 1], [0, 2], [1, 2]]);
    assert_eq!(result.asymmetry, None);
    for (i, row) in result.matrix.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            assert_eq!(value == 0.0, i != j, "C[{i}][{j}] = {value:e}");
        }
    }
    // At the spacing itself the neighbour is inside.
    let reaching = windowed(&panels, &GROUNDED, window(0.5, f64::INFINITY));
    assert_eq!(reaching.dropped, [[0, 2]]);
    assert!(reaching.matrix[0][1] < 0.0);
}

#[test]
fn both_windowed_solvers_refuse_ambiguous_conductor_ids() {
    let mut panels = thin(
        vec![
            rect("a", 0.0, 0.0, 4.0, 0.5),
            rect("far", 0.0, 4.0, 4.0, 4.5),
            rect("b", 0.0, 1.0, 4.0, 1.5),
        ],
        0.5,
    );
    // Only the first strip couples to b. The other would report the
    // same pair of names as dropped.
    panels.conductors[1] = "a".into();
    let window = window(0.75, f64::INFINITY);
    let control = SolveControl::default();
    let layered = StratifiedMedium::new(&stackup(), 3.0, Backside::Ground).unwrap();
    let expected = WindowError::DuplicateConductorId {
        conductor: "a".into(),
    };
    assert_eq!(
        solve_windowed(&panels, &GROUNDED, &window, &control).unwrap_err(),
        expected
    );
    assert_eq!(
        solve_windowed_stratified(&panels, &layered, &window, &control).unwrap_err(),
        expected
    );
}

#[test]
fn a_grounded_shield_reduces_the_coupling_as_the_dense_solve_says() {
    let line = |name, y| rect(name, 0.0, y, 6.0, y + 0.5);
    let bare = thin(vec![line("a", 0.0), line("b", 2.0)], 0.25);
    let shielded = thin(
        vec![line("a", 0.0), line("b", 2.0), line("shield", 1.0)],
        0.25,
    );
    let control = window(2.0, f64::INFINITY);
    let without = windowed(&bare, &GROUNDED, control).matrix[0][1];
    let result = windowed(&shielded, &GROUNDED, control);
    let with = result.matrix[0][1];
    let reference = dense(&shielded, &GROUNDED);
    println!("coupling without shield {without:e} F, with {with:e} F");
    assert!(with.abs() < 0.5 * without.abs());
    assert!(error(&result, &reference) < 1e-9);
}

#[test]
fn any_order_of_the_shapes_gives_the_same_bits() {
    let shapes = bus(5, 4.0, 0.5, 1.0);
    let mut shuffled: Vec<Shape> = [3, 0, 4, 2, 1].map(|i| shapes[i].clone()).to_vec();
    let control = window(1.5, 2.0);
    let first = windowed(&thin(shapes, 0.5), &GROUNDED, control);
    for _ in 0..3 {
        shuffled.rotate_left(1);
        let other = windowed(&thin(shuffled.clone(), 0.5), &GROUNDED, control);
        // `check_invariants` has refused NaN, so equality is of the bits but
        // for the sign of zero, which the bit comparison settles.
        assert_eq!(first, other);
        for (a, b) in first
            .matrix
            .iter()
            .flatten()
            .zip(other.matrix.iter().flatten())
        {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }
}

#[test]
fn a_matrix_that_is_not_physical_is_an_error() {
    // One panel a sheet, a 1 by 1 sheet 0.05 under the middle of a 2 by 2
    // sheet, gives a negative capacitance to infinity.
    let mut panels = thin(vec![rect("large", 0.0, 0.0, 2.0, 2.0)], f64::INFINITY);
    let mut small = thin(vec![rect("small", 0.5, 0.5, 1.5, 1.5)], f64::INFINITY);
    let mut panel = small.panels.remove(0);
    panel.conductor = 1;
    for vertex in &mut panel.vertices {
        vertex[2] -= 0.05e-6;
    }
    panels.panels.push(panel);
    panels.conductors.push("small".to_owned());
    let full = window(f64::INFINITY, f64::INFINITY);
    match solve_windowed(&panels, &OPEN, &full, &SolveControl::default()) {
        Err(WindowError::Inconsistent { row, column, value }) => {
            assert_eq!((row, column), (1, 1));
            assert!(value < 0.0, "{value:e}");
        }
        other => panic!("expected an inconsistent matrix, got {other:?}"),
    }
}

#[test]
fn invalid_controls_are_refused() {
    let panels = thin(bus(2, 2.0, 0.5, 1.0), 0.5);
    let solve = |control| {
        solve_windowed(&panels, &GROUNDED, &control, &SolveControl::default()).unwrap_err()
    };
    assert_eq!(solve(window(-1.0, 1.0)), WindowError::InvalidHalo(-1.0));
    assert_eq!(solve(window(1.0, 0.0)), WindowError::InvalidSection(0.0));
    assert!(matches!(
        solve(window(f64::NAN, 1.0)),
        WindowError::InvalidHalo(_)
    ));
}
