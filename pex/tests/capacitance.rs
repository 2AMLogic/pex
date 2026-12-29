//! Geometry, refinement and validation fixtures for `pex::capacitance`,
//! and its field solve against closed forms, published capacitances and
//! the references of `pex::benchmarks`, and the SPICE subcircuit that
//! `pex::spice` writes from its Maxwell matrices and admittances.
//!
//! Every length in this file is a micrometre, drawn in a database unit of
//! 1 nm. The mesh hands back metres; a summed panel area is checked
//! against its analytic value within `AREA_RTOL` of that value. The solve
//! hands back farads; the tolerances of its checks are the constants
//! above the field-solve tests, each with what it bounds.

use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::fmt::Write as _;
use std::sync::OnceLock;

#[path = "common/admittance.rs"]
mod admittance_checks;
mod common;

use common::{ngspice_on_path, ngspice_raw, parse_raw, Raw};
use pex::benchmarks::{suite, Inputs};
use pex::capacitance::{
    mesh, solve, solve_admittance, solve_stratified, solve_windowed_admittance, Admittance,
    Backside, Boundary, Error, Geometry, Maxwell, Medium, MeshControl, Panel, PanelMesh, Shape,
    SolveControl, SolveError, StratifiedMedium, Surface, SurfaceConvention, WindowControl,
    EPSILON_0,
};
use pex::resistance::Point;
use pex::spice::{node_names, write_rc_subckt, Error as SpiceError, Shunt};
use pex::stackup::Stackup;
use pex::verify;

const DBU_UM: f64 = 0.001;

/// Relative tolerance of a summed panel area against its analytic value.
/// Vertices come from exact fractions rounded once to `f64`, so the error
/// of a sum grows with the panel count alone, far below this bound.
const AREA_RTOL: f64 = 1e-9;

const STACKUP: &str = r#"
[[dielectrics]]
z_bottom_um = 0.0
thickness_um = 0.5
epsilon_r = 4.0

[[conductors]]
name = "M1"
gds_layer = 68
gds_datatype = 20
z_bottom_um = 0.5
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = 0.0

[[conductors]]
name = "M2"
gds_layer = 69
gds_datatype = 20
z_bottom_um = 1.1
thickness_um = 0.4
sheet_resistance_ohm_per_sq = 0.05
etch_bias_um = 0.0

[[conductors]]
name = "M3"
gds_layer = 70
gds_datatype = 20
z_bottom_um = 1.5
thickness_um = 0.6
sheet_resistance_ohm_per_sq = 0.03
etch_bias_um = 0.0

[[vias]]
lower = "M1"
upper = "M2"
resistance_per_cut_ohm = 5.0
cut_width_um = 0.2
"#;

const CONVENTIONS: [SurfaceConvention; 2] = [
    SurfaceConvention::ThinSheet,
    SurfaceConvention::FiniteThickness,
];

/// The base mesh, a 2 µm largest edge and a 0.5 µm one.
const REFINEMENTS: [f64; 3] = [f64::INFINITY, 2.0, 0.5];

/// Grading levels a mesh is checked at: the even cells, then three that
/// end with the cells at the edges a second, an eighth and a sixty-fourth
/// of the even cell.
const GRADINGS: [u32; 4] = [0, 1, 3, 6];

/// The test stackup, shared by every geometry that needs one.
fn stackup() -> &'static Stackup {
    static STACKUP_ONCE: OnceLock<Stackup> = OnceLock::new();
    STACKUP_ONCE.get_or_init(|| Stackup::from_toml(STACKUP).unwrap())
}

/// `um` micrometres in database units.
fn dbu(um: f64) -> i64 {
    (um / DBU_UM).round() as i64
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point> {
    polygon(&[(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
}

fn polygon(points: &[(f64, f64)]) -> Vec<Point> {
    points
        .iter()
        .map(|&(x, y)| Point::new(dbu(x), dbu(y)))
        .collect()
}

fn shape(layer: &str, conductor: &str, outline: Vec<Point>) -> Shape {
    Shape {
        layer: layer.to_owned(),
        conductor: conductor.to_owned(),
        outline,
        holes: Vec::new(),
    }
}

fn layout<'a>(
    stackup: &'a Stackup,
    surface: SurfaceConvention,
    shapes: Vec<Shape>,
) -> Geometry<'a> {
    Geometry {
        stackup,
        dbu_um: DBU_UM,
        surface,
        floating: Default::default(),
        shapes,
    }
}

/// Every interval cut so that no panel is wider than `max_edge_um`.
fn cells(max_edge_um: f64) -> MeshControl {
    MeshControl {
        max_edge_um,
        edge_grading: 0,
    }
}

/// [`cells`], the cells next to every conductor edge halved `levels`
/// times, level on level.
fn graded_cells(max_edge_um: f64, levels: u32) -> MeshControl {
    MeshControl {
        max_edge_um,
        edge_grading: levels,
    }
}

/// The base mesh: one panel per trapezoid of the outline.
fn base_mesh() -> MeshControl {
    MeshControl::default()
}

fn m(um: f64) -> f64 {
    um * 1e-6
}

fn m2(um2: f64) -> f64 {
    um2 * 1e-12
}

/// Micrometres of a position in metres.
fn um_of(metres: f64) -> f64 {
    metres / 1e-6
}

fn area_of(panels: &[Panel], surface: Surface) -> f64 {
    panels
        .iter()
        .filter(|p| p.surface == surface)
        .map(|p| p.area)
        .sum()
}

fn refused(geometry: &Geometry<'_>, control: &MeshControl) -> Error {
    mesh(geometry, control).expect_err("expected the mesh to be refused")
}

fn ok(geometry: &Geometry<'_>, control: &MeshControl) -> PanelMesh {
    mesh(geometry, control).unwrap_or_else(|error| panic!("expected a mesh, got {error}"))
}

fn assert_close(actual: f64, expected: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= AREA_RTOL * expected,
        "{what}: {actual:e} against {expected:e}"
    );
}

struct Fixture {
    name: &'static str,
    outline: Vec<Point>,
    holes: Vec<Vec<Point>>,
    area_um2: f64,
    perimeter_um: f64,
}

fn fixtures() -> Vec<Fixture> {
    vec![
        Fixture {
            name: "rectangle",
            outline: rect(0.0, 0.0, 10.0, 5.0),
            holes: Vec::new(),
            area_um2: 50.0,
            perimeter_um: 30.0,
        },
        // A 12 by 10 plate with a 6 by 5 notch out of its top right
        // corner: a reflex vertex at (6, 5).
        Fixture {
            name: "concave L",
            outline: polygon(&[
                (0.0, 0.0),
                (12.0, 0.0),
                (12.0, 10.0),
                (6.0, 10.0),
                (6.0, 5.0),
                (0.0, 5.0),
            ]),
            holes: Vec::new(),
            area_um2: 90.0,
            perimeter_um: 44.0,
        },
        // A right triangle of legs 12 and 5 whose hypotenuse has slope
        // -5/12, not a 45 degree line.
        Fixture {
            name: "oblique triangle",
            outline: polygon(&[(0.0, 0.0), (12.0, 0.0), (0.0, 5.0)]),
            holes: Vec::new(),
            area_um2: 30.0,
            perimeter_um: 30.0,
        },
        // A 20 by 10 plate with a 6 by 2 slot.
        Fixture {
            name: "slotted plate",
            outline: rect(0.0, 0.0, 20.0, 10.0),
            holes: vec![rect(7.0, 4.0, 13.0, 6.0)],
            area_um2: 188.0,
            perimeter_um: 76.0,
        },
    ]
}

fn fixture_shape(fixture: &Fixture) -> Shape {
    Shape {
        layer: "M1".to_owned(),
        conductor: "net".to_owned(),
        outline: fixture.outline.clone(),
        holes: fixture.holes.clone(),
    }
}

fn fixture_geometry<'a>(
    stackup: &'a Stackup,
    fixture: &Fixture,
    surface: SurfaceConvention,
) -> Geometry<'a> {
    layout(stackup, surface, vec![fixture_shape(fixture)])
}

/// Area of a planar panel from its vertices, by a different route than the
/// mesh: the shoelace formula on a horizontal face, taken about the
/// centroid so that a cell far from the origin keeps its digits, and the
/// product of two sides of a rectangular wall.
fn independent_area(panel: &Panel) -> f64 {
    match panel.surface {
        Surface::Sidewall => {
            let v = &panel.vertices;
            let edge = [v[1][0] - v[0][0], v[1][1] - v[0][1], v[1][2] - v[0][2]];
            let up = [v[3][0] - v[0][0], v[3][1] - v[0][1], v[3][2] - v[0][2]];
            let cross = [
                edge[1] * up[2] - edge[2] * up[1],
                edge[2] * up[0] - edge[0] * up[2],
                edge[0] * up[1] - edge[1] * up[0],
            ];
            (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt()
        }
        _ => {
            let n = panel.vertices.len();
            let c = [panel.centroid[0], panel.centroid[1]];
            (0..n)
                .map(|i| {
                    let a = panel.vertices[i];
                    let b = panel.vertices[(i + 1) % n];
                    (a[0] - c[0]) * (b[1] - c[1]) - (b[0] - c[0]) * (a[1] - c[1])
                })
                .sum::<f64>()
                .abs()
                / 2.0
        }
    }
}

fn check_panel(panel: &Panel) {
    assert!(panel.area > 0.0, "zero-area panel {:?}", panel.vertices);
    assert!(
        matches!(panel.vertices.len(), 3 | 4),
        "{} vertices",
        panel.vertices.len()
    );
    assert!(
        (independent_area(panel) - panel.area).abs() <= 1e-12 * panel.area,
        "area {} against {}",
        panel.area,
        independent_area(panel)
    );
    let n = panel.normal;
    assert!(
        ((n[0] * n[0] + n[1] * n[1] + n[2] * n[2]) - 1.0).abs() <= 1e-12,
        "normal {n:?}"
    );
    for axis in 0..3 {
        let lo = panel
            .vertices
            .iter()
            .map(|v| v[axis])
            .fold(f64::INFINITY, f64::min);
        let hi = panel
            .vertices
            .iter()
            .map(|v| v[axis])
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(
            panel.centroid[axis] >= lo - 1e-15 && panel.centroid[axis] <= hi + 1e-15,
            "centroid {:?} outside [{lo:e}, {hi:e}] on axis {axis}",
            panel.centroid
        );
    }
}

/// Checks a mesh of one fixture on M1, 0.3 µm thick: every panel is sound,
/// each represented surface sums to its analytic area, and no other
/// surface is present.
fn check_fixture(mesh: &PanelMesh, fixture: &Fixture, surface: SurfaceConvention) {
    assert_eq!(mesh.conductors, ["net"]);
    assert!(mesh.panels.iter().all(|p| p.conductor == 0));
    mesh.panels.iter().for_each(check_panel);

    let face = match surface {
        SurfaceConvention::ThinSheet => Surface::Midplane,
        SurfaceConvention::FiniteThickness => Surface::Top,
    };
    let footprint = m2(fixture.area_um2);
    assert_close(area_of(&mesh.panels, face), footprint, "face");
    let mut total = footprint;
    let mut surfaces = BTreeSet::from([face]);
    if surface == SurfaceConvention::FiniteThickness {
        assert_close(
            area_of(&mesh.panels, Surface::Bottom),
            footprint,
            "bottom face",
        );
        let walls = m2(fixture.perimeter_um * 0.3);
        assert_close(area_of(&mesh.panels, Surface::Sidewall), walls, "sidewalls");
        total += footprint + walls;
        surfaces.extend([Surface::Bottom, Surface::Sidewall]);
    }
    assert_close(mesh.panels.iter().map(|p| p.area).sum(), total, "total");
    assert_eq!(
        mesh.panels
            .iter()
            .map(|p| p.surface)
            .collect::<BTreeSet<_>>(),
        surfaces,
        "{}",
        fixture.name
    );
}

/// Largest footprint extent of the face panels of `mesh` on either axis,
/// and the largest side of its walls, in micrometres.
fn largest_extents(mesh: &PanelMesh) -> (f64, f64) {
    let extent = |panel: &Panel, axis: usize| {
        let lo = panel
            .vertices
            .iter()
            .map(|v| v[axis])
            .fold(f64::INFINITY, f64::min);
        let hi = panel
            .vertices
            .iter()
            .map(|v| v[axis])
            .fold(f64::NEG_INFINITY, f64::max);
        um_of(hi - lo)
    };
    let mut face = 0.0f64;
    let mut wall = 0.0f64;
    for panel in &mesh.panels {
        match panel.surface {
            Surface::Sidewall => {
                wall = wall.max(extent(panel, 2));
                let along = (extent(panel, 0).powi(2) + extent(panel, 1).powi(2)).sqrt();
                wall = wall.max(along);
            }
            _ => face = face.max(extent(panel, 0)).max(extent(panel, 1)),
        }
    }
    (face, wall)
}

#[test]
fn panel_areas_match_the_analytic_area_at_every_refinement() {
    let stackup = stackup();
    for fixture in fixtures() {
        for surface in CONVENTIONS {
            for max_edge in REFINEMENTS {
                let mesh = ok(
                    &fixture_geometry(stackup, &fixture, surface),
                    &cells(max_edge),
                );
                check_fixture(&mesh, &fixture, surface);
            }
        }
    }
}

#[test]
fn graded_cells_keep_the_analytic_area_and_its_bounds() {
    // The same fixtures at every grading. Grading only cuts the even cells
    // further, so every surface still sums to its analytic area, no panel
    // is wider than on the even mesh, and some cell is smaller than the
    // smallest even one.
    let stackup = stackup();
    let finest = |mesh: &PanelMesh| {
        mesh.panels
            .iter()
            .map(|p| p.area)
            .fold(f64::INFINITY, f64::min)
    };
    for fixture in fixtures() {
        for surface in CONVENTIONS {
            for max_edge in REFINEMENTS {
                let geometry = fixture_geometry(stackup, &fixture, surface);
                let even = ok(&geometry, &cells(max_edge));
                let (face, wall) = largest_extents(&even);
                for grading in GRADINGS {
                    let mesh = ok(&geometry, &graded_cells(max_edge, grading));
                    check_fixture(&mesh, &fixture, surface);
                    let (graded_face, graded_wall) = largest_extents(&mesh);
                    assert!(
                        graded_face <= face + 1e-9 && graded_wall <= wall + 1e-9,
                        "{}: {} by {} against {} by {}",
                        fixture.name,
                        graded_face,
                        graded_wall,
                        face,
                        wall
                    );
                    assert!(mesh.panels.len() >= even.panels.len(), "{}", fixture.name);
                    if grading > 0 {
                        assert!(
                            finest(&mesh) < finest(&even),
                            "{} at grading {grading}",
                            fixture.name
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn refinement_bounds_every_panel_and_keeps_the_area() {
    let stackup = stackup();
    let fixtures = fixtures();
    // The 10 by 5 rectangle on 2 µm cells: five columns of three rows on
    // each face; the 10 µm edges cut into five walls and the 5 µm edges
    // into three, each one 0.3 µm tall.
    let mesh = ok(
        &fixture_geometry(stackup, &fixtures[0], SurfaceConvention::FiniteThickness),
        &cells(2.0),
    );
    assert_eq!(mesh.panels.len(), 46);
    assert_close(area_of(&mesh.panels, Surface::Top), m2(50.0), "top");
    assert_close(area_of(&mesh.panels, Surface::Sidewall), m2(9.0), "walls");
    let (face, wall) = largest_extents(&mesh);
    assert!(face <= 2.0 + 1e-9, "face extent {face}");
    assert!((wall - 2.0).abs() < 1e-9, "wall extent {wall}");

    // The base mesh is one panel per face and one wall per edge.
    let base = ok(
        &fixture_geometry(stackup, &fixtures[0], SurfaceConvention::FiniteThickness),
        &base_mesh(),
    );
    assert_eq!(base.panels.len(), 6);
    assert_close(area_of(&base.panels, Surface::Sidewall), m2(9.0), "walls");
    let (face, wall) = largest_extents(&base);
    assert!((face - 10.0).abs() < 1e-9 && (wall - 10.0).abs() < 1e-9);

    let fine = ok(
        &fixture_geometry(stackup, &fixtures[3], SurfaceConvention::FiniteThickness),
        &cells(0.5),
    );
    check_fixture(&fine, &fixtures[3], SurfaceConvention::FiniteThickness);
    let (face, wall) = largest_extents(&fine);
    assert!(face <= 0.5 + 1e-9, "face extent {face}");
    assert!(wall <= 0.5 + 1e-9, "wall extent {wall}");
}

#[test]
fn panels_follow_the_documented_order() {
    // The slotted plate on 2 µm cells. Its x coordinates 0, 7, 13 and 20
    // make three slabs. The outer slabs hold one band of 10 µm: four
    // columns of five rows, 20 panels each. The middle slab holds the two
    // ribs of 4 µm beside the slot: three columns of two rows, 6 panels
    // each. The walls: 10, 10, 5 and 5 along the outline and 3, 1, 3 and
    // 1 around the slot.
    let mesh = ok(
        &fixture_geometry(
            stackup(),
            &fixtures()[3],
            SurfaceConvention::FiniteThickness,
        ),
        &cells(2.0),
    );
    assert_eq!(mesh.panels.len(), 142);
    let surface = |i: usize| mesh.panels[i].surface;
    assert!((0..52).all(|i| surface(i) == Surface::Top));
    assert!((52..104).all(|i| surface(i) == Surface::Bottom));
    assert!((104..142).all(|i| surface(i) == Surface::Sidewall));

    // Faces run left to right and bottom to top: the second slab starts
    // at panel 20 with the lower rib, the upper rib follows at panel 26
    // and the third slab at panel 32.
    let first = |i: usize| mesh.panels[i].vertices[0];
    assert_eq!(first(0)[0], 0.0);
    assert!((um_of(first(20)[0]) - 7.0).abs() < 1e-9);
    assert!(um_of(first(20)[1]) < 4.0);
    assert!((um_of(first(26)[0]) - 7.0).abs() < 1e-9);
    assert!(um_of(first(26)[1]) >= 6.0);
    assert!((um_of(first(32)[0]) - 13.0).abs() < 1e-9);
    // Within a band the rows of a column share their x and the columns
    // run left to right; a slab's next band restarts at the slab's left
    // edge.
    for offset in [0, 52] {
        let face = &mesh.panels[offset..offset + 52];
        for run in [[0, 20], [20, 26], [26, 32], [32, 52]] {
            for pair in face[run[0]..run[1]].windows(2) {
                assert!(pair[0].vertices[0][0] <= pair[1].vertices[0][0]);
            }
        }
        assert_eq!(face[20].vertices[0][0], face[26].vertices[0][0]);
    }

    // Walls follow the outline's four edges from (0, 0) clockwise seen
    // from above, then the slot's: the first wall stands on y = 0.
    let wall = &mesh.panels[104];
    assert_eq!(wall.vertices.len(), 4);
    assert!((um_of(wall.centroid[1])).abs() < 1e-9);
    assert_eq!(wall.normal, [0.0, -1.0, 0.0]);
    assert!((um_of(wall.vertices[0][2]) - 0.5).abs() < 1e-9);
    assert!((um_of(wall.vertices[3][2]) - 0.8).abs() < 1e-9);

    // Every wall runs from the bottom face's plane to the top face's,
    // exactly, so the surfaces of a shape close.
    let top = mesh.panels[0].vertices[0][2];
    let bottom = mesh.panels[52].vertices[0][2];
    for wall in &mesh.panels[104..] {
        assert_eq!(wall.vertices[0][2], bottom);
        assert_eq!(wall.vertices[1][2], bottom);
        assert_eq!(wall.vertices[2][2], top);
        assert_eq!(wall.vertices[3][2], top);
    }
}

/// The lowest and highest coordinate of `panel` on each axis, in
/// micrometres.
fn bounds(panel: &Panel) -> [[f64; 2]; 3] {
    std::array::from_fn(|axis| {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for vertex in &panel.vertices {
            lo = lo.min(um_of(vertex[axis]));
            hi = hi.max(um_of(vertex[axis]));
        }
        [lo, hi]
    })
}

/// The one panel of `mesh` on `surface` that spans exactly `box`, in
/// micrometres on each axis, or `None` if none does or more than one
/// nearly does.
fn panel_at(mesh: &PanelMesh, surface: Surface, span: [[f64; 2]; 3]) -> Option<&Panel> {
    let mut found = None;
    for panel in &mesh.panels {
        if panel.surface == surface
            && bounds(panel)
                .iter()
                .zip(&span)
                .all(|(a, b)| (a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9)
        {
            assert!(found.is_none(), "two panels at {span:?}");
            found = Some(panel);
        }
    }
    found
}

#[test]
fn cells_are_graded_towards_every_edge_of_a_slotted_plate() {
    // The slotted plate on 2 µm cells graded three times. The outer slabs
    // are one band of 10 µm, four columns of five rows; the middle slab
    // holds the two 4 µm ribs beside the slot, three columns of two rows.
    // A cell against an edge of the outline or of the slot is an eighth of
    // the even cell there: a quarter of the 2 µm cell, and 0.21875 µm of
    // the 7 µm slab's four columns. The sides of the ribs at x = 7 and
    // x = 13 are seams, where the metal runs on into the outer slabs, and
    // their columns stay even. The sides of the outer slabs there carry
    // the slot's walls over two of their ten micrometres, which grades
    // them along their whole height.
    let mesh = ok(
        &fixture_geometry(
            stackup(),
            &fixtures()[3],
            SurfaceConvention::FiniteThickness,
        ),
        &graded_cells(2.0, 3),
    );
    let (eighth, narrow) = (2.0 / 8.0, 7.0 / 4.0 / 8.0);
    for (what, x, y) in [
        (
            "the lower rib against the slot",
            [9.0, 11.0],
            [4.0 - eighth, 4.0],
        ),
        (
            "the upper rib against the slot",
            [9.0, 11.0],
            [6.0, 6.0 + eighth],
        ),
        (
            "the lower rib against the outline",
            [9.0, 11.0],
            [0.0, eighth],
        ),
        (
            "the upper rib against the outline",
            [9.0, 11.0],
            [10.0 - eighth, 10.0],
        ),
        ("against the outline at x = 0", [0.0, narrow], [4.0, 6.0]),
        (
            "against the outline at x = 20",
            [20.0 - narrow, 20.0],
            [4.0, 6.0],
        ),
        (
            "against the slot's wall at x = 7",
            [7.0 - narrow, 7.0],
            [4.0, 6.0],
        ),
        (
            "against the slot's wall at x = 13",
            [13.0, 13.0 + narrow],
            [4.0, 6.0],
        ),
        ("an even column mid-slab", [1.75, 3.5], [4.0, 6.0]),
        (
            "the lower rib against its seam",
            [7.0, 9.0],
            [4.0 - eighth, 4.0],
        ),
        (
            "the upper rib against its seam",
            [11.0, 13.0],
            [6.0, 6.0 + eighth],
        ),
    ] {
        for (z, surface) in [([0.8, 0.8], Surface::Top), ([0.5, 0.5], Surface::Bottom)] {
            assert!(
                panel_at(&mesh, surface, [[x[0], x[1]], [y[0], y[1]], z]).is_some(),
                "{what} on {surface:?}"
            );
        }
    }
    // The walls of the slot are graded along their length, from their
    // corners, and in height, from the rims of the faces: nine panels
    // along each long edge and six along each short one, the middle cut
    // of a single cell made once from both ends, each in six rows, where
    // the even mesh has three and one panels of one row.
    let slot_walls: Vec<&Panel> = mesh
        .panels
        .iter()
        .filter(|p| {
            p.surface == Surface::Sidewall
                && bounds(p)[1][0] >= 4.0 - 1e-9
                && bounds(p)[1][1] <= 6.0 + 1e-9
                && bounds(p)[0][0] >= 7.0 - 1e-9
                && bounds(p)[0][1] <= 13.0 + 1e-9
        })
        .collect();
    assert_eq!(slot_walls.len(), (2 * 9 + 2 * 6) * 6);
    // The wall of the slot's bottom edge runs from its corner at x = 7:
    // a quarter of a micron, two micrometres in the middle, and a quarter
    // again at the far corner; in height its rows are 0.0375 µm against
    // either face and 0.075 µm in the two between.
    for (x, z) in [
        ([7.0, 7.25], [0.5, 0.5375]),
        ([9.0, 11.0], [0.575, 0.65]),
        ([12.75, 13.0], [0.7625, 0.8]),
    ] {
        assert!(
            panel_at(
                &mesh,
                Surface::Sidewall,
                [[x[0], x[1]], [4.0, 4.0], [z[0], z[1]]]
            )
            .is_some(),
            "{x:?} {z:?}"
        );
    }
}

#[test]
fn nothing_is_graded_towards_a_vertex_the_ring_runs_straight_through() {
    // A 10 by 4 µm plate whose bottom edge carries a vertex at x = 5, on
    // 2.5 µm cells graded twice. The vertex splits the bottom wall into two
    // walls and the face into two slabs, but the metal runs straight
    // through it: no cell is graded towards x = 5, on the wall or on the
    // face, and the cells against it stay even, 2.5 µm. Every corner of
    // the ring is graded towards: the bottom wall's first panel is 0.625
    // µm long from x = 0 and its last the same up to x = 10, and the top
    // wall, one edge of ten micrometres, is graded from both its corners.
    let outline = polygon(&[(0.0, 0.0), (5.0, 0.0), (10.0, 0.0), (10.0, 4.0), (0.0, 4.0)]);
    let mesh = ok(
        &layout(
            stackup(),
            SurfaceConvention::FiniteThickness,
            vec![shape("M1", "a", outline)],
        ),
        &graded_cells(2.5, 2),
    );
    // Two faces of eight columns by six rows, and 28 wall panels of the
    // 0.3 µm thickness in four rows.
    assert_eq!(mesh.panels.len(), 2 * 48 + 28 * 4);
    let rows = [[0.5, 0.575], [0.575, 0.65], [0.65, 0.725], [0.725, 0.8]];
    for (x, z) in [
        ([0.0, 0.625], rows[0]),
        ([0.625, 1.25], rows[1]),
        ([1.25, 2.5], rows[2]),
        ([2.5, 5.0], rows[3]),
        ([5.0, 7.5], rows[0]),
        ([7.5, 8.75], rows[1]),
        ([8.75, 9.375], rows[2]),
        ([9.375, 10.0], rows[3]),
    ] {
        for y in [0.0, 4.0] {
            assert!(
                panel_at(
                    &mesh,
                    Surface::Sidewall,
                    [[x[0], x[1]], [y, y], [z[0], z[1]]]
                )
                .is_some(),
                "the wall at y = {y}, x {x:?}, z {z:?}"
            );
        }
    }
    for (x, y) in [
        ([2.5, 5.0], [0.0, 0.5]),
        ([5.0, 7.5], [3.5, 4.0]),
        ([0.0, 0.625], [0.0, 0.5]),
        ([0.0, 0.625], [3.0, 3.5]),
        ([9.375, 10.0], [3.5, 4.0]),
        ([1.25, 2.5], [2.0, 3.0]),
    ] {
        for (z, surface) in [([0.8, 0.8], Surface::Top), ([0.5, 0.5], Surface::Bottom)] {
            assert!(
                panel_at(&mesh, surface, [[x[0], x[1]], [y[0], y[1]], z]).is_some(),
                "{surface:?} at {x:?} {y:?}"
            );
        }
    }
}

#[test]
fn separate_shapes_with_one_conductor_id_share_its_index() {
    // Three plates: `zeta` on M1 and again on M2, overlapping the first
    // in the drawing; `alpha` on M2 beside them. Conductors are numbered
    // in order of first appearance, not by name.
    let mut geometry = layout(
        stackup(),
        SurfaceConvention::ThinSheet,
        vec![
            shape("M1", "zeta", rect(0.0, 0.0, 10.0, 10.0)),
            shape("M2", "alpha", rect(20.0, 0.0, 30.0, 10.0)),
            shape("M2", "zeta", rect(5.0, 5.0, 15.0, 15.0)),
        ],
    );
    let mesh = ok(&geometry, &base_mesh());
    assert_eq!(mesh.conductors, ["zeta", "alpha"]);
    assert_eq!(mesh.panels.len(), 3);
    assert_eq!(mesh.panels[0].conductor, 0);
    assert_eq!(mesh.panels[1].conductor, 1);
    assert_eq!(mesh.panels[2].conductor, 0);
    for (panel, height) in [
        (&mesh.panels[0], 0.65),
        (&mesh.panels[1], 1.3),
        (&mesh.panels[2], 1.3),
    ] {
        assert!((um_of(panel.vertices[0][2]) - height).abs() < 1e-9);
        assert!(panel.normal[2] > 1.0 - 1e-12);
    }
    assert_close(
        area_of(&mesh.panels, Surface::Midplane),
        m2(300.0),
        "sheets",
    );

    // Under finite thickness each plate grows a bottom face and four
    // walls, in that order, and the plates stay in input order.
    geometry.surface = SurfaceConvention::FiniteThickness;
    let mesh = ok(&geometry, &base_mesh());
    assert_eq!(mesh.conductors, ["zeta", "alpha"]);
    assert_eq!(mesh.panels.len(), 18);
    let conductor = |i: usize| mesh.panels[i].conductor;
    assert!((0..6).all(|i| conductor(i) == 0));
    assert!((6..12).all(|i| conductor(i) == 1));
    assert!((12..18).all(|i| conductor(i) == 0));
    assert_eq!(mesh.panels[0].surface, Surface::Top);
    assert_eq!(mesh.panels[1].surface, Surface::Bottom);
    assert!((2..6).all(|i| surface_is(&mesh.panels[i], Surface::Sidewall)));
    let height = |i: usize| um_of(mesh.panels[i].vertices[0][2]);
    assert!((height(0) - 0.8).abs() < 1e-9);
    assert!((height(1) - 0.5).abs() < 1e-9);
    assert!((height(6) - 1.5).abs() < 1e-9);
    assert!((height(7) - 1.1).abs() < 1e-9);
}

fn surface_is(panel: &Panel, surface: Surface) -> bool {
    panel.surface == surface
}

#[test]
fn layers_apart_in_height_may_overlap_in_the_drawing() {
    for max_edge in REFINEMENTS {
        let geometry = layout(
            stackup(),
            SurfaceConvention::FiniteThickness,
            vec![
                shape("M1", "a", rect(0.0, 0.0, 10.0, 10.0)),
                shape("M2", "b", rect(5.0, 5.0, 15.0, 15.0)),
                // M3 sits directly on M2, but elsewhere in the drawing.
                shape("M3", "a", rect(20.0, 0.0, 30.0, 10.0)),
            ],
        );
        let mesh = ok(&geometry, &cells(max_edge));
        assert_eq!(mesh.conductors, ["a", "b"]);
    }
}

struct Meeting {
    name: &'static str,
    /// Layer of the first shape; the second is on the layer above it.
    lower: &'static str,
    upper: &'static str,
    /// A slot in the first shape, if any.
    slot: Option<Vec<Point>>,
    second: Vec<Point>,
}

fn meetings() -> [Meeting; 6] {
    [
        Meeting {
            name: "overlapping",
            lower: "M1",
            upper: "M1",
            slot: None,
            second: rect(5.0, 5.0, 15.0, 15.0),
        },
        Meeting {
            name: "abutting along an edge",
            lower: "M1",
            upper: "M1",
            slot: None,
            second: rect(10.0, 3.0, 20.0, 7.0),
        },
        Meeting {
            name: "touching at a corner",
            lower: "M1",
            upper: "M1",
            slot: None,
            second: rect(10.0, 10.0, 20.0, 20.0),
        },
        Meeting {
            name: "one inside the other",
            lower: "M1",
            upper: "M1",
            slot: None,
            second: rect(3.0, 3.0, 5.0, 5.0),
        },
        Meeting {
            name: "crossing the wall of a slot",
            lower: "M1",
            upper: "M1",
            slot: Some(rect(3.0, 3.0, 7.0, 7.0)),
            second: rect(3.5, 3.5, 7.5, 6.5),
        },
        Meeting {
            name: "stacked layers that touch in height",
            lower: "M2",
            upper: "M3",
            slot: None,
            second: rect(5.0, 5.0, 15.0, 15.0),
        },
    ]
}

#[test]
fn conductors_that_meet_in_height_and_drawing_are_refused_at_any_refinement() {
    for meeting in meetings() {
        for surface in CONVENTIONS {
            for max_edge in REFINEMENTS {
                let mut first = shape(meeting.lower, "a", rect(0.0, 0.0, 10.0, 10.0));
                first.holes = meeting.slot.iter().cloned().collect();
                let geometry = layout(
                    stackup(),
                    surface,
                    vec![first, shape(meeting.upper, "b", meeting.second.clone())],
                );
                assert_eq!(
                    refused(&geometry, &cells(max_edge)),
                    Error::IncompatibleOverlap {
                        first: 0,
                        second: 1
                    },
                    "{} at max_edge {max_edge}",
                    meeting.name
                );
            }
        }
    }
}

#[test]
fn shapes_of_one_conductor_that_meet_in_height_are_refused() {
    // Two shapes of one conductor that overlap would count one surface
    // twice; two that only touch would count the wall between them twice.
    // Either way the caller merges them into one polygon first.
    for meeting in meetings() {
        for surface in CONVENTIONS {
            let mut first = shape(meeting.lower, "a", rect(0.0, 0.0, 10.0, 10.0));
            first.holes = meeting.slot.iter().cloned().collect();
            let geometry = layout(
                stackup(),
                surface,
                vec![first, shape(meeting.upper, "a", meeting.second.clone())],
            );
            assert_eq!(
                refused(&geometry, &base_mesh()),
                Error::CoincidentConductor {
                    first: 0,
                    second: 1
                },
                "{}",
                meeting.name
            );
        }
    }
}

#[test]
fn shapes_inside_a_slot_without_touching_its_wall_mesh() {
    // A 10 µm plate with a 4 µm slot carries a second shape on a 3 µm
    // island in the slot. The 0.5 µm gap keeps them apart whether the
    // island is its own conductor or the same one.
    for island_conductor in ["island", "plate"] {
        let mut plate = shape("M1", "plate", rect(0.0, 0.0, 10.0, 10.0));
        plate.holes = vec![rect(3.0, 3.0, 7.0, 7.0)];
        let geometry = layout(
            stackup(),
            SurfaceConvention::FiniteThickness,
            vec![
                plate,
                shape("M1", island_conductor, rect(3.5, 3.5, 6.5, 6.5)),
            ],
        );
        let mesh = ok(&geometry, &cells(1.0));
        assert_close(area_of(&mesh.panels, Surface::Top), m2(84.0 + 9.0), "top");
        assert_close(
            area_of(&mesh.panels, Surface::Sidewall),
            m2((40.0 + 16.0 + 12.0) * 0.3),
            "walls",
        );

        // On 1 µm walls the outline carries 40 panels, the slot 16 and the
        // island 12. Outline and island walls face away from (5, 5); the
        // slot's face towards it.
        let centre = [m(5.0), m(5.0)];
        let (mut outline, mut slot, mut island) = (0, 0, 0);
        for panel in mesh
            .panels
            .iter()
            .filter(|p| p.surface == Surface::Sidewall)
        {
            let x = um_of(panel.centroid[0]);
            let y = um_of(panel.centroid[1]);
            let to_centre = [centre[0] - panel.centroid[0], centre[1] - panel.centroid[1]];
            let towards = panel.normal[0] * to_centre[0] + panel.normal[1] * to_centre[1];
            let on = |a: f64, b: f64| (a - b).abs() < 0.01;
            if [0.0, 10.0].iter().any(|&c| on(x, c)) || [0.0, 10.0].iter().any(|&c| on(y, c)) {
                outline += 1;
                assert!(towards < 0.0, "outline wall {:?}", panel.normal);
            } else if [3.0, 7.0].iter().any(|&c| on(x, c)) || [3.0, 7.0].iter().any(|&c| on(y, c)) {
                slot += 1;
                assert!(towards > 0.0, "slot wall {:?}", panel.normal);
            } else {
                assert!(
                    [3.5, 6.5].iter().any(|&c| on(x, c)) || [3.5, 6.5].iter().any(|&c| on(y, c)),
                    "wall at ({x}, {y})"
                );
                island += 1;
                assert!(towards < 0.0, "island wall {:?}", panel.normal);
            }
        }
        assert_eq!((outline, slot, island), (40, 16, 12));
    }
}

#[test]
fn normals_point_out_of_the_metal() {
    let stackup = stackup();
    let fixtures = fixtures();
    let thin = ok(
        &fixture_geometry(stackup, &fixtures[0], SurfaceConvention::ThinSheet),
        &cells(2.0),
    );
    assert!(thin.panels.iter().all(|p| p.surface == Surface::Midplane));
    for panel in &thin.panels {
        assert!(panel.normal[2] > 1.0 - 1e-12);
        assert!((um_of(panel.vertices[0][2]) - 0.65).abs() < 1e-9);
    }

    let solid = ok(
        &fixture_geometry(stackup, &fixtures[0], SurfaceConvention::FiniteThickness),
        &cells(2.0),
    );
    for panel in &solid.panels {
        let n = panel.normal;
        match panel.surface {
            Surface::Top => assert!(n[2] > 1.0 - 1e-12),
            Surface::Bottom => assert!(n[2] < -1.0 + 1e-12),
            Surface::Midplane => panic!("finite thickness has no mid-plane sheet"),
            Surface::Sidewall => {
                assert!(n[2].abs() <= 1e-12);
                let x = um_of(panel.centroid[0]);
                let y = um_of(panel.centroid[1]);
                if (x - 0.0).abs() <= 1e-9 {
                    assert!(n[0] < -1.0 + 1e-12 && n[1].abs() <= 1e-12, "{n:?}");
                } else if (x - 10.0).abs() <= 1e-9 {
                    assert!(n[0] > 1.0 - 1e-12 && n[1].abs() <= 1e-12, "{n:?}");
                } else if (y - 0.0).abs() <= 1e-9 {
                    assert!(n[1] < -1.0 + 1e-12 && n[0].abs() <= 1e-12, "{n:?}");
                } else {
                    assert!((y - 5.0).abs() <= 1e-9);
                    assert!(n[1] > 1.0 - 1e-12 && n[0].abs() <= 1e-12, "{n:?}");
                }
            }
        }
    }

    // The slot's walls face into the slot, away from the metal around it.
    let slotted = ok(
        &fixture_geometry(stackup, &fixtures[3], SurfaceConvention::FiniteThickness),
        &cells(1.0),
    );
    let mut slot_walls = 0;
    for panel in slotted
        .panels
        .iter()
        .filter(|p| p.surface == Surface::Sidewall)
    {
        let x = um_of(panel.centroid[0]);
        let y = um_of(panel.centroid[1]);
        if (6.0..14.0).contains(&x) && (3.0..7.0).contains(&y) {
            slot_walls += 1;
            let inward = panel.normal[0] * (m(10.0) - panel.centroid[0])
                + panel.normal[1] * (m(5.0) - panel.centroid[1]);
            assert!(
                inward > 0.0,
                "slot wall faces the metal: {:?}",
                panel.normal
            );
        }
    }
    assert_eq!(slot_walls, 6 + 2 + 6 + 2);
}

#[test]
fn ring_orientation_is_normalised() {
    // The same rectangle and slot drawn the other way round, or with the
    // first vertex repeated at the end, give the same panels in the same
    // order.
    let stackup = stackup();
    let fixture = &fixtures()[3];
    for surface in CONVENTIONS {
        let forward = ok(&fixture_geometry(stackup, fixture, surface), &cells(1.0));
        let mut shape = fixture_shape(fixture);
        shape.outline = shape.outline.iter().rev().copied().collect();
        for hole in &mut shape.holes {
            *hole = hole.iter().rev().copied().collect();
        }
        let mut reversed = layout(stackup, surface, vec![shape.clone()]);
        assert_eq!(ok(&reversed, &cells(1.0)), forward, "{surface:?}");
        let first = shape.outline[0];
        reversed.shapes[0].outline.push(first);
        let hole_first = shape.holes[0][0];
        reversed.shapes[0].holes[0].push(hole_first);
        assert_eq!(ok(&reversed, &cells(1.0)), forward, "{surface:?}");
    }
}

#[test]
fn the_database_unit_scales_the_panels() {
    // The 10 by 5 µm rectangle drawn in 1 nm, 10 nm and 1 µm database
    // units, on cells no wider than 2.5 µm: four columns of two rows on
    // each face and twelve walls, covering the same areas.
    for (dbu_um, corner) in [
        (0.001, (10_000, 5_000)),
        (0.01, (1_000, 500)),
        (1.0, (10, 5)),
    ] {
        let geometry = Geometry {
            stackup: stackup(),
            dbu_um,
            surface: SurfaceConvention::FiniteThickness,
            floating: Default::default(),
            shapes: vec![shape(
                "M1",
                "a",
                vec![
                    Point::new(0, 0),
                    Point::new(corner.0, 0),
                    Point::new(corner.0, corner.1),
                    Point::new(0, corner.1),
                ],
            )],
        };
        let mesh = ok(&geometry, &cells(2.5));
        assert_eq!(mesh.panels.len(), 28, "database unit {dbu_um}");
        assert_close(area_of(&mesh.panels, Surface::Top), m2(50.0), "top");
        assert_close(area_of(&mesh.panels, Surface::Bottom), m2(50.0), "bottom");
        assert_close(area_of(&mesh.panels, Surface::Sidewall), m2(9.0), "walls");
    }
}

#[test]
fn repeated_meshes_are_identical() {
    let stackup = stackup();
    let fixtures = fixtures();
    let plate = fixture_geometry(stackup, &fixtures[3], SurfaceConvention::FiniteThickness);
    let first = ok(&plate, &cells(0.5));
    assert!(first.panels.len() > 1000);
    for _ in 0..3 {
        assert_eq!(ok(&plate, &cells(0.5)), first);
    }

    let plates = layout(
        stackup,
        SurfaceConvention::FiniteThickness,
        vec![
            shape("M1", "b", rect(0.0, 0.0, 10.0, 10.0)),
            shape("M2", "a", rect(0.0, 0.0, 10.0, 10.0)),
            shape("M2", "a", rect(20.0, 0.0, 30.0, 10.0)),
            shape("M3", "b", rect(40.0, 0.0, 50.0, 10.0)),
        ],
    );
    let first = ok(&plates, &cells(1.0));
    assert_eq!(first.conductors, ["b", "a"]);
    // A 10 by 10 plate on 1 µm cells: 100 panels per face and ten walls
    // per edge.
    assert_eq!(first.panels.len(), 4 * 240);
    for _ in 0..3 {
        assert_eq!(ok(&plates, &cells(1.0)), first);
    }
}

#[test]
fn rejects_malformed_rings() {
    let cases: [(&str, Vec<Point>, Error); 3] = [
        (
            "two vertices",
            polygon(&[(0.0, 0.0), (10.0, 0.0)]),
            Error::DegeneratePolygon {
                shape: 1,
                hole: None,
                index: 2,
            },
        ),
        (
            "repeated vertex",
            polygon(&[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 0.0),
                (10.0, 5.0),
                (0.0, 5.0),
            ]),
            Error::DegeneratePolygon {
                shape: 1,
                hole: None,
                index: 1,
            },
        ),
        (
            "crossing edges",
            polygon(&[(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)]),
            Error::SelfIntersecting {
                shape: 1,
                first: 0,
                second: 2,
            },
        ),
    ];
    for (name, outline, expected) in cases {
        let geometry = layout(
            stackup(),
            SurfaceConvention::ThinSheet,
            vec![
                shape("M1", "a", rect(0.0, 0.0, 10.0, 10.0)),
                shape("M2", "b", outline),
            ],
        );
        assert_eq!(refused(&geometry, &base_mesh()), expected, "{name}");
    }

    // A ring of zero area is collinear, so its closing edge doubles back
    // over the middle one, as an outline or as a slot.
    let line = polygon(&[(5.0, 2.0), (5.0, 5.0), (5.0, 8.0)]);
    for (hole, expected) in [
        (
            false,
            Error::DegeneratePolygon {
                shape: 0,
                hole: None,
                index: 2,
            },
        ),
        (
            true,
            Error::DegeneratePolygon {
                shape: 0,
                hole: Some(0),
                index: 2,
            },
        ),
    ] {
        let mut plate = shape("M1", "a", rect(0.0, 0.0, 10.0, 10.0));
        if hole {
            plate.holes = vec![line.clone()];
        } else {
            plate.outline = line.clone();
        }
        let geometry = layout(stackup(), SurfaceConvention::ThinSheet, vec![plate]);
        assert_eq!(refused(&geometry, &base_mesh()), expected);
    }

    // Slots that reach the outline, each other, or lie outside.
    let slot_cases: [(&str, Vec<Vec<Point>>, Error); 5] = [
        (
            "reaching the outline",
            vec![rect(3.0, 0.0, 7.0, 5.0)],
            Error::HoleTouchesBoundary { shape: 0, hole: 0 },
        ),
        (
            "outside",
            vec![rect(20.0, 2.0, 25.0, 8.0)],
            Error::HoleTouchesBoundary { shape: 0, hole: 0 },
        ),
        (
            "crossing the outline",
            vec![rect(7.0, 7.0, 15.0, 15.0)],
            Error::HoleTouchesBoundary { shape: 0, hole: 0 },
        ),
        (
            "nested",
            vec![rect(2.0, 2.0, 8.0, 8.0), rect(3.0, 3.0, 5.0, 5.0)],
            Error::HoleTouchesBoundary { shape: 0, hole: 1 },
        ),
        (
            "meeting at a corner",
            vec![rect(2.0, 2.0, 5.0, 5.0), rect(5.0, 5.0, 8.0, 8.0)],
            Error::HoleTouchesBoundary { shape: 0, hole: 1 },
        ),
    ];
    for (name, holes, expected) in slot_cases {
        let mut plate = shape("M1", "a", rect(0.0, 0.0, 10.0, 10.0));
        plate.holes = holes;
        let geometry = layout(stackup(), SurfaceConvention::ThinSheet, vec![plate]);
        assert_eq!(refused(&geometry, &base_mesh()), expected, "{name}");
    }

    let mut skew = shape("M1", "a", rect(0.0, 0.0, 10.0, 10.0));
    skew.holes = vec![polygon(&[
        (2.0, 2.0),
        (5.0, 2.0),
        (5.0, 2.0),
        (4.0, 6.0),
        (2.0, 6.0),
    ])];
    let geometry = layout(stackup(), SurfaceConvention::ThinSheet, vec![skew]);
    assert_eq!(
        refused(&geometry, &base_mesh()),
        Error::DegeneratePolygon {
            shape: 0,
            hole: Some(0),
            index: 1
        }
    );

    let far = shape(
        "M1",
        "a",
        vec![
            Point::new(0, 0),
            Point::new(1 << 50, 0),
            Point::new(1, 10_000),
            Point::new(0, 10_000),
        ],
    );
    let geometry = layout(stackup(), SurfaceConvention::ThinSheet, vec![far]);
    assert_eq!(
        refused(&geometry, &base_mesh()),
        Error::CoordinateOutOfRange {
            shape: 0,
            hole: None,
            index: 1,
            value: 1 << 50
        }
    );
}

#[test]
fn rejects_unknown_layers_blank_conductors_and_bad_settings() {
    let cases: [(&str, &str, Error); 3] = [
        (
            "M9",
            "a",
            Error::UnknownLayer {
                shape: 1,
                layer: "M9".to_owned(),
            },
        ),
        (
            "m1",
            "a",
            Error::UnknownLayer {
                shape: 1,
                layer: "m1".to_owned(),
            },
        ),
        ("M2", "  ", Error::BlankConductor(1)),
    ];
    for (layer, conductor, expected) in cases {
        let geometry = layout(
            stackup(),
            SurfaceConvention::ThinSheet,
            vec![
                shape("M1", "a", rect(0.0, 0.0, 10.0, 10.0)),
                shape(layer, conductor, rect(0.0, 0.0, 1.0, 1.0)),
            ],
        );
        assert_eq!(refused(&geometry, &base_mesh()), expected);
    }

    // A stackup built field by field can carry a layer no loader would.
    let mut unchecked = stackup().clone();
    unchecked.conductors[1].thickness_um = 0.0;
    let geometry = layout(
        &unchecked,
        SurfaceConvention::ThinSheet,
        vec![
            shape("M1", "a", rect(0.0, 0.0, 10.0, 10.0)),
            shape("M2", "b", rect(0.0, 0.0, 1.0, 1.0)),
        ],
    );
    assert_eq!(
        refused(&geometry, &base_mesh()),
        Error::InvalidLayer {
            shape: 1,
            layer: "M2".to_owned()
        }
    );

    let plate = || {
        layout(
            stackup(),
            SurfaceConvention::ThinSheet,
            vec![shape("M1", "a", rect(0.0, 0.0, 10.0, 5.0))],
        )
    };
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let mut geometry = plate();
        geometry.dbu_um = bad;
        assert!(
            matches!(
                refused(&geometry, &base_mesh()),
                Error::InvalidDatabaseUnit(value) if value == bad || value.is_nan()
            ),
            "database unit {bad}"
        );
    }
    for bad in [0.0, -1.0, f64::NAN] {
        assert_eq!(refused(&plate(), &cells(bad)), Error::InvalidMesh);
    }
    assert_eq!(ok(&plate(), &cells(f64::INFINITY)).panels.len(), 1);

    // A 1 nm largest edge on the 10 by 5 µm plate asks for 5e7 panels.
    assert!(matches!(
        refused(&plate(), &cells(0.001)),
        Error::MeshTooLarge(_)
    ));
}

#[test]
fn geometry_below_the_arithmetic_is_refused() {
    // A sliver between two edges that leave (0, 0) with slopes
    // (2^40 - 2)/(2^40 - 1) and (2^40 - 1)/2^40, neighbouring fractions of
    // the Farey sequence. At x = 2^40 - 1 they are exactly 2^-40 database
    // units apart at a height near 2^40, where consecutive `f64` values
    // are 2^-12 apart: the panel collapses onto a line in the output
    // arithmetic. The mesh is refused, not rounded.
    let n = 1i64 << 40;
    let sliver = vec![
        Point::new(0, 0),
        Point::new(n, n - 1),
        Point::new(n - 1, n - 2),
    ];
    let geometry = layout(
        stackup(),
        SurfaceConvention::ThinSheet,
        vec![shape("M1", "a", sliver)],
    );
    assert_eq!(
        refused(&geometry, &base_mesh()),
        Error::GeometryOverflow { shape: 0 }
    );
}

#[test]
fn the_panel_limit_bounds_the_whole_mesh() {
    // A thin sheet counts one face: the 10 by 5 µm plate on 1 nm cells
    // bounds 5e7 sheets, without the 9e6 walls a finite thickness adds.
    let plate = || {
        layout(
            stackup(),
            SurfaceConvention::ThinSheet,
            vec![shape("M1", "a", rect(0.0, 0.0, 10.0, 5.0))],
        )
    };
    assert_eq!(
        refused(&plate(), &cells(0.001)),
        Error::MeshTooLarge(50_000_000)
    );

    // Finite thickness counts two faces and every wall: on 5 nm cells the
    // plate bounds 2e6 panels per face and 6 000 walls of 60 rows, so
    // 4 360 000 panels, over the limit its 2e6 sheets would fit.
    let mut thick = plate();
    thick.surface = SurfaceConvention::FiniteThickness;
    assert_eq!(
        refused(&thick, &cells(0.005)),
        Error::MeshTooLarge(4_360_000)
    );

    // The strip alone needs 5e6 columns. The disjoint, one-panel square
    // also forces rejection if the column count is clamped to 4e6, so
    // the regression can distinguish the bounds without building a mesh.
    let strip_and_square = layout(
        stackup(),
        SurfaceConvention::ThinSheet,
        vec![
            shape("M1", "a", rect(0.0, 0.0, 5000.0, 0.001)),
            shape("M1", "b", rect(0.0, 1.0, 0.001, 1.001)),
        ],
    );
    assert_eq!(
        refused(&strip_and_square, &cells(0.001)),
        Error::MeshTooLarge(5_000_000)
    );

    // A subdivision ratio can overflow even with a finite, positive edge.
    assert_eq!(
        refused(&plate(), &cells(f64::MIN_POSITIVE)),
        Error::MeshTooLarge(usize::MAX)
    );

    // Graded, the halved cells count before any is cut: the plate on
    // 1 nm cells graded ten times bounds 10 020 by 5 020 sheets.
    assert_eq!(
        refused(&plate(), &graded_cells(0.001, 10)),
        Error::MeshTooLarge(50_300_400)
    );
    // A grading too deep for `f64` to cut saturates rather than
    // overflows. Alone, a sheet of 1 127 by 1 126 cells fits the limit
    // and is then cut, until its first row off the bottom edge turns out
    // to have no height: refused for the arithmetic, never a panel of no
    // area. Under a finite thickness its walls alone cross the limit.
    assert_eq!(
        refused(&plate(), &graded_cells(2.0, u32::MAX)),
        Error::GeometryOverflow { shape: 0 }
    );
    thick.surface = SurfaceConvention::FiniteThickness;
    assert_eq!(
        refused(&thick, &graded_cells(2.0, u32::MAX)),
        Error::MeshTooLarge(2 * 1127 * 1126 + (2 * 1127 + 2 * 1126) * 1127)
    );
}

#[test]
fn conductor_ids_compare_byte_for_byte() {
    // Surrounding whitespace is part of an ID: `a` and `a ` are two
    // equipotentials, and the third shape rejoins the first.
    let geometry = layout(
        stackup(),
        SurfaceConvention::ThinSheet,
        vec![
            shape("M1", "a", rect(0.0, 0.0, 10.0, 10.0)),
            shape("M1", "a ", rect(20.0, 0.0, 30.0, 10.0)),
            shape("M1", "a", rect(40.0, 0.0, 50.0, 10.0)),
        ],
    );
    let mesh = ok(&geometry, &base_mesh());
    assert_eq!(mesh.conductors, ["a", "a "]);
    let conductors: Vec<usize> = mesh.panels.iter().map(|p| p.conductor).collect();
    assert_eq!(conductors, [0, 1, 0]);
}

#[test]
fn an_empty_layout_meshes_to_nothing() {
    let geometry = layout(stackup(), SurfaceConvention::FiniteThickness, Vec::new());
    let mesh = ok(&geometry, &cells(1.0));
    assert!(mesh.conductors.is_empty());
    assert!(mesh.panels.is_empty());
}

/// Twice the signed area of `ring` in database units squared, exactly,
/// and its perimeter in micrometres: the analytic reference of a fixture,
/// by the shoelace formula.
fn exact_area_and_perimeter(ring: &[Point]) -> (i128, f64) {
    let mut twice = 0i128;
    let mut perimeter = 0.0f64;
    for i in 0..ring.len() {
        let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
        twice += i128::from(a.x) * i128::from(b.y) - i128::from(b.x) * i128::from(a.y);
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        perimeter += ((dx * dx + dy * dy) as f64).sqrt();
    }
    (twice, perimeter * DBU_UM)
}

/// A deterministic 53-bit generator, so every run meshes the same shapes.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 11
    }

    fn unit(&mut self) -> f64 {
        self.next() as f64 / (1u64 << 53) as f64
    }
}

/// A ring of `n` vertices around `(cx, cy)` at ascending angles and
/// radii in `[r_min, r_max]` micrometres.
fn star(n: usize, centre: (f64, f64), r_min: f64, r_max: f64, rng: &mut Lcg) -> Vec<Point> {
    let mut angles: Vec<f64> = (0..n).map(|_| rng.unit() * std::f64::consts::TAU).collect();
    angles.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut ring: Vec<Point> = angles
        .iter()
        .map(|&a| {
            let r = r_min + (r_max - r_min) * rng.unit();
            Point::new(dbu(centre.0 + r * a.cos()), dbu(centre.1 + r * a.sin()))
        })
        .collect();
    ring.dedup();
    ring
}

fn bare<'a>(
    stackup: &'a Stackup,
    surface: SurfaceConvention,
    outline: Vec<Point>,
    holes: Vec<Vec<Point>>,
) -> Geometry<'a> {
    layout(
        stackup,
        surface,
        vec![Shape {
            layer: "M1".to_owned(),
            conductor: "a".to_owned(),
            outline,
            holes,
        }],
    )
}

/// Meshes one region at every refinement and grading under both
/// conventions and checks every surface against the shoelace area and
/// the perimeter times the 0.3 µm thickness of M1, every panel being
/// sound.
fn check_exact(outline: &[Point], holes: &[Vec<Point>], refinements: &[f64], what: &str) {
    let stackup = stackup();
    let (twice_outline, mut perimeter) = exact_area_and_perimeter(outline);
    let mut twice = twice_outline.abs();
    for hole in holes {
        let (twice_hole, hole_perimeter) = exact_area_and_perimeter(hole);
        twice -= twice_hole.abs();
        perimeter += hole_perimeter;
    }
    let footprint = twice as f64 / 2.0 * DBU_UM * DBU_UM * 1e-12;
    for surface in CONVENTIONS {
        for max_edge in refinements {
            for grading in GRADINGS {
                let mesh = ok(
                    &bare(stackup, surface, outline.to_vec(), holes.to_vec()),
                    &graded_cells(*max_edge, grading),
                );
                let face = match surface {
                    SurfaceConvention::ThinSheet => Surface::Midplane,
                    SurfaceConvention::FiniteThickness => Surface::Top,
                };
                let face_area = area_of(&mesh.panels, face);
                let error = (face_area - footprint).abs() / footprint;
                assert!(
                    error < AREA_RTOL,
                    "{what}, grading {grading}: {face_area:e} against {footprint:e}"
                );
                if face == Surface::Top {
                    let bottom = area_of(&mesh.panels, Surface::Bottom);
                    assert!(
                        (bottom - footprint).abs() <= AREA_RTOL * footprint,
                        "{what}, grading {grading}"
                    );
                    let walls = m2(perimeter * 0.3);
                    let wall_area = area_of(&mesh.panels, Surface::Sidewall);
                    assert!(
                        (wall_area - walls).abs() <= AREA_RTOL * walls,
                        "{what}, grading {grading}: walls {wall_area:e} against {walls:e}"
                    );
                }
                for panel in &mesh.panels {
                    assert!(panel.area > 0.0 && panel.area.is_finite(), "{what}");
                    let unit = panel.normal.iter().map(|n| n * n).sum::<f64>();
                    assert!((unit - 1.0).abs() <= 1e-12, "{what}");
                }
            }
        }
    }
}

#[test]
fn star_shaped_regions_preserve_the_exact_area() {
    // 150 rings of 3 to 42 vertices at random angles and radii around a
    // centre, with up to two smaller rings cut out as slots when they
    // lie inside. A ring whose largest angular gap exceeds pi crosses
    // itself and is refused by the validator; the rest are simple.
    let stackup = stackup();
    let mut rng = Lcg(0x5eed);
    let mut meshed = 0;
    let mut slotted = 0;
    for _ in 0..150 {
        let n = 3 + (rng.next() % 40) as usize;
        let outline = star(n, (50.0, 50.0), 5.0, 40.0, &mut rng);
        if outline.len() < 3
            || mesh(
                &bare(
                    stackup,
                    SurfaceConvention::ThinSheet,
                    outline.clone(),
                    Vec::new(),
                ),
                &base_mesh(),
            )
            .is_err()
        {
            continue;
        }
        let holes: Vec<Vec<Point>> = (0..rng.next() % 3)
            .map(|_| {
                star(
                    3 + (rng.next() % 8) as usize,
                    (45.0 + 10.0 * rng.unit(), 45.0 + 10.0 * rng.unit()),
                    1.0,
                    2.0,
                    &mut rng,
                )
            })
            .filter(|hole| hole.len() >= 3)
            .collect();
        let with_slots = mesh(
            &bare(
                stackup,
                SurfaceConvention::ThinSheet,
                outline.clone(),
                holes.clone(),
            ),
            &base_mesh(),
        )
        .is_ok();
        check_exact(
            &outline,
            if with_slots { &holes } else { &[] },
            &[f64::INFINITY, 1.0],
            "star",
        );
        meshed += 1;
        slotted += usize::from(with_slots);
    }
    assert!(
        meshed > 100 && slotted > 50,
        "{meshed} meshed, {slotted} with slots"
    );
}

#[test]
fn many_sloped_edges_preserve_the_exact_area() {
    let stackup = stackup();
    // A comb of 20 teeth, each 10 µm wide at the root and 10 µm deep.
    let mut comb = vec![Point::new(0, 0)];
    for k in 0..20 {
        let x = dbu(1.0 + 3.0 * k as f64);
        comb.push(Point::new(x, dbu(10.0)));
        comb.push(Point::new(x + dbu(1.0), dbu(20.0)));
        comb.push(Point::new(x + dbu(2.0), dbu(10.0)));
    }
    comb.push(Point::new(dbu(61.0), 0));
    assert!(mesh(
        &bare(
            stackup,
            SurfaceConvention::ThinSheet,
            comb.clone(),
            Vec::new()
        ),
        &base_mesh()
    )
    .is_ok());
    check_exact(&comb, &[], &[f64::INFINITY, 1.0, 0.25], "comb");

    // A 30 by 7 µm rectangle turned by atan(3/17).
    let norm = (17.0f64 * 17.0 + 9.0).sqrt();
    let (c, s) = (17.0 / norm, 3.0 / norm);
    let turned = polygon(&[
        (0.0, 0.0),
        (30.0 * c, 30.0 * s),
        (30.0 * c - 7.0 * s, 30.0 * s + 7.0 * c),
        (-7.0 * s, 7.0 * c),
    ]);
    check_exact(
        &turned,
        &[],
        &[f64::INFINITY, 1.0, 0.25],
        "turned rectangle",
    );

    // A sliver 40 µm long and 0.2 µm wide along (7, 1).
    let sliver = vec![
        Point::new(0, 0),
        Point::new(140_000, 20_000),
        Point::new(140_000, 20_200),
        Point::new(0, 200),
    ];
    check_exact(&sliver, &[], &[f64::INFINITY, 1.0, 0.25], "sliver");

    // A hexagon around a smaller one that shares its x coordinates.
    let hexagon = |radius: f64| {
        (0..6)
            .map(|k| {
                let angle = k as f64 * std::f64::consts::PI / 3.0;
                Point::new(dbu(radius * angle.cos()), dbu(radius * angle.sin()))
            })
            .collect::<Vec<_>>()
    };
    let (outer, inner) = (hexagon(50.0), hexagon(20.0));
    assert!(mesh(
        &bare(
            stackup,
            SurfaceConvention::ThinSheet,
            outer.clone(),
            vec![inner.clone()],
        ),
        &base_mesh()
    )
    .is_ok());
    check_exact(&outer, &[inner], &[f64::INFINITY, 1.0, 0.25], "hexagons");
}

/// Reciprocity: `|C[i][j] - C[j][i]|` against `sqrt(C[i][i] C[j][j])`. The
/// potential matrix is assembled symmetric and factored as `L Lᵀ`, so
/// what is left is the rounding of the substitutions.
const RECIPROCITY_RTOL: f64 = 1e-12;

/// A one-panel solve against the closed form of its kernel integral. The
/// adaptive edge integrals stop at `integral_tolerance`, 1e-9 by default.
const KERNEL_RTOL: f64 = 1e-9;

/// The integral of the kernel over two panels well apart, by a tensor
/// rule of one to four nodes an axis: each is good to this fraction of
/// its own value, 2.4e-5 at worst in the unit tests of the module.
const FAR_RTOL: f64 = 3e-5;

/// One geometry solved twice with its panels in another order or another
/// place: the tensor rules then integrate over a different panel of a
/// pair of equals. Few pairs sit at the worst of `FAR_RTOL`.
const PLACEMENT_RTOL: f64 = 1e-5;

/// The capacitance of the unit square plate and of the unit cube over
/// `4π ε a`, by extrapolated boundary elements: F. H. Read, *Improved
/// extrapolation technique in the boundary element method to calculate
/// the capacitances of the unit square and cube*, J. Comput. Phys. 133
/// (1997) 1-5, with uncertainties of 1e-7 and 6e-7.
const READ_SQUARE: f64 = 0.366_787_4;
const READ_CUBE: f64 = 0.660_678_5;

const OPEN: Medium = Medium {
    epsilon_r: 1.0,
    boundary: Boundary::Open,
};

/// A dielectric of `epsilon_r` over a grounded plane at `z_um`.
fn over_ground(epsilon_r: f64, z_um: f64) -> Medium {
    Medium {
        epsilon_r,
        boundary: Boundary::GroundPlane { z_um },
    }
}

fn solved(panels: &PanelMesh, medium: &Medium) -> Maxwell {
    solve(panels, medium, &SolveControl::default())
        .unwrap_or_else(|error| panic!("expected a solve, got {error}"))
}

/// A flat panel of `conductor` with the given corners in micrometres.
/// The solve reads the vertices and the conductor alone, so the area,
/// the normal and the centroid are left as placeholders.
fn hand_panel(conductor: usize, corners: &[[f64; 3]]) -> Panel {
    Panel {
        conductor,
        surface: Surface::Midplane,
        vertices: corners.iter().map(|c| c.map(m)).collect(),
        area: 0.0,
        normal: [0.0, 0.0, 1.0],
        centroid: [0.0; 3],
    }
}

/// A sheet of `conductor` at height `z` cut on the grid of `xs` by `ys`,
/// shifted by `origin`: what `mesh` makes of a rectangle, but on cuts
/// that need not be even.
fn sheet(conductor: usize, xs: &[f64], ys: &[f64], origin: (f64, f64), z: f64) -> Vec<Panel> {
    let mut panels = Vec::new();
    for x in xs.windows(2) {
        for y in ys.windows(2) {
            let (x0, x1) = (origin.0 + x[0], origin.0 + x[1]);
            let (y0, y1) = (origin.1 + y[0], origin.1 + y[1]);
            panels.push(hand_panel(
                conductor,
                &[[x0, y0, z], [x1, y0, z], [x1, y1, z], [x0, y1, z]],
            ));
        }
    }
    panels
}

fn even(span: f64, cells: usize) -> Vec<f64> {
    (0..=cells)
        .map(|i| span * i as f64 / cells as f64)
        .collect()
}

/// The cuts of `[0, span]` into `base` equal cells, the outermost cell on
/// each side then halved `levels` times towards the edge. Each level
/// refines the one before it.
fn graded(span: f64, base: usize, levels: u32) -> Vec<f64> {
    let cell = span / base as f64;
    let mut cuts = even(span, base);
    for level in 1..=levels {
        let x = cell / f64::from(1u32 << level);
        cuts.extend([x, span - x]);
    }
    cuts.sort_by(f64::total_cmp);
    cuts
}

fn named(conductors: &[&str], panels: Vec<Panel>) -> PanelMesh {
    PanelMesh {
        conductors: conductors.iter().map(|&name| name.to_owned()).collect(),
        panels,
        floating: BTreeSet::new(),
    }
}

/// Whether the symmetric part of `matrix` is positive definite: its
/// Cholesky factorisation finds every pivot above 1e-12 of its diagonal.
fn positive_definite(matrix: &[Vec<f64>]) -> bool {
    let n = matrix.len();
    let mut lower = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let dot: f64 = (0..j).map(|k| lower[i][k] * lower[j][k]).sum();
            let entry = 0.5 * (matrix[i][j] + matrix[j][i]) - dot;
            if i == j {
                if entry.is_nan() || entry <= 1e-12 * matrix[i][i] {
                    return false;
                }
                lower[i][i] = entry.sqrt();
            } else {
                lower[i][j] = entry / lower[j][j];
            }
        }
    }
    true
}

/// The invariants of a Maxwell matrix of conductors each referred to the
/// ground or to infinity: reciprocity within `RECIPROCITY_RTOL`,
/// positive definiteness, no positive off-diagonal entry and no negative
/// row sum, and each entry the sum of the panel charges it stands for.
fn check_maxwell(panels: &PanelMesh, maxwell: &Maxwell, what: &str) {
    let c = &maxwell.matrix;
    let n = panels.conductors.len();
    assert_eq!(maxwell.conductors, panels.conductors, "{what}");
    assert_eq!(c.len(), n, "{what}");
    let mut largest = 0.0_f64;
    for i in 0..n {
        assert_eq!(c[i].len(), n, "{what}");
        assert!(c[i][i] > 0.0, "{what}: C[{i}][{i}] = {:e}", c[i][i]);
        largest = largest.max(c[i][i]);
        for j in 0..i {
            let scale = (c[i][i] * c[j][j]).sqrt();
            assert!(
                (c[i][j] - c[j][i]).abs() <= RECIPROCITY_RTOL * scale,
                "{what}: C[{i}][{j}] = {:e} against C[{j}][{i}] = {:e}",
                c[i][j],
                c[j][i]
            );
        }
    }
    assert!(positive_definite(c), "{what}: not positive definite");
    verify::capacitance(c, RECIPROCITY_RTOL * largest)
        .unwrap_or_else(|error| panic!("{what}: {error}"));
    assert_eq!(maxwell.charges.len(), n, "{what}");
    for (excited, charges) in maxwell.charges.iter().enumerate() {
        assert_eq!(charges.len(), panels.panels.len(), "{what}");
        let mut sums = vec![0.0; n];
        for (panel, charge) in panels.panels.iter().zip(charges) {
            sums[panel.conductor] += charge;
        }
        for (i, sum) in sums.iter().enumerate() {
            assert!(
                (sum - c[i][excited]).abs() <= 1e-14 * largest,
                "{what}: the charges of conductor {i} sum to {sum:e}, not {:e}",
                c[i][excited]
            );
        }
    }
}

/// The capacitance between two floating conductors that carry equal and
/// opposite charges, from their 2 by 2 Maxwell matrix: `Q / (V₁ - V₂)`
/// with `C v = (Q, -Q)`.
fn differential(c: &[Vec<f64>]) -> f64 {
    (c[0][0] * c[1][1] - c[0][1] * c[1][0]) / (c[0][0] + c[1][1] + c[0][1] + c[1][0])
}

fn relative_error(actual: f64, expected: f64) -> f64 {
    ((actual - expected) / expected).abs()
}

/// The function whose mixed derivative `∂⁴/∂x²∂y²` is
/// `1 / sqrt(x² + y² + z²)`. A term whose factor vanishes is dropped,
/// its logarithm or arctangent being finite or outgrown there.
fn fourfold(x: f64, y: f64, z: f64) -> f64 {
    let r = (x * x + y * y + z * z).sqrt();
    let mut value = -r * (x * x + y * y - 2.0 * z * z) / 6.0;
    if (x * x - z * z) * y != 0.0 {
        value += 0.5 * (x * x - z * z) * y * (y + r).ln();
    }
    if (y * y - z * z) * x != 0.0 {
        value += 0.5 * (y * y - z * z) * x * (x + r).ln();
    }
    if x * y * z != 0.0 {
        value -= x * y * z * (x * y / (z * r)).atan();
    }
    value
}

/// `∫∫ dS dS′ / |r - r′|` over two aligned `a` by `b` rectangles in
/// parallel planes `z` apart, `z = 0` for a rectangle and itself: the
/// alternating sum of `fourfold` over the corners.
fn aligned_rectangles(a: f64, b: f64, z: f64) -> f64 {
    let mut sum = 0.0;
    for (x, x_sign) in [(0.0, 2.0), (a, -1.0), (-a, -1.0)] {
        for (y, y_sign) in [(0.0, 2.0), (b, -1.0), (-b, -1.0)] {
            sum += x_sign * y_sign * fourfold(x, y, z);
        }
    }
    sum
}

/// One 3 by 2 µm sheet on M1, a single panel at 0.65 µm.
fn one_panel() -> PanelMesh {
    let geometry = layout(
        stackup(),
        SurfaceConvention::ThinSheet,
        vec![shape("M1", "plate", rect(0.0, 0.0, 3.0, 2.0))],
    );
    let panels = ok(&geometry, &base_mesh());
    assert_eq!(panels.panels.len(), 1);
    panels
}

#[test]
fn one_panel_reproduces_the_closed_form_of_its_self_term() {
    // One panel holds a uniform charge, so its capacitance is
    // 4π ε A² over the integral of 1/r over the panel and itself.
    let panels = one_panel();
    let (a, b) = (3.0, 2.0);
    let own = aligned_rectangles(a, b, 0.0);
    // The same integral in its textbook form.
    let textbook = 2.0
        * (a * a * b * (b / a).asinh()
            + a * b * b * (a / b).asinh()
            + (a.powi(3) + b.powi(3) - a.hypot(b).powi(3)) / 3.0);
    assert!(relative_error(own, textbook) < 1e-13);
    for epsilon_r in [1.0, 3.9] {
        let medium = Medium {
            epsilon_r,
            boundary: Boundary::Open,
        };
        let maxwell = solved(&panels, &medium);
        let expected = 4.0 * PI * EPSILON_0 * epsilon_r * m(a * b * a * b / own);
        let error = relative_error(maxwell.matrix[0][0], expected);
        eprintln!(
            "one panel, epsilon_r {epsilon_r}: {:e} F, error {error:e}",
            maxwell.matrix[0][0]
        );
        assert!(error < KERNEL_RTOL, "{error}");
        check_maxwell(&panels, &maxwell, "one panel");
    }
}

#[test]
fn one_panel_over_a_grounded_plane_reproduces_the_image_kernel() {
    // The image of the panel is the same rectangle 2h below it with the
    // opposite charge, so the integral of the kernel is the panel's own
    // less that of two aligned rectangles 2h apart.
    let panels = one_panel();
    let (a, b, z) = (3.0, 2.0, 0.65);
    let own = aligned_rectangles(a, b, 0.0);
    for h in [0.001, 0.05, 0.5, 4.0, 300.0] {
        let image = aligned_rectangles(a, b, 2.0 * h);
        let maxwell = solved(&panels, &over_ground(3.9, z - h));
        let expected = 4.0 * PI * EPSILON_0 * 3.9 * m(a * b * a * b / (own - image));
        let error = relative_error(maxwell.matrix[0][0], expected);
        let plate = EPSILON_0 * 3.9 * m(a * b / h);
        eprintln!(
            "one panel {h} µm over ground: {:e} F, error {error:e}, {:.4} of the plate formula",
            maxwell.matrix[0][0],
            maxwell.matrix[0][0] / plate
        );
        // The tolerance is on each integral, and the difference of the
        // two magnifies it: that of the edge integrals while the image
        // is near, of a tensor rule once it is well apart.
        let bound = if h < 2.0 {
            KERNEL_RTOL * own / (own - image)
        } else {
            FAR_RTOL * image / (own - image)
        };
        assert!(error < bound, "{h} {error} {bound}");
        check_maxwell(&panels, &maxwell, "one panel over ground");
    }
    // Close to the plane the uniform charge and its image are a parallel
    // plate capacitor, ε A / h and the little its edges add.
    let close = solved(&panels, &over_ground(1.0, z - 0.001)).matrix[0][0];
    let plate = EPSILON_0 * m(a * b / 0.001);
    assert!(close > plate && close < 1.01 * plate, "{close:e} {plate:e}");
    // Far from it the image is a point charge 2h away, which lowers the
    // potential of the panel by q / (4π ε 2h).
    let far = solved(&panels, &over_ground(1.0, z - 300.0)).matrix[0][0];
    let free = solved(&panels, &OPEN).matrix[0][0];
    let expected = 1.0 / (1.0 / free - 1.0 / (8.0 * PI * EPSILON_0 * m(300.0)));
    assert!(far > free && relative_error(far, expected) < 1e-6);
}

/// A unit square plate or a unit cube of side `a` µm, `n` panels an edge.
fn unit_body(surface: SurfaceConvention, a: f64, n: usize) -> PanelMesh {
    let geometry = layout(
        stackup(),
        surface,
        vec![shape("M1", "body", rect(0.0, 0.0, a, a))],
    );
    ok(&geometry, &cells(a / n as f64))
}

#[test]
fn the_square_plate_and_the_cube_converge_from_below() {
    // The charge of a Galerkin solve minimises the energy over panelwise
    // constant densities, so a capacitance can only rise as the panels
    // are cut, and stays below the true one.
    let unit = |a: f64| 4.0 * PI * EPSILON_0 * m(a);
    let mut square = Vec::new();
    for n in [1, 2, 4, 8, 16] {
        let panels = unit_body(SurfaceConvention::ThinSheet, 2.0, n);
        assert_eq!(panels.panels.len(), n * n);
        let maxwell = solved(&panels, &OPEN);
        check_maxwell(&panels, &maxwell, "square plate");
        if n == 8 {
            // The charge crowds to the edges and most to the corners.
            let charge = |i: usize, j: usize| maxwell.charges[0][i * n + j];
            assert!(charge(0, 0) > charge(0, 3) && charge(0, 3) > charge(3, 3));
            assert!(charge(3, 3) > 0.0);
        }
        square.push(maxwell.matrix[0][0] / unit(2.0));
    }
    eprintln!("square plate over 4 pi eps a: {square:.7?}, Read {READ_SQUARE}");
    // Four panels are alike by symmetry, so two an edge add nothing.
    assert!(relative_error(square[1], square[0]) < KERNEL_RTOL);
    assert!(square.windows(2).skip(1).all(|pair| pair[1] > pair[0]));
    assert!(square.iter().all(|&c| c < READ_SQUARE));
    assert!(relative_error(square[4], READ_SQUARE) < 0.015);

    // The 0.3 µm thickness of M1 makes a 0.3 µm square a cube.
    let mut cube = Vec::new();
    for n in [1, 2, 4, 6] {
        let panels = unit_body(SurfaceConvention::FiniteThickness, 0.3, n);
        assert_eq!(panels.panels.len(), 6 * n * n);
        let maxwell = solved(&panels, &OPEN);
        check_maxwell(&panels, &maxwell, "cube");
        cube.push(maxwell.matrix[0][0] / unit(0.3));
    }
    eprintln!("cube over 4 pi eps a: {cube:.7?}, Read {READ_CUBE}");
    // The six faces, and the 24 quarter faces, are alike by symmetry:
    // equal but for the rules of the panels that meet at an edge.
    assert!(relative_error(cube[1], cube[0]) < PLACEMENT_RTOL);
    assert!(cube.windows(2).skip(1).all(|pair| pair[1] > pair[0]));
    assert!(cube.iter().all(|&c| c < READ_CUBE));
    assert!(relative_error(cube[3], READ_CUBE) < 0.005);
}

/// A unit square plate or a unit cube of side `a` µm, `n` even panels an
/// edge, the cells at every edge graded `grading` times.
fn graded_body(surface: SurfaceConvention, a: f64, n: usize, grading: u32) -> PanelMesh {
    let geometry = layout(
        stackup(),
        surface,
        vec![shape("M1", "body", rect(0.0, 0.0, a, a))],
    );
    ok(&geometry, &graded_cells(a / n as f64, grading))
}

#[test]
fn grading_converges_from_below_on_the_square_plate_and_the_cube() {
    // The square plate on its 8 even panels an edge and the cube on 6,
    // the cells at every edge then halved level on level. Each level
    // refines the mesh of the level before, so the capacitance does not
    // fall, and it stays under the reference. The graded square of 256
    // panels is 0.18% under Read's value, where the even square of 256 is
    // 1.3% under it.
    let unit = |a: f64| 4.0 * PI * EPSILON_0 * m(a);
    let mut square = Vec::new();
    for grading in 0..=4 {
        let panels = graded_body(SurfaceConvention::ThinSheet, 2.0, 8, grading);
        let maxwell = solved(&panels, &OPEN);
        check_maxwell(&panels, &maxwell, "graded square plate");
        square.push((panels.panels.len(), maxwell.matrix[0][0] / unit(2.0)));
    }
    eprintln!(
        "square plate, 8 even panels an edge graded 0 to 4 (panels, over 4 pi eps a) \
         {square:.7?}, Read {READ_SQUARE}"
    );
    assert!(square.windows(2).all(|pair| pair[1].1 > pair[0].1));
    assert!(square.iter().all(|&(_, c)| c < READ_SQUARE));
    assert_eq!(square[4].0, 16 * 16);
    assert!(relative_error(square[4].1, READ_SQUARE) < 0.002);

    let mut cube = Vec::new();
    for grading in 0..=3 {
        let panels = graded_body(SurfaceConvention::FiniteThickness, 0.3, 6, grading);
        let maxwell = solved(&panels, &OPEN);
        check_maxwell(&panels, &maxwell, "graded cube");
        cube.push((panels.panels.len(), maxwell.matrix[0][0] / unit(0.3)));
    }
    eprintln!(
        "cube, 6 even panels an edge graded 0 to 3 (panels, over 4 pi eps a) {cube:.7?}, \
         Read {READ_CUBE}"
    );
    // The panels that meet at an edge are integrated by a rule within
    // 2.3e-6 of the exact integral, so the capacitance is allowed that
    // much of a fall from one level to the next; none was measured
    // beyond 3e-7.
    assert!(cube.windows(2).all(|pair| pair[1].1 > pair[0].1 - 3e-7));
    assert!(cube.iter().all(|&(_, c)| c < READ_CUBE));
    assert_eq!(cube[3].0, 6 * 12 * 12);
    assert!(relative_error(cube[3].1, READ_CUBE) < 0.0005);
}

/// Three conductors over three layers, one of them drawn on two. M2
/// and M3 touch in height, so their shapes keep apart in the drawing;
/// both lie over the M1 shape.
fn three_conductors(surface: SurfaceConvention, order: [usize; 4]) -> PanelMesh {
    let shapes = [
        shape("M1", "a", rect(0.0, 0.0, 4.0, 3.0)),
        shape("M2", "b", rect(1.0, -1.0, 4.0, 4.0)),
        shape("M3", "c", rect(-2.0, 0.0, 0.5, 3.0)),
        shape("M3", "a", rect(4.5, 0.0, 6.5, 2.0)),
    ];
    let geometry = layout(
        stackup(),
        surface,
        order.iter().map(|&i| shapes[i].clone()).collect(),
    );
    ok(&geometry, &cells(1.0))
}

#[test]
fn maxwell_matrices_are_reciprocal_and_positive_definite() {
    for surface in CONVENTIONS {
        let panels = three_conductors(surface, [0, 1, 2, 3]);
        assert_eq!(panels.conductors, ["a", "b", "c"]);
        let open = solved(&panels, &OPEN);
        let grounded = solved(&panels, &over_ground(1.0, 0.0));
        for (what, maxwell) in [("open", &open), ("grounded", &grounded)] {
            let attofarads: Vec<Vec<f64>> = maxwell
                .matrix
                .iter()
                .map(|row| row.iter().map(|c| c * 1e18).collect())
                .collect();
            eprintln!("{surface:?}, {what}, aF: {attofarads:.3?}");
            check_maxwell(&panels, maxwell, what);
            for (i, row) in maxwell.matrix.iter().enumerate() {
                // The conductors are neighbours, so every coupling is
                // strict, and every conductor sees the reference.
                let ground: f64 = row.iter().sum();
                assert!(ground > 0.0, "{what}: row {i} sums to {ground:e}");
                for (j, &coupling) in row[..i].iter().enumerate() {
                    assert!(coupling < 0.0, "{what}: ({i}, {j})");
                }
            }
        }
        // A grounded plane below takes field lines from every conductor:
        // each holds more charge at one volt, and more of it goes to the
        // reference.
        for i in 0..3 {
            assert!(grounded.matrix[i][i] > open.matrix[i][i]);
            let ground = |maxwell: &Maxwell| maxwell.matrix[i].iter().sum::<f64>();
            assert!(ground(&grounded) > ground(&open));
        }
    }
}

#[test]
fn the_matrix_follows_the_declared_order_of_the_conductors() {
    for surface in CONVENTIONS {
        let first = three_conductors(surface, [0, 1, 2, 3]);
        let second = three_conductors(surface, [2, 1, 3, 0]);
        assert_eq!(second.conductors, ["c", "b", "a"]);
        for medium in [OPEN, over_ground(3.9, 0.2)] {
            let (c, d) = (solved(&first, &medium), solved(&second, &medium));
            for (i, name_i) in c.conductors.iter().enumerate() {
                for (j, name_j) in c.conductors.iter().enumerate() {
                    let at = |name: &String| d.conductors.iter().position(|n| n == name).unwrap();
                    let (expected, actual) = (c.matrix[i][j], d.matrix[at(name_i)][at(name_j)]);
                    let scale = (c.matrix[i][i] * c.matrix[j][j]).sqrt();
                    assert!(
                        (actual - expected).abs() <= KERNEL_RTOL * scale,
                        "{name_i}, {name_j}: {actual:e} against {expected:e}"
                    );
                }
            }
        }
    }
}

#[test]
fn capacitance_scales_with_permittivity_and_size_and_ignores_placement() {
    let panels = three_conductors(SurfaceConvention::FiniteThickness, [0, 1, 2, 3]);
    let base = solved(&panels, &OPEN);
    let close = |actual: &Maxwell, factor: f64, rtol: f64, what: &str| {
        for i in 0..3 {
            for j in 0..3 {
                let scale = factor * (base.matrix[i][i] * base.matrix[j][j]).sqrt();
                assert!(
                    (actual.matrix[i][j] - factor * base.matrix[i][j]).abs() <= rtol * scale,
                    "{what} ({i}, {j}): {:e} against {:e}",
                    actual.matrix[i][j],
                    factor * base.matrix[i][j]
                );
            }
        }
    };
    // C is linear in the permittivity and in the size of the drawing.
    let medium = Medium {
        epsilon_r: 3.9,
        boundary: Boundary::Open,
    };
    close(&solved(&panels, &medium), 3.9, 1e-13, "permittivity");
    let moved = |map: &dyn Fn([f64; 3]) -> [f64; 3]| {
        let mut copy = panels.clone();
        for panel in &mut copy.panels {
            for vertex in &mut panel.vertices {
                *vertex = map(*vertex);
            }
        }
        copy
    };
    let doubled = moved(&|v| v.map(|c| 2.0 * c));
    close(&solved(&doubled, &OPEN), 2.0, 1e-13, "size");
    // A rotation about a skew axis and a shift leave it as it was: no
    // panel is level or upright any more.
    let (axis, angle) = ([0.6, 0.0, 0.8], 0.7_f64);
    let turned = moved(&|v| {
        let along: f64 = (0..3).map(|i| axis[i] * v[i]).sum();
        let cross = [
            axis[1] * v[2] - axis[2] * v[1],
            axis[2] * v[0] - axis[0] * v[2],
            axis[0] * v[1] - axis[1] * v[0],
        ];
        let shift = [3e-6, -7e-6, 11e-6];
        std::array::from_fn(|i| {
            v[i] * angle.cos()
                + cross[i] * angle.sin()
                + axis[i] * along * (1.0 - angle.cos())
                + shift[i]
        })
    });
    close(&solved(&turned, &OPEN), 1.0, PLACEMENT_RTOL, "placement");
}

#[test]
fn a_grounded_plane_acts_as_the_mirror_image_of_the_conductor() {
    // M1 and M2 sheets lie 0.325 µm either side of a plane at 0.975 µm.
    // A plate on M2 at V over the grounded plane holds the charge it
    // holds, free, at V against its mirror image on M1 at -V. The two
    // solves agree as far as the tensor rules do: over the plane a pair
    // of panels apart takes its image term by the rule of the pair
    // itself, and free by the rule that the distance to the mirror
    // panel picks.
    for edge in [f64::INFINITY, 2.0, 1.0] {
        let plate = |layer: &str, name: &str| shape(layer, name, rect(0.0, 0.0, 6.0, 4.0));
        let pair = ok(
            &layout(
                stackup(),
                SurfaceConvention::ThinSheet,
                vec![plate("M2", "plate"), plate("M1", "image")],
            ),
            &cells(edge),
        );
        let alone = ok(
            &layout(
                stackup(),
                SurfaceConvention::ThinSheet,
                vec![plate("M2", "plate")],
            ),
            &cells(edge),
        );
        let free = solved(&pair, &OPEN).matrix;
        let grounded = solved(&alone, &over_ground(1.0, 0.975)).matrix[0][0];
        let error = relative_error(grounded, free[0][0] - free[0][1]);
        eprintln!("image, edge {edge} µm: {grounded:e} F, error {error:e}");
        assert!(error < PLACEMENT_RTOL, "{edge} {error}");
    }
}

#[test]
fn distant_conductors_couple_as_point_charges() {
    // Two 2 µm square sheets 80 µm apart. Each sees the other as a point
    // charge: potential coefficients 1 / C₀ on the diagonal, C₀ that of
    // one sheet alone, and 1 / (4π ε D) off it, less terms of the order
    // (a / D)³. The inverse of that 2 by 2 matrix is the Maxwell matrix.
    let (a, distance) = (2.0, 80.0);
    let square = |x: f64, name: &str| shape("M1", name, rect(x, 0.0, x + a, a));
    let mesh_of = |shapes: Vec<Shape>| {
        ok(
            &layout(stackup(), SurfaceConvention::ThinSheet, shapes),
            &cells(0.5),
        )
    };
    let alone = solved(&mesh_of(vec![square(0.0, "a")]), &OPEN).matrix[0][0];
    let both = mesh_of(vec![square(0.0, "a"), square(distance, "b")]);
    let maxwell = solved(&both, &OPEN);
    check_maxwell(&both, &maxwell, "distant sheets");
    let (own, mutual) = (1.0 / alone, 1.0 / (4.0 * PI * EPSILON_0 * m(distance)));
    let determinant = own * own - mutual * mutual;
    let coupling = -maxwell.matrix[0][1];
    let ground: f64 = maxwell.matrix[0].iter().sum();
    eprintln!(
        "distant sheets: coupling {coupling:e} F, error {:e}; ground {ground:e} F, error {:e}",
        relative_error(coupling, mutual / determinant),
        relative_error(ground, (own - mutual) / determinant)
    );
    assert!(relative_error(coupling, mutual / determinant) < 1e-3);
    assert!(relative_error(ground, (own - mutual) / determinant) < 1e-4);
    assert!(relative_error(maxwell.matrix[0][0], own / determinant) < 1e-4);
}

/// A stackup of two thin layers whose mid-heights lie `gap_um` apart.
fn plate_stackup(gap_um: f64) -> Stackup {
    let thickness = gap_um / 5.0;
    let layer = |name: &str, number: u32, z_bottom: f64| {
        format!(
            "[[conductors]]\nname = \"{name}\"\ngds_layer = {number}\ngds_datatype = 0\n\
             z_bottom_um = {z_bottom}\nthickness_um = {thickness}\n\
             sheet_resistance_ohm_per_sq = 0.1\netch_bias_um = 0.0\n\n"
        )
    };
    let toml = format!(
        "dielectrics = []\nvias = []\n\n{}{}",
        layer("LOW", 1, 0.0),
        layer("HIGH", 2, gap_um)
    );
    Stackup::from_toml(&toml).unwrap()
}

/// A stackup of one thin layer whose sheet, under
/// [`SurfaceConvention::ThinSheet`], lies `height_um` micrometres up: on
/// the top of a dielectric of that thickness.
fn sheet_stackup(height_um: f64) -> Stackup {
    // A power of two, so that the mid-height is `height_um` to the bit.
    let thickness = 0.0625;
    Stackup::from_toml(&format!(
        "dielectrics = []\nvias = []\n\n[[conductors]]\nname = \"SHEET\"\ngds_layer = 1\n\
         gds_datatype = 0\nz_bottom_um = {}\nthickness_um = {thickness}\n\
         sheet_resistance_ohm_per_sq = 0.1\netch_bias_um = 0.0\n",
        height_um - thickness / 2.0
    ))
    .unwrap()
}

#[test]
fn parallel_plates_meet_the_palmer_reference_under_edge_refinement() {
    // The `parallel-plates` case of `pex::benchmarks`: two aligned thin
    // 12 by 30 µm plates 0.25 µm apart in a uniform dielectric of 3.9,
    // floating with equal and opposite charges, no shield near.
    let cases = suite().unwrap();
    let case = cases.iter().find(|c| c.id == "parallel-plates").unwrap();
    let Inputs::Plates {
        width_um,
        length_um,
        gap_um,
        epsilon_r,
    } = case.inputs
    else {
        panic!("the parallel-plates case holds plates");
    };
    let reference = |quantity: &str| {
        let found = case.expected.iter().find(|r| r.quantity == quantity);
        found.unwrap_or_else(|| panic!("no {quantity} reference"))
    };
    let (area, finite) = (
        reference("area_capacitance"),
        reference("finite_capacitance"),
    );
    assert_eq!((area.unit.as_str(), finite.unit.as_str()), ("fF", "fF"));
    let medium = Medium {
        epsilon_r,
        boundary: Boundary::Open,
    };
    let femtofarads = |panels: &PanelMesh, what: &str| {
        let maxwell = solved(panels, &medium);
        check_maxwell(panels, &maxwell, what);
        differential(&maxwell.matrix) * 1e15
    };

    // Even cells from the mesher: 6, 3 and 1.5 µm.
    let stackup = plate_stackup(gap_um);
    let outline = || rect(0.0, 0.0, width_um, length_um);
    let geometry = layout(
        &stackup,
        SurfaceConvention::ThinSheet,
        vec![
            shape("LOW", "low", outline()),
            shape("HIGH", "high", outline()),
        ],
    );
    let even_cells: Vec<f64> = [6.0, 3.0, 1.5]
        .iter()
        .map(|&edge| femtofarads(&ok(&geometry, &cells(edge)), "even plates"))
        .collect();

    // The same 6 µm cells from the mesher, graded 0, 2, 4 and 6 times
    // towards the edges of each plate: the cuts of the hand-graded sheets
    // below, and their capacitance within 1.2e-8.
    let mut meshed_cells = Vec::new();
    for levels in [0, 2, 4, 6] {
        let panels = ok(&geometry, &graded_cells(6.0, levels));
        meshed_cells.push((
            panels.panels.len(),
            femtofarads(&panels, "graded plates from the mesher"),
        ));
    }
    eprintln!(
        "parallel plates from the mesher, 6 µm cells graded 0, 2, 4, 6 times (panels, fF) \
         {meshed_cells:.4?}"
    );

    // The 6 µm cells again, those along the edges halved 0, 2, 4 and 6
    // times towards the edge, down to 0.09 µm against the 0.25 µm gap.
    let mut edge_cells = Vec::new();
    for levels in [0, 2, 4, 6] {
        let xs = graded(width_um, 2, levels);
        let ys = graded(length_um, 5, levels);
        let mut panels = sheet(0, &xs, &ys, (0.0, 0.0), 0.0);
        panels.extend(sheet(1, &xs, &ys, (0.0, 0.0), gap_um));
        let panels = named(&["low", "high"], panels);
        edge_cells.push((panels.panels.len(), femtofarads(&panels, "graded plates")));
    }
    eprintln!(
        "parallel plates, fF: area {}, Palmer {}; even cells of 6, 3, 1.5 µm {even_cells:.4?}; \
         edge cells halved 0, 2, 4, 6 times (panels, fF) {edge_cells:.4?}",
        area.value, finite.value
    );

    // The hand-cut sheets at no refinement are the mesher's.
    assert!(relative_error(edge_cells[0].1, even_cells[0]) < KERNEL_RTOL);
    // So is every hand-graded mesh the mesher's at the same grading, cut
    // for cut: the same panels, their vertices rounded in database units
    // rather than micrometres, which moves the capacitance by 1.2e-8.
    for (hand, meshed) in edge_cells.iter().zip(&meshed_cells) {
        assert_eq!(meshed.0, hand.0);
        assert!(relative_error(meshed.1, hand.1) < 1e-7);
    }
    // Every mesh refines the one before it, so the capacitance rises. It
    // already holds more than the uniform field between the plates, and
    // never more than the reference allows.
    assert!(even_cells.windows(2).all(|pair| pair[1] > pair[0]));
    assert!(edge_cells.windows(2).all(|pair| pair[1].1 > pair[0].1));
    for &value in even_cells
        .iter()
        .chain(edge_cells.iter().map(|(_, c)| c))
        .chain(meshed_cells.iter().map(|(_, c)| c))
    {
        assert!(value > area.value, "{value}");
        assert!(value < finite.value, "{value}");
    }
    // Even cells miss the charge that crowds within a gap of the edges:
    // 1.43% under the reference at 1.5 µm, outside its 1% band. Cells
    // graded to the edge are inside it at level 6, 0.78% under: cut by
    // hand or by the mesher alike.
    assert!(relative_error(even_cells[2], finite.value) < 0.015);
    assert!(!finite.compare(&case.id, even_cells[2]).unwrap().passed);
    for last in [edge_cells[3].1, meshed_cells[3].1] {
        let measured = finite.compare(&case.id, last).unwrap();
        assert!(measured.passed, "{measured:?}");
        assert!(relative_error(last, finite.value) < 0.008);
    }
    assert!(!finite.compare(&case.id, meshed_cells[2].1).unwrap().passed);
}

#[test]
fn coupled_strips_meet_the_homogeneous_limit_of_the_reference() {
    // The `coupled-strips` case of `pex::benchmarks` with its substrate
    // set to the air above it: two thin strips 500 µm wide and 250 µm
    // apart, 500 µm over a grounded plane, in a uniform ε_r = 1. The
    // case's model then gives the capacitances of the homogeneous line,
    // and its references lend their bands, 1% and 3%.
    let mut cases = suite().unwrap();
    let case = cases.iter_mut().find(|c| c.id == "coupled-strips").unwrap();
    let Inputs::CoupledStrips {
        width_and_height_um: width,
        gap_um: gap,
        ref mut epsilon_r,
    } = case.inputs
    else {
        panic!("the coupled-strips case holds strips");
    };
    *epsilon_r = 1.0;
    let model = case.evaluate().unwrap();
    for reference in &mut case.expected {
        let row = model.iter().find(|row| row.quantity == reference.quantity);
        let row = row.unwrap_or_else(|| panic!("no model {}", reference.quantity));
        assert_eq!(row.unit, "pF/m");
        reference.value = row.actual;
    }
    let reference = |quantity: &str| {
        let found = case.expected.iter().find(|r| r.quantity == quantity);
        found.unwrap_or_else(|| panic!("no {quantity} reference"))
    };
    let (own, mutual) = (reference("self_per_length"), reference("mutual_per_length"));

    // The strips are 8 and 16 widths long. Their ends are meshed alike,
    // so the difference of the two matrices is that of 8 widths of the
    // uniform line, free of the end effect: divide by its length.
    let per_length = |strips: &dyn Fn(f64) -> PanelMesh, sheet_z: f64, what: &str| {
        let medium = over_ground(1.0, sheet_z - width);
        let matrices: Vec<Vec<Vec<f64>>> = [8.0, 16.0]
            .iter()
            .map(|&widths| {
                let panels = strips(widths * width);
                let maxwell = solved(&panels, &medium);
                check_maxwell(&panels, &maxwell, what);
                maxwell.matrix
            })
            .collect();
        let entry =
            |i: usize, j: usize| (matrices[1][i][j] - matrices[0][i][j]) / m(8.0 * width) * 1e12;
        // Self, the coupling and the ground branch, in pF/m.
        (entry(0, 0), -entry(0, 1), entry(0, 0) + entry(0, 1))
    };

    // Cells one width long; across, two cells with those at the edges
    // halved 0 to 4 times towards the edge, down to 16 µm.
    let mut rows = Vec::new();
    for levels in 0..=4 {
        let strips = |length: f64| {
            let xs = graded(width, 2, levels);
            let ys = even(length, (length / width).round() as usize);
            let mut panels = sheet(0, &xs, &ys, (0.0, 0.0), 0.0);
            panels.extend(sheet(1, &xs, &ys, (width + gap, 0.0), 0.0));
            named(&["left", "right"], panels)
        };
        rows.push(per_length(&strips, 0.0, "graded strips"));
    }
    eprintln!(
        "coupled strips, pF/m: model self {:.4}, mutual {:.4}; edge cells halved 0 to 4 times \
         (self, mutual, ground) {rows:.4?}",
        own.value, mutual.value
    );
    // Each refinement brings self and coupling closer to the model.
    let errors = |pick: &dyn Fn(&(f64, f64, f64)) -> f64, value: f64| -> Vec<f64> {
        rows.iter()
            .map(|row| relative_error(pick(row), value))
            .collect()
    };
    let own_errors = errors(&|row| row.0, own.value);
    let mutual_errors = errors(&|row| row.1, mutual.value);
    assert!(own_errors.windows(2).all(|pair| pair[1] < pair[0]));
    assert!(mutual_errors.windows(2).all(|pair| pair[1] < pair[0]));
    // The last is inside the bands of the case, and the ground branch,
    // the row sum C₁₁ + C₁₂, within 1% of the model's.
    let (self_last, mutual_last, ground_last) = rows[4];
    for (reference, value) in [(own, self_last), (mutual, mutual_last)] {
        let measured = reference.compare(&case.id, value).unwrap();
        assert!(measured.passed, "{measured:?}");
    }
    assert!(own_errors[4] < 0.005 && mutual_errors[4] < 0.02);
    assert!(relative_error(ground_last, own.value - mutual.value) < 0.01);

    // The mesher's own cells, half a width square, graded 0 to 4 times
    // towards every edge, the ends of the strips included. Across the
    // strips the cells are the hand-cut ones; along them, where the
    // difference of the two lengths removes the ends, the cells are
    // finer and graded too. Each level gives what the hand-cut level
    // gives, within 1e-3.
    let meshed = |length: f64, levels: u32| {
        let strip = |y: f64, name: &str| shape("M1", name, rect(0.0, y, length, y + width));
        ok(
            &layout(
                stackup(),
                SurfaceConvention::ThinSheet,
                vec![strip(0.0, "left"), strip(width + gap, "right")],
            ),
            &graded_cells(width / 2.0, levels),
        )
    };
    let mut from_mesher = Vec::new();
    for levels in 0..=4 {
        let panels = (
            meshed(8.0 * width, levels).panels.len(),
            meshed(16.0 * width, levels).panels.len(),
        );
        // The M1 sheet lies at 0.65 µm.
        let row = per_length(
            &|length| meshed(length, levels),
            0.65,
            "graded strips from the mesher",
        );
        from_mesher.push((panels.0, panels.1, row));
    }
    eprintln!(
        "coupled strips from the mesher, half a width cells graded 0 to 4 times (panels of 8 \
         and 16 widths, self, mutual, ground) {from_mesher:.4?}"
    );
    for (levels, (hand, (_, _, meshed))) in rows.iter().zip(&from_mesher).enumerate() {
        assert!(
            relative_error(meshed.0, hand.0) < 1e-3,
            "level {levels}: self {} against {}",
            meshed.0,
            hand.0
        );
        assert!(
            relative_error(meshed.1, hand.1) < 1e-3,
            "level {levels}: mutual {} against {}",
            meshed.1,
            hand.1
        );
    }
    // The mesher at no grading misses both bands; at level 4 it is
    // inside them, without a panel cut by hand.
    for (reference, first, last) in [
        (own, (from_mesher[0].2).0, (from_mesher[4].2).0),
        (mutual, (from_mesher[0].2).1, (from_mesher[4].2).1),
    ] {
        assert!(
            !reference.compare(&case.id, first).unwrap().passed,
            "{reference:?}"
        );
        let measured = reference.compare(&case.id, last).unwrap();
        assert!(measured.passed, "{measured:?}");
    }
}

/// Two 2 by 2 µm sheets of four panels each, one over the other.
fn small_mesh() -> PanelMesh {
    let geometry = layout(
        stackup(),
        SurfaceConvention::ThinSheet,
        vec![
            shape("M1", "low", rect(0.0, 0.0, 2.0, 2.0)),
            shape("M2", "high", rect(0.0, 0.0, 2.0, 2.0)),
        ],
    );
    ok(&geometry, &cells(1.0))
}

fn refused_solve(panels: &PanelMesh, medium: &Medium, control: &SolveControl) -> SolveError {
    solve(panels, medium, control).expect_err("expected the solve to be refused")
}

#[test]
fn invalid_media_and_settings_are_refused() {
    let panels = small_mesh();
    let control = SolveControl::default();
    for epsilon_r in [0.0, -3.9, f64::INFINITY, f64::NAN] {
        let medium = Medium {
            epsilon_r,
            boundary: Boundary::Open,
        };
        let error = refused_solve(&panels, &medium, &control);
        assert!(
            matches!(error, SolveError::InvalidPermittivity(e) if e.to_bits() == epsilon_r.to_bits()),
            "{error}"
        );
    }
    for z_um in [f64::NAN, f64::NEG_INFINITY] {
        let error = refused_solve(&panels, &over_ground(1.0, z_um), &control);
        assert!(
            matches!(error, SolveError::InvalidGroundPlane(_)),
            "{error}"
        );
    }
    for bad in [0.0, -1e-9, f64::INFINITY, f64::NAN] {
        for control in [
            SolveControl {
                integral_tolerance: bad,
                ..control
            },
            SolveControl {
                potential_tolerance: bad,
                ..control
            },
        ] {
            assert_eq!(
                refused_solve(&panels, &OPEN, &control),
                SolveError::InvalidControl
            );
        }
    }
    // The M1 sheet lies at 0.65 µm: a plane there touches it, a plane
    // between the sheets leaves it below.
    for z_um in [0.65, 1.0] {
        let error = refused_solve(&panels, &over_ground(1.0, z_um), &control);
        assert_eq!(error, SolveError::PanelNotAboveGround { panel: 0 });
    }
    assert_eq!(
        refused_solve(&panels, &over_ground(1.0, 1.3), &control),
        SolveError::PanelNotAboveGround { panel: 0 }
    );
    solved(&panels, &over_ground(1.0, 0.649));
    assert!(!SolveError::InvalidControl.to_string().is_empty());
}

#[test]
fn invalid_meshes_are_refused() {
    let control = SolveControl::default();
    let refused = |panels: &PanelMesh| refused_solve(panels, &OPEN, &control);

    // A panel of a conductor that is not declared, and a conductor that
    // is declared without a panel.
    let mut panels = small_mesh();
    panels.panels[5].conductor = 2;
    assert_eq!(
        refused(&panels),
        SolveError::UnknownConductor {
            panel: 5,
            conductor: 2
        }
    );
    let mut panels = small_mesh();
    panels.conductors.push("spare".to_owned());
    assert_eq!(
        refused(&panels),
        SolveError::EmptyConductor { conductor: 2 }
    );
    let none = named(&["a"], Vec::new());
    assert_eq!(refused(&none), SolveError::EmptyConductor { conductor: 0 });

    // Panels that are not flat convex triangles or quadrilaterals.
    let square = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let malformed: [(&str, Vec<[f64; 3]>); 8] = [
        ("two vertices", square[..2].to_vec()),
        (
            "five vertices",
            vec![square[0], square[1], [1.5, 0.5, 0.0], square[2], square[3]],
        ),
        (
            "a coordinate that is not finite",
            vec![square[0], square[1], [1.0, f64::NAN, 0.0], square[3]],
        ),
        (
            "no area",
            vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
        ),
        (
            "a repeated vertex",
            vec![square[0], square[1], square[1], square[3]],
        ),
        (
            "a vertex out of the plane",
            vec![square[0], square[1], [1.0, 1.0, 0.01], square[3]],
        ),
        (
            "a corner that turns back",
            vec![square[0], square[1], [0.2, 0.2, 0.0], square[3]],
        ),
        (
            "edges that cross",
            vec![square[0], square[1], square[3], square[2]],
        ),
    ];
    for (what, corners) in malformed {
        let panels = named(
            &["a"],
            vec![hand_panel(0, &square), hand_panel(0, &corners)],
        );
        assert_eq!(
            refused(&panels),
            SolveError::InvalidPanel { panel: 1 },
            "{what}"
        );
    }

    // One panel more than a dense solve takes, refused before any work.
    let many = named(&["a"], vec![hand_panel(0, &square); 8193]);
    assert_eq!(
        refused(&many),
        SolveError::TooManyPanels {
            panels: 8193,
            limit: 8192
        }
    );
}

#[test]
fn integrals_and_excitations_that_do_not_converge_are_refused() {
    let panels = small_mesh();
    // No halving reaches a tolerance below the rounding of the rule.
    let control = SolveControl {
        integral_tolerance: f64::MIN_POSITIVE,
        max_bisections: 3,
        ..SolveControl::default()
    };
    assert_eq!(
        refused_solve(&panels, &OPEN, &control),
        SolveError::IntegralNotConverged {
            first: 0,
            second: 0
        }
    );
    // Nor does a substitution leave no residual at all.
    for max_refinements in [0, 2] {
        let control = SolveControl {
            potential_tolerance: f64::MIN_POSITIVE,
            max_refinements,
            ..SolveControl::default()
        };
        let error = refused_solve(&panels, &OPEN, &control);
        assert!(
            matches!(
                error,
                SolveError::NotConverged { conductor: 0, residual } if residual > 0.0 && residual < 1e-12
            ),
            "{error}"
        );
    }
    // The default settings solve the same mesh.
    check_maxwell(&panels, &solved(&panels, &OPEN), "small mesh");
}

#[test]
fn coincident_panels_are_a_singular_solve() {
    // Two conductors drawn as one and the same panel cannot hold
    // different potentials: they touch, which is refused before the
    // factorisation meets the repeated row.
    let square = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let panels = named(
        &["a", "b"],
        vec![hand_panel(0, &square), hand_panel(1, &square)],
    );
    assert_eq!(
        refused_solve(&panels, &OPEN, &SolveControl::default()),
        SolveError::ConductorsTouch {
            first: 0,
            second: 1
        }
    );
    // One and the same conductor drawn twice is a singular matrix.
    let panels = named(&["a"], vec![hand_panel(0, &square), hand_panel(0, &square)]);
    assert_eq!(
        refused_solve(&panels, &over_ground(1.0, -1.0), &SolveControl::default()),
        SolveError::Singular { panel: 1 }
    );
}

#[test]
fn an_empty_mesh_solves_to_an_empty_matrix() {
    let geometry = layout(stackup(), SurfaceConvention::ThinSheet, Vec::new());
    let panels = ok(&geometry, &base_mesh());
    let maxwell = solved(&panels, &OPEN);
    assert!(maxwell.conductors.is_empty());
    assert!(maxwell.matrix.is_empty());
    assert!(maxwell.charges.is_empty());
}

#[test]
fn repeated_solves_are_identical() {
    let panels = three_conductors(SurfaceConvention::FiniteThickness, [0, 1, 2, 3]);
    let medium = over_ground(3.9, 0.0);
    assert_eq!(solved(&panels, &medium), solved(&panels, &medium));
}

/// The corners of an `a` by `b` rectangle at height `z` whose lowest
/// corner is `(x, y)`, counter-clockwise from above, in micrometres.
fn rectangle_at(x: f64, y: f64, a: f64, b: f64, z: f64) -> [[f64; 3]; 4] {
    [[x, y, z], [x + a, y, z], [x + a, y + b, z], [x, y + b, z]]
}

#[test]
fn a_mesh_too_coarse_for_its_branches_is_refused() {
    // A 1 by 1 sheet 0.05 under the middle of a 2 by 2 sheet. One panel
    // a sheet puts more charge on the small sheet than the large one
    // answers, a negative capacitance to infinity.
    let coarse = named(
        &["small", "large"],
        vec![
            hand_panel(0, &rectangle_at(0.5, 0.5, 1.0, 1.0, 0.0)),
            hand_panel(1, &rectangle_at(0.0, 0.0, 2.0, 2.0, 0.05)),
        ],
    );
    match refused_solve(&coarse, &OPEN, &SolveControl::default()) {
        SolveError::Underresolved {
            row: 0,
            column: 0,
            value,
        } => {
            println!("one panel a sheet: row sum {value:e} F");
            assert!(value < 0.0, "row sum {value:e}");
        }
        other => panic!("expected a mesh too coarse, got {other}"),
    }
    // Cells of 0.25 resolve it.
    let mut panels = sheet(0, &even(1.0, 4), &even(1.0, 4), (0.5, 0.5), 0.0);
    panels.extend(sheet(1, &even(2.0, 8), &even(2.0, 8), (0.0, 0.0), 0.05));
    let fine = named(&["small", "large"], panels);
    let maxwell = solved(&fine, &OPEN);
    check_maxwell(&fine, &maxwell, "sheets in cells of 0.25");
    let to_infinity: f64 = maxwell.matrix[0].iter().sum();
    println!("cells of 0.25: row sum {to_infinity:e} F");
    assert!(to_infinity > 0.0, "row sum {to_infinity:e}");

    // Two 1 by 1 sheets under the ends of a 10 by 1 sheet 0.05 above
    // them, one panel each: the two small sheets, 8 apart and screened,
    // come out with a positive entry between them.
    let coarse = named(
        &["left", "right", "over"],
        vec![
            hand_panel(0, &rectangle_at(0.0, 0.0, 1.0, 1.0, 0.0)),
            hand_panel(1, &rectangle_at(9.0, 0.0, 1.0, 1.0, 0.0)),
            hand_panel(2, &rectangle_at(0.0, 0.0, 10.0, 1.0, 0.05)),
        ],
    );
    match refused_solve(&coarse, &OPEN, &SolveControl::default()) {
        SolveError::Underresolved {
            row: 0,
            column: 1,
            value,
        } => {
            println!("screened sheets: entry {value:e} F");
            assert!(value > 0.0, "entry {value:e}");
        }
        other => panic!("expected a mesh too coarse, got {other}"),
    }
}

#[test]
fn coupling_over_a_grounded_plane_keeps_its_sign_at_any_distance() {
    // Two equal sheets of one panel each, `h` over the plane and `d`
    // apart. With one panel a conductor the charge is uniform, so
    // `C₀₁ = −C₀₀ C₁₁ p₀₁` to the square of the coupling, and at a
    // distance the potential coefficient `p₀₁` is that of two point
    // charges over the plane, `(1/d − 1/√(d² + 4h²)) / (4π ε₀)`, written
    // here as it does not cancel. The first three distances straddle the
    // change of rule at 30 sums of radii, where two rules for the kernel
    // and its image once left a positive entry. The last has the two
    // terms agree to 10 digits.
    let point = |c: &[Vec<f64>], h: f64, d: f64| {
        let (h, d) = (m(h), m(d));
        let mirrored = (d * d + 4.0 * h * h).sqrt();
        let p = 4.0 * h * h / (d * mirrored * (d + mirrored)) / (4.0 * PI * EPSILON_0);
        -c[0][0] * c[1][1] * p
    };
    let cases: [(f64, f64, f64, &[f64], f64); 2] = [
        (0.7, 2.4, 0.2, &[74.998, 74.999, 75.001], 1e-3),
        (0.01, 0.01, 0.1, &[10_000.0], 1e-9),
    ];
    for (a, b, h, distances, rtol) in cases {
        let mut couplings = Vec::new();
        for &d in distances {
            let panels = named(
                &["a", "b"],
                vec![
                    hand_panel(0, &rectangle_at(0.0, 0.0, a, b, h)),
                    hand_panel(1, &rectangle_at(d, 0.0, a, b, h)),
                ],
            );
            let maxwell = solved(&panels, &over_ground(1.0, 0.0));
            let what = format!("{a} by {b} sheets {h} over ground, {d} apart");
            check_maxwell(&panels, &maxwell, &what);
            let c = &maxwell.matrix;
            let expected = point(c, h, d);
            println!("{what}: C01 {:e} F, point charges {expected:e} F", c[0][1]);
            assert!(c[0][1] < 0.0 && c[1][0] < 0.0, "{what}: {:e}", c[0][1]);
            assert!(
                relative_error(c[0][1], expected) <= rtol,
                "{what}: {:e} against {expected:e}",
                c[0][1]
            );
            couplings.push(c[0][1]);
        }
        // A nanometre or two in 75 µm moves `d⁻³` by 1.2e-4 at most.
        for pair in couplings.windows(2) {
            assert!(
                relative_error(pair[1], pair[0]) <= 2e-4,
                "{:e} against {:e}",
                pair[1],
                pair[0]
            );
        }
    }
}

#[test]
fn panels_of_two_conductors_that_touch_are_refused() {
    let unit = rectangle_at(0.0, 0.0, 1.0, 1.0, 0.0);
    let cases: [(&str, [[f64; 3]; 4]); 7] = [
        ("the same panel", unit),
        ("overlapping by half", rectangle_at(0.5, 0.0, 1.0, 1.0, 0.0)),
        ("sharing an edge", rectangle_at(1.0, 0.0, 1.0, 1.0, 0.0)),
        ("sharing a corner", rectangle_at(1.0, 1.0, 1.0, 1.0, 0.0)),
        (
            "one inside the other",
            rectangle_at(0.25, 0.25, 0.5, 0.5, 0.0),
        ),
        (
            "crossing",
            [
                [0.5, -1.0, -0.5],
                [0.5, 2.0, -0.5],
                [0.5, 2.0, 0.5],
                [0.5, -1.0, 0.5],
            ],
        ),
        (
            "standing on it",
            [
                [0.5, 0.2, 0.0],
                [0.5, 0.8, 0.0],
                [0.5, 0.8, 1.0],
                [0.5, 0.2, 1.0],
            ],
        ),
    ];
    for (what, other) in cases {
        for medium in [OPEN, over_ground(1.0, -1.0)] {
            // In either order of the panels, and so of the conductors.
            for swap in [false, true] {
                let (first, second) = if swap { (other, unit) } else { (unit, other) };
                let panels = named(
                    &["a", "b"],
                    vec![hand_panel(0, &first), hand_panel(1, &second)],
                );
                assert_eq!(
                    refused_solve(&panels, &medium, &SolveControl::default()),
                    SolveError::ConductorsTouch {
                        first: 0,
                        second: 1
                    },
                    "{what}"
                );
            }
        }
    }
    // Half a side apart the two conductors are separate.
    let apart = named(
        &["a", "b"],
        vec![
            hand_panel(0, &unit),
            hand_panel(1, &rectangle_at(1.5, 0.0, 1.0, 1.0, 0.0)),
        ],
    );
    check_maxwell(&apart, &solved(&apart, &OPEN), "sheets half a side apart");
    // Panels of one conductor that share an edge are its mesh.
    let joined = named(
        &["a"],
        vec![
            hand_panel(0, &unit),
            hand_panel(0, &rectangle_at(1.0, 0.0, 1.0, 1.0, 0.0)),
        ],
    );
    check_maxwell(&joined, &solved(&joined, &OPEN), "two panels of one sheet");
}

#[test]
fn the_coupling_of_distant_panels_does_not_depend_on_the_first_vertex() {
    // A triangle and a square 50 apart, past 30 sums of their radii. The
    // rule there once sampled the bilinear map of the triangle at its
    // middle, a point that moves with the corner the map repeats, and
    // the coupling moved by 0.5% with it.
    let triangle = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let square = rectangle_at(50.0, 0.0, 1.0, 1.0, 0.0);
    for (medium, rtol) in [(OPEN, KERNEL_RTOL), (over_ground(1.0, -0.5), FAR_RTOL)] {
        let couplings: Vec<f64> = (0..3)
            .map(|turn| {
                let mut corners = triangle;
                corners.rotate_left(turn);
                let panels = named(
                    &["a", "b"],
                    vec![hand_panel(0, &corners), hand_panel(1, &square)],
                );
                let maxwell = solved(&panels, &medium);
                check_maxwell(&panels, &maxwell, "a triangle and a square");
                maxwell.matrix[0][1]
            })
            .collect();
        println!("{medium:?}: C01 {couplings:?} F");
        for coupling in &couplings[1..] {
            assert!(
                relative_error(*coupling, couplings[0]) <= rtol,
                "{medium:?}: {coupling:e} against {:e}",
                couplings[0]
            );
        }
    }
}

fn dielectric_stack(spec: &[(f64, f64, f64)]) -> Stackup {
    Stackup {
        dielectrics: spec
            .iter()
            .map(
                |&(z_bottom_um, thickness_um, epsilon_r)| pex::stackup::DielectricLayer {
                    z_bottom_um,
                    thickness_um,
                    epsilon_r,
                    conductivity_s_per_m: 0.0,
                    loss_tangent: 0.0,
                },
            )
            .collect(),
        conductors: vec![],
        vias: vec![],
        reference_temperature_c: None,
    }
}

fn layered_solve(p: &PanelMesh, stack: &Stackup, top: f64, back: Backside) -> Maxwell {
    let medium = StratifiedMedium::new(stack, top, back).unwrap();
    let maxwell = solve_stratified(p, &medium, &SolveControl::default()).unwrap();
    check_maxwell(p, &maxwell, "stratified medium");
    maxwell
}

fn compare_layered(actual: &Maxwell, reference: &Maxwell) {
    for (i, row) in reference.matrix.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            let scale = (row[i] * reference.matrix[j][j]).sqrt();
            assert!(
                (actual.matrix[i][j] - c).abs() < 1e-6 * scale,
                "{i},{j}: {actual:?} vs {reference:?}"
            );
        }
    }
}

#[test]
fn stratified_uniform_stack_and_single_interface_limits() {
    let mut sheets = Vec::new();
    for (i, z) in [0.4, 1.0, 3.0].into_iter().enumerate() {
        sheets.extend(sheet(i, &[0.0, 1.0], &[0.0, 1.0], (i as f64, 0.0), z));
    }
    let panels = named(&["z", "a", "m"], sheets);
    let uniform = dielectric_stack(&[(1.0, 1.0, 4.0), (0.0, 1.0, 4.0)]);
    for (back, boundary) in [
        (Backside::Open { epsilon_r: 4.0 }, Boundary::Open),
        (Backside::Ground, Boundary::GroundPlane { z_um: 0.0 }),
    ] {
        let layered = layered_solve(&panels, &uniform, 4.0, back);
        compare_layered(
            &layered,
            &solved(
                &panels,
                &Medium {
                    epsilon_r: 4.0,
                    boundary,
                },
            ),
        );
    }
    let p = named(
        &["b", "a"],
        [
            sheet(0, &[0., 1.], &[0., 1.], (0., 0.), 2.),
            sheet(1, &[0., 1.], &[0., 1.], (1.3, 0.), 2.),
        ]
        .concat(),
    );
    let layered = layered_solve(&p, &uniform, 2., Backside::Open { epsilon_r: 4. });
    compare_layered(
        &layered,
        &solved(
            &p,
            &Medium {
                epsilon_r: 3.,
                boundary: Boundary::Open,
            },
        ),
    );
}

#[test]
fn stratified_split_and_document_order_do_not_change_the_solution() {
    let pieces = [(0., 0.5, 5.), (0.5, 0.2, 3.), (0.7, 0.3, 3.)];
    let whole = dielectric_stack(&[(0., 0.5, 5.), (0.5, 0.5, 3.)]);
    let mut panels = vec![];
    for (i, z) in [-0.4, 0.3, 0.5, 0.8, 1.2].into_iter().enumerate() {
        panels.extend(sheet(i, &[0., 0.5], &[0., 0.5], (i as f64, 0.), z));
    }
    let p = named(&["e", "d", "c", "b", "a"], panels);
    let back = Backside::Open { epsilon_r: 2. };
    let expected = layered_solve(&p, &whole, 1., back);
    compare_layered(
        &layered_solve(&p, &dielectric_stack(&pieces), 1., back),
        &expected,
    );
    let rev = pieces.into_iter().rev().collect::<Vec<_>>();
    assert_eq!(
        layered_solve(&p, &dielectric_stack(&rev), 1., back),
        expected
    );
}

#[test]
fn stratified_invalid_stacks_and_panels() {
    let open = Backside::Open { epsilon_r: 1. };
    let new = |spec: &[(f64, f64, f64)]| StratifiedMedium::new(&dielectric_stack(spec), 1., open);
    assert_eq!(new(&[]).unwrap_err(), SolveError::NoDielectrics);
    for (bottom, depth) in [(0., 0.), (0., -1.), (f64::NAN, 1.), (f64::MAX, f64::MAX)] {
        assert!(matches!(
            new(&[(bottom, depth, 1.)]),
            Err(SolveError::InvalidSlab { slab: 0 })
        ));
    }
    assert!(new(&[(0.1, 0.2, 2.), (0.3, 0.2, 3.)]).is_ok());
    for z in [0.9, 1.1] {
        assert!(matches!(
            new(&[(0., 1., 1.), (z, 1., 2.)]),
            Err(SolveError::SlabDiscontinuity { .. })
        ));
    }
    for e in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(matches!(
            new(&[(0., 1., e)]),
            Err(SolveError::InvalidPermittivity(_))
        ));
        let s = dielectric_stack(&[(0., 1., 3.)]);
        assert!(matches!(
            StratifiedMedium::new(&s, e, open),
            Err(SolveError::InvalidPermittivity(_))
        ));
        assert!(matches!(
            StratifiedMedium::new(&s, 1., Backside::Open { epsilon_r: e }),
            Err(SolveError::InvalidPermittivity(_))
        ));
    }
    let m =
        StratifiedMedium::new(&dielectric_stack(&[(0., 1., 3.)]), 1., Backside::Ground).unwrap();
    let run = |p: &PanelMesh| solve_stratified(p, &m, &SolveControl::default());
    for z in [-1., 0.] {
        assert_eq!(
            run(&named(&["p"], sheet(0, &[0., 1.], &[0., 1.], (0., 0.), z))),
            Err(SolveError::PanelNotAboveGround { panel: 0 })
        );
    }
    let wall = |top| {
        named(
            &["wall"],
            vec![hand_panel(
                0,
                &[[0., 0., 0.5], [1., 0., 0.5], [1., 0., top], [0., 0., top]],
            )],
        )
    };
    assert!(matches!(
        run(&wall(1.1)),
        Err(SolveError::CrossesInterface { panel: 0, .. })
    ));
    let p = wall(1.);
    check_maxwell(&p, &run(&p).unwrap(), "wall ending at interface");
    let mut touching = sheet(0, &[0., 1.], &[0., 1.], (0., 0.), 1.);
    touching.extend(sheet(1, &[1., 2.], &[0., 1.], (0., 0.), 1.));
    assert!(matches!(
        run(&named(&["a", "b"], touching)),
        Err(SolveError::ConductorsTouch { .. })
    ));
    let invalid = SolveControl {
        potential_tolerance: 0.,
        ..SolveControl::default()
    };
    assert_eq!(
        solve_stratified(&p, &m, &invalid),
        Err(SolveError::InvalidControl)
    );
}

#[test]
fn stratified_series_dielectric_plate() {
    let stack = dielectric_stack(&[(0., 0.4, 8.), (0.4, 0.6, 3.)]);
    let mut last = 1.0;
    for width in [8., 16., 32., 64.] {
        let grid = even(width, 2);
        let p = named(&["plate"], sheet(0, &grid, &grid, (0., 0.), 1.));
        let c = layered_solve(&p, &stack, 1., Backside::Ground).matrix[0][0];
        let reference = EPSILON_0 * m(width).powi(2) / m(0.4 / 8. + 0.6 / 3.);
        let error = relative_error(c, reference);
        eprintln!("stratified plate W/H={width}: {c:e} F, series {reference:e} F, relative error {error:.6}");
        assert!(error < last);
        last = error;
    }
    assert!(last < 0.05);
}

#[test]
fn stratified_coupled_strips() {
    let cases = suite().unwrap();
    let case = cases.iter().find(|c| c.id == "coupled-strips").unwrap();
    let Inputs::CoupledStrips {
        width_and_height_um: w,
        gap_um: gap,
        epsilon_r,
    } = case.inputs
    else {
        panic!()
    };
    let model = case.evaluate().unwrap();
    let stack = dielectric_stack(&[(0., w, epsilon_r)]);
    let mut measured = vec![];
    for levels in [0, 2, 4, 6] {
        let xs = graded(w, 2, levels);
        let matrix = |n| {
            let ys = even(w * n as f64, n);
            let mut sheets = sheet(0, &xs, &ys, (0., 0.), w);
            sheets.extend(sheet(1, &xs, &ys, (w + gap, 0.), w));
            layered_solve(
                &named(&["left", "right"], sheets),
                &stack,
                1.,
                Backside::Ground,
            )
            .matrix
        };
        let short = matrix(8);
        let long = matrix(16);
        let row = [
            (long[0][0] - short[0][0]) * 1e12 / m(8. * w),
            (short[0][1] - long[0][1]) * 1e12 / m(8. * w),
        ];
        eprintln!("stratified strips, level {levels}, (self, mutual) {row:.5?} pF/m");
        measured.push(row);
    }
    for (i, name) in ["self_per_length", "mutual_per_length"]
        .into_iter()
        .enumerate()
    {
        let expected = case.expected.iter().find(|r| r.quantity == name).unwrap();
        let fit = model.iter().find(|r| r.quantity == name).unwrap().actual;
        let last = measured.last().unwrap()[i];
        eprintln!(
            "stratified strips {name}: model {fit:.5}, reference {:.5} pF/m",
            expected.value
        );
        assert!(measured
            .windows(2)
            .all(|pair| relative_error(pair[1][i], fit) < relative_error(pair[0][i], fit)));
        assert!(
            expected.compare(&case.id, last).unwrap().passed,
            "{name} {last}, expected {expected:?}"
        );
    }

    // The same strips from the mesher, on a layer whose sheet lies on
    // the dielectric: the base mesh of one cell a strip, graded 0, 2, 4
    // and 6 times towards every edge, the ends included. Each level comes
    // closer to the model, the first is outside both bands and the last
    // inside them, with 288 panels a solve where the hand-cut level 6
    // has 476 and 924.
    let layers = sheet_stackup(w);
    let mut meshed = Vec::new();
    for levels in [0, 2, 4, 6] {
        let strips = |n: usize| {
            let strip =
                |y: f64, name: &str| shape("SHEET", name, rect(0.0, y, w * n as f64, y + w));
            ok(
                &layout(
                    &layers,
                    SurfaceConvention::ThinSheet,
                    vec![strip(0.0, "left"), strip(w + gap, "right")],
                ),
                &graded_cells(f64::INFINITY, levels),
            )
        };
        let (short, long) = (strips(8), strips(16));
        let panels = (short.panels.len(), long.panels.len());
        let short = layered_solve(&short, &stack, 1., Backside::Ground).matrix;
        let long = layered_solve(&long, &stack, 1., Backside::Ground).matrix;
        let row = [
            (long[0][0] - short[0][0]) * 1e12 / m(8. * w),
            (short[0][1] - long[0][1]) * 1e12 / m(8. * w),
        ];
        eprintln!(
            "stratified strips from the mesher, level {levels}, {panels:?} panels, (self, mutual) \
             {row:.5?} pF/m"
        );
        meshed.push(row);
    }
    for (i, name) in ["self_per_length", "mutual_per_length"]
        .into_iter()
        .enumerate()
    {
        let expected = case.expected.iter().find(|r| r.quantity == name).unwrap();
        let fit = model.iter().find(|r| r.quantity == name).unwrap().actual;
        let distance = |row: &[f64; 2]| relative_error(row[i], fit);
        assert!(meshed
            .windows(2)
            .all(|pair| distance(&pair[1]) < distance(&pair[0])));
        assert!(!expected.compare(&case.id, meshed[0][i]).unwrap().passed);
        assert!(
            expected.compare(&case.id, meshed[3][i]).unwrap().passed,
            "{name} {}, expected {expected:?}",
            meshed[3][i]
        );
    }
}

#[test]
fn stratified_thin_film_pair_integral_matches_rectangle_images() {
    // One 18 × 12 µm panel on a 0.2 µm film. Invert the one-panel
    // Maxwell matrix to recover the actual Galerkin pair integral.
    let (a, b, h) = (18., 12., 0.2);
    let p = named(&["plate"], sheet(0, &[0., a], &[0., b], (0., 0.), h));
    let c = layered_solve(&p, &dielectric_stack(&[(0., h, 2.)]), 1., Backside::Ground).matrix[0][0];
    let actual = 4. * PI * EPSILON_0 * (m(a) * m(b)).powi(2) / c;
    let r: f64 = -1. / 3.;
    let mut exact = (1. + r) * aligned_rectangles(a, b, 0.);
    for n in 1..50 {
        exact -= (1. - r * r) * r.powi(n - 1) * aligned_rectangles(a, b, 2. * h * f64::from(n));
    }
    let error = relative_error(actual, exact * 1e-18);
    eprintln!("thin-film rectangle pair, relative integral error {error:e}");
    assert!(error < 1e-6);
}

#[test]
fn stratified_meshed_solid_on_dielectric() {
    let geometry = layout(
        stackup(),
        SurfaceConvention::FiniteThickness,
        vec![shape("M1", "solid", rect(0., 0., 0.5, 0.5))],
    );
    let panels = ok(&geometry, &base_mesh());
    let c = layered_solve(&panels, stackup(), 1., Backside::Ground);
    // Inserting a zero-contrast face through the metal walls changes no
    // physics, even when the new boundary would bisect a panel.
    let split = dielectric_stack(&[(0., 0.5, 4.), (0.5, 0.15, 1.), (0.65, 0.3, 1.)]);
    assert_eq!(layered_solve(&panels, &split, 1., Backside::Ground), c);
}

/// The two slabs and the one metal of a wire that lies on the upper slab.
const LONG_WIRE_STACKUP: &str = r#"
vias = []

[[dielectrics]]
z_bottom_um = 0.0
thickness_um = 2.0061
epsilon_r = 3.9

[[dielectrics]]
z_bottom_um = 2.0061
thickness_um = 0.78
epsilon_r = 4.2

[[conductors]]
name = "met2"
gds_layer = 69
gds_datatype = 20
z_bottom_um = 2.0061
thickness_um = 0.36
sheet_resistance_ohm_per_sq = 0.125
etch_bias_um = 0.0
"#;

/// Thick walls and faces 10 µm long and unrefined, 0.2 µm wide, over slabs
/// thinner than a micrometre: the smooth remainder between a face and a
/// wall did not converge by tensor rules over the whole panels.
#[test]
fn stratified_long_thick_wires() {
    let stack = Stackup::from_toml(LONG_WIRE_STACKUP).unwrap();
    let geometry = layout(
        &stack,
        SurfaceConvention::FiniteThickness,
        vec![
            shape("met2", "a", rect(0., 0., 10., 0.2)),
            shape("met2", "b", rect(0., 0.4, 10., 0.6)),
        ],
    );
    let coarse = ok(&geometry, &base_mesh());
    let c = layered_solve(&coarse, &stack, 1., Backside::Ground);

    // The same wires cut into 1 µm cells. Constant panel charges bound the
    // capacitance from below more loosely on the coarse mesh.
    let fine = layered_solve(&ok(&geometry, &cells(1.)), &stack, 1., Backside::Ground);
    for i in 0..2 {
        for j in 0..2 {
            let error = relative_error(c.matrix[i][j], fine.matrix[i][j]);
            eprintln!("long wires [{i}][{j}]: unrefined against 1 um cells {error:e}");
            assert!(error < 0.005, "{i},{j}: {c:?} vs {fine:?}");
        }
    }

    // Slabs and air within 1e-9 of one permittivity keep the stratified
    // kernel but must give the uniform solve over ground.
    let near_uniform = dielectric_stack(&[(0., 2.0061, 3.9), (2.0061, 0.78, 3.9 * (1. + 1e-9))]);
    compare_layered(
        &layered_solve(&coarse, &near_uniform, 3.9, Backside::Ground),
        &solved(
            &coarse,
            &Medium {
                epsilon_r: 3.9,
                boundary: Boundary::GroundPlane { z_um: 0.0 },
            },
        ),
    );
}

/// Slabs of `(z_bottom_um, thickness_um, epsilon_r, conductivity_s_per_m)`.
fn conductive_stack(spec: &[(f64, f64, f64, f64)]) -> Stackup {
    Stackup {
        dielectrics: spec
            .iter()
            .map(
                |&(z_bottom_um, thickness_um, epsilon_r, conductivity_s_per_m)| {
                    pex::stackup::DielectricLayer {
                        z_bottom_um,
                        thickness_um,
                        epsilon_r,
                        conductivity_s_per_m,
                        loss_tangent: 0.0,
                    }
                },
            )
            .collect(),
        conductors: vec![],
        vias: vec![],
        reference_temperature_c: None,
    }
}

/// Relative permittivity of silicon and of its oxide.
const SILICON: f64 = 11.9;
const OXIDE: f64 = 3.9;

/// Conductivity in S/m of silicon of 10 Ω·cm, which is 0.1 Ω·m.
const SIGMA_10_OHM_CM: f64 = 10.0;

/// A complex number as its real and imaginary parts.
type Phasor = [f64; 2];

fn phasor_div(a: Phasor, b: Phasor) -> Phasor {
    let scale = b[0] * b[0] + b[1] * b[1];
    [
        (a[0] * b[0] + a[1] * b[1]) / scale,
        (a[1] * b[0] - a[0] * b[1]) / scale,
    ]
}

/// `|actual - expected| / |expected|` in the complex plane.
fn phasor_error(actual: Phasor, expected: Phasor) -> f64 {
    (actual[0] - expected[0]).hypot(actual[1] - expected[1]) / expected[0].hypot(expected[1])
}

/// The one-dimensional admittance in siemens of slabs stacked between two
/// plates of `area_um2` at the angular frequency `omega`. Each slab of
/// `(thickness_um, epsilon_r, conductivity_s_per_m)` is its capacitor in
/// parallel with its conductance, `(σ + jω ε) A / d`, and the slabs are in
/// series: `Y = A / Σ d / (σ + jω ε)`.
fn series_admittance(area_um2: f64, omega: f64, slabs: &[(f64, f64, f64)]) -> Phasor {
    let mut impedance = [0.0, 0.0];
    for &(thickness_um, epsilon_r, sigma) in slabs {
        let slab = phasor_div(
            [m(thickness_um), 0.0],
            [sigma, omega * epsilon_r * EPSILON_0],
        );
        impedance = [impedance[0] + slab[0], impedance[1] + slab[1]];
    }
    phasor_div([m2(area_um2), 0.0], impedance)
}

/// Width of the centre plate of the guarded electrode, its gap to the
/// guard, the width of the guard ring and the height of the guard roof
/// over the plate, in micrometres.
const GUARDED_WIDTH: f64 = 20.0;
const GUARDED_GAP: f64 = 0.01;
const GUARD_RING: f64 = 20.0;
const GUARD_ROOF: f64 = 1.0;

/// A guarded electrode at height `z`: the one-panel square plate `centre`
/// on `[0, w]²`, and around it the conductor `guard`, a coplanar ring
/// from the gap outwards and, with `roof`, a sheet over plate and ring
/// alike. Ring and roof are cut into `frames` square frames of equal
/// width, four rectangles each, and the roof has one more panel over the
/// plate.
///
/// With both conductors at one potential there is no field between plate
/// and roof and none across the gap, so the plate collects through the
/// stack below it alone, as the plate of a one-dimensional capacitor.
fn guarded_plate(z: f64, frames: usize, roof: bool) -> PanelMesh {
    let (w, g) = (GUARDED_WIDTH, GUARDED_GAP);
    let rectangle = |conductor, x: [f64; 2], y: [f64; 2], z: f64| {
        hand_panel(
            conductor,
            &[
                [x[0], y[0], z],
                [x[1], y[0], z],
                [x[1], y[1], z],
                [x[0], y[1], z],
            ],
        )
    };
    let mut panels = vec![rectangle(0, [0.0, w], [0.0, w], z)];
    let (lo, hi) = (-g, w + g);
    for height in [z, z + GUARD_ROOF] {
        if height > z {
            if !roof {
                break;
            }
            panels.push(rectangle(1, [lo, hi], [lo, hi], height));
        }
        for cut in even(GUARD_RING, frames).windows(2) {
            let (a, b) = (cut[0], cut[1]);
            panels.push(rectangle(1, [lo - b, hi + b], [lo - b, lo - a], height));
            panels.push(rectangle(1, [lo - b, hi + b], [hi + a, hi + b], height));
            panels.push(rectangle(1, [lo - b, lo - a], [lo - a, hi + a], height));
            panels.push(rectangle(1, [hi + a, hi + b], [lo - a, hi + a], height));
        }
    }
    named(&["centre", "guard"], panels)
}

/// The current into the centre plate of [`guarded_plate`] with the guard
/// driven in phase with it: the sum of its row of `Y`.
fn guarded_current(y: &Admittance) -> Phasor {
    [
        y.conductance[0][0] + y.conductance[0][1],
        y.omega() * (y.capacitance[0][0] + y.capacitance[0][1]),
    ]
}

/// Whether the symmetric part of `matrix` with `allowance` added to its
/// diagonal is positive definite.
fn definite_with(matrix: &[Vec<f64>], allowance: f64) -> bool {
    let shifted: Vec<Vec<f64>> = matrix
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .map(|(j, &entry)| if i == j { entry + allowance } else { entry })
                .collect()
        })
        .collect();
    positive_definite(&shifted)
}

/// The invariants of an admittance matrix `Y = G + jω C_eff`: the ports
/// and the frequency it names, reciprocity within 1e-12 of the geometric
/// mean of the diagonal magnitudes, a positive definite `C_eff`, and a `G`
/// that is positive semidefinite to 1e-9 of `ω` times the largest
/// diagonal entry of `C_eff`. A `dissipative` fixture, in which every
/// excitation drives a field through a conductive slab, must also have a
/// positive definite `G`.
fn check_admittance(
    panels: &PanelMesh,
    y: &Admittance,
    frequency_hz: f64,
    dissipative: bool,
    what: &str,
) {
    let n = panels.conductors.len();
    let omega = 2.0 * PI * frequency_hz;
    let (g, c) = (&y.conductance, &y.capacitance);
    assert_eq!(y.conductors, panels.conductors, "{what}");
    assert_eq!(y.frequency_hz.to_bits(), frequency_hz.to_bits(), "{what}");
    assert_eq!(y.omega(), omega, "{what}");
    assert_eq!((g.len(), c.len()), (n, n), "{what}");
    let mut largest = 0.0_f64;
    for i in 0..n {
        assert_eq!((g[i].len(), c[i].len()), (n, n), "{what}");
        largest = largest.max(c[i][i]);
        for j in 0..n {
            assert!(g[i][j].is_finite() && c[i][j].is_finite(), "{what}");
            assert_eq!(y.admittance(i, j), [g[i][j], omega * c[i][j]], "{what}");
        }
    }
    admittance_checks::check_reciprocity(y, what);
    assert!(
        positive_definite(c),
        "{what}: C_eff is not positive definite"
    );
    assert!(
        definite_with(g, 1e-9 * omega * largest),
        "{what}: G is not positive semidefinite: {g:?}"
    );
    if dissipative {
        assert!(positive_definite(g), "{what}: G is not positive definite");
    }
}

fn lossy_solve(panels: &PanelMesh, medium: &StratifiedMedium, frequency_hz: f64) -> Admittance {
    solve_admittance(panels, medium, frequency_hz, &SolveControl::default())
        .unwrap_or_else(|error| panic!("expected an admittance at {frequency_hz} Hz, got {error}"))
}

#[test]
fn lossy_guarded_plate_meets_the_series_admittance_under_refinement() {
    // 1 µm of oxide on 4 µm of 10 Ω·cm silicon over a grounded backside,
    // air above.
    let (d_si, d_ox) = (4.0, 1.0);
    let stack = conductive_stack(&[
        (0.0, d_si, SILICON, SIGMA_10_OHM_CM),
        (d_si, d_ox, OXIDE, 0.0),
    ]);
    let medium = StratifiedMedium::new(&stack, 1.0, Backside::Ground).unwrap();
    let slabs = [(d_ox, OXIDE, 0.0), (d_si, SILICON, SIGMA_10_OHM_CM)];
    // The two corners of the series admittance, in rad/s: the dielectric
    // relaxation of silicon, where its loss tangent σ / (ω ε) is one, and
    // below it the corner of the substrate resistance with both
    // capacitors.
    let relaxation = SIGMA_10_OHM_CM / (SILICON * EPSILON_0);
    let corner = SIGMA_10_OHM_CM / ((SILICON + OXIDE * d_si / d_ox) * EPSILON_0);
    assert!((SIGMA_10_OHM_CM / (relaxation * SILICON * EPSILON_0) - 1.0).abs() < 1e-15);
    assert!((relaxation / (2.0 * PI) / 15.105e9 - 1.0).abs() < 1e-4);
    assert!(corner < 0.5 * relaxation);

    // The plate collects out to the middle of its gap to the guard.
    let effective = (GUARDED_WIDTH + GUARDED_GAP).powi(2);
    let drawn = GUARDED_WIDTH.powi(2);
    let mut finest = Vec::new();
    for (what, omega) in [
        ("0.01 of the lower corner", 0.01 * corner),
        ("the relaxation frequency", relaxation),
        ("100 times the relaxation frequency", 100.0 * relaxation),
    ] {
        let frequency_hz = omega / (2.0 * PI);
        let mut last = f64::INFINITY;
        let mut current = [0.0; 2];
        for frames in [1, 2, 4] {
            let panels = guarded_plate(d_si + d_ox, frames, true);
            let y = lossy_solve(&panels, &medium, frequency_hz);
            check_admittance(&panels, &y, frequency_hz, true, what);
            current = guarded_current(&y);
            let error = phasor_error(current, series_admittance(effective, omega, &slabs));
            eprintln!(
                "lossy guarded plate at {what} ({frequency_hz:.4e} Hz), {} panels: \
                 Y = {:.6e} + j {:.6e} S, relative error {:.3e} to mid-gap, {:.3e} drawn",
                panels.panels.len(),
                current[0],
                current[1],
                error,
                phasor_error(current, series_admittance(drawn, omega, &slabs)),
            );
            assert!(error < last, "{what}: {error:e} after {last:e}");
            last = error;
        }
        // Converged to the one-dimensional admittance, by either area.
        assert!(last < 5e-4, "{what}: {last:e}");
        let against_drawn = phasor_error(current, series_admittance(drawn, omega, &slabs));
        assert!(against_drawn < 0.01, "{what}: {against_drawn:e}");
        let excess = against_drawn / (2.0 * GUARDED_GAP / GUARDED_WIDTH);
        assert!((0.5..1.5).contains(&excess), "{what}: {excess}");
        // `G` on its own, which the complex error hides where `ωC` is far
        // larger. It rises as ω² from zero and levels off at a nonzero
        // plateau above relaxation.
        let conductance = series_admittance(effective, omega, &slabs)[0];
        let error = relative_error(current[0], conductance);
        eprintln!(
            "lossy guarded plate at {what}: G = {:.6e} S against {conductance:.6e} S, relative \
             error {error:.3e}",
            current[0]
        );
        assert!(error < 2e-3, "{what}: {error:e}");
        finest.push((omega, current));
    }

    // Well below the lower corner the substrate is a ground plane under
    // the oxide; well above relaxation it is a dielectric in series with
    // it. A factor of 100 beyond its corner, the series admittance itself
    // is still 0.57% from each asymptote, nearly all of it conductance.
    let oxide = OXIDE * EPSILON_0 * m2(effective) / m(d_ox);
    let both = EPSILON_0 * m2(effective) / m(d_ox / OXIDE + d_si / SILICON);
    for ((omega, current), limit) in [(finest[0], oxide), (finest[2], both)] {
        let error = phasor_error(current, [0.0, omega * limit]);
        let capacitance = relative_error(current[1] / omega, limit);
        eprintln!(
            "lossy guarded plate limit {limit:.6e} F: Y within {error:.3e}, C_eff within \
             {capacitance:.3e}"
        );
        assert!(error < 0.01, "{error:e}");
        assert!(capacitance < 5e-4, "{capacitance:e}");
        assert!(current[0] > 0.0);
    }
    // Between the two the substrate dissipates most: the loss tangent of
    // the whole stack peaks between its corners.
    let tangent = |(_, current): (f64, Phasor)| current[0] / current[1];
    assert!(tangent(finest[1]) > 30.0 * tangent(finest[0]));
    assert!(tangent(finest[1]) > 30.0 * tangent(finest[2]));

    // What the roof is for: without it the plate collects on its upper
    // face too, through the air, and no ring of this width hides that.
    let omega = 100.0 * relaxation;
    let open = guarded_plate(d_si + d_ox, 4, false);
    let y = lossy_solve(&open, &medium, omega / (2.0 * PI));
    check_admittance(&open, &y, omega / (2.0 * PI), true, "no roof");
    let excess = phasor_error(
        guarded_current(&y),
        series_admittance(effective, omega, &slabs),
    );
    eprintln!("lossy guarded plate without its roof: relative error {excess:.3e}");
    assert!(excess > 0.01, "{excess:e}");
}

/// [`conductive_stack`] with the loss tangent of each slab set.
fn lossy_stack(spec: &[(f64, f64, f64, f64)], tangents: &[f64]) -> Stackup {
    let mut stack = conductive_stack(spec);
    assert_eq!(stack.dielectrics.len(), tangents.len());
    for (slab, &tangent) in stack.dielectrics.iter_mut().zip(tangents) {
        slab.loss_tangent = tangent;
    }
    stack
}

#[test]
fn dielectric_loss_guarded_plate_meets_the_parallel_plate_admittance() {
    // One 1 µm slab on a ground plane, air above, under the guarded
    // electrode on 34 panels: G = ω C₀ ε_r tan δ + σ A / d and
    // C_eff = C₀ ε_r, with C₀ = ε₀ A / d and A to mid-gap.
    let thickness = 1.0;
    let area = m2((GUARDED_WIDTH + GUARDED_GAP).powi(2));
    let plate = EPSILON_0 * area / m(thickness);
    let panels = guarded_plate(thickness, 4, true);
    assert_eq!(panels.panels.len(), 34);
    let mut worst = 0.0_f64;
    for (sigma, tangent) in [(0.0, 0.02), (0.5, 0.0), (0.5, 0.02), (0.0, 2.0)] {
        let stack = lossy_stack(&[(0.0, thickness, OXIDE, sigma)], &[tangent]);
        let medium = StratifiedMedium::new(&stack, 1.0, Backside::Ground).unwrap();
        for frequency_hz in [1e8, 1e9, 1e10, 1e11] {
            let what = format!("σ {sigma}, tan δ {tangent}, {frequency_hz} Hz");
            let y = lossy_solve(&panels, &medium, frequency_hz);
            check_admittance(&panels, &y, frequency_hz, true, &what);
            let current = guarded_current(&y);
            let omega = y.omega();
            let conductance = omega * plate * OXIDE * tangent + sigma * area / m(thickness);
            let errors = [
                relative_error(current[0], conductance),
                relative_error(current[1] / omega, plate * OXIDE),
            ];
            eprintln!("dielectric loss plate, {what}: G, C_eff errors {errors:?}");
            for error in errors {
                assert!(error < 5e-4, "{what}: {errors:?}");
                worst = worst.max(error);
            }
        }
    }
    eprintln!("dielectric loss plate: largest relative error {worst:.3e}");
}

#[test]
fn dielectric_loss_of_two_slabs_meets_the_series_admittance() {
    // Eq. (5) of the admittance module with complex permittivities:
    // Y = jω ε₀ A / Σ dᵢ / (ε_r,ᵢ (1 − j tan δᵢ)).
    let (lower, upper) = ((2.0, 7.0, 0.3), (1.0, OXIDE, 0.01));
    let stack = lossy_stack(
        &[
            (0.0, lower.0, lower.1, 0.0),
            (lower.0, upper.0, upper.1, 0.0),
        ],
        &[lower.2, upper.2],
    );
    let medium = StratifiedMedium::new(&stack, 1.0, Backside::Ground).unwrap();
    let panels = guarded_plate(lower.0 + upper.0, 4, true);
    let area = m2((GUARDED_WIDTH + GUARDED_GAP).powi(2));
    for frequency_hz in [1e8, 1e10] {
        let omega = 2.0 * PI * frequency_hz;
        let mut impedance = [0.0, 0.0];
        for (thickness, epsilon_r, tangent) in [lower, upper] {
            let slab = phasor_div(
                [m(thickness), 0.0],
                [
                    omega * EPSILON_0 * epsilon_r * tangent,
                    omega * EPSILON_0 * epsilon_r,
                ],
            );
            impedance = [impedance[0] + slab[0], impedance[1] + slab[1]];
        }
        let expected = phasor_div([area, 0.0], impedance);
        let y = lossy_solve(&panels, &medium, frequency_hz);
        check_admittance(&panels, &y, frequency_hz, true, "two lossy slabs");
        let current = guarded_current(&y);
        let errors = [
            relative_error(current[0], expected[0]),
            relative_error(current[1], expected[1]),
        ];
        eprintln!("two lossy slabs at {frequency_hz} Hz: G, ωC errors {errors:?}");
        assert!(errors.iter().all(|&error| error < 5e-4), "{errors:?}");
    }
}

#[test]
fn dielectric_loss_multiport_is_passive_and_windowed_agrees_with_dense() {
    // The three ports of `three_ports` over lossy slabs that do not conduct.
    let panels = three_ports();
    let spec = [
        (0.0, 4.0, SILICON, 0.0),
        (4.0, 1.0, OXIDE, 0.0),
        (5.0, 0.6, 7.0, 0.0),
    ];
    let medium = StratifiedMedium::new(
        &lossy_stack(&spec, &[0.1, 0.002, 0.03]),
        1.0,
        Backside::Ground,
    )
    .unwrap();
    let everything = WindowControl {
        halo_um: 100.0,
        section_um: f64::INFINITY,
        threads: 1,
    };
    for frequency_hz in [1e8, 1e10] {
        let dense = lossy_solve(&panels, &medium, frequency_hz);
        check_admittance(&panels, &dense, frequency_hz, true, "dielectric loss");
        let windowed = solve_windowed_admittance(
            &panels,
            &medium,
            frequency_hz,
            &everything,
            &SolveControl::default(),
        )
        .unwrap();
        assert!(windowed.complete);
        let windowed = windowed.admittance;
        // The windowed solve orders its ports by name.
        let order: Vec<usize> = windowed
            .conductors
            .iter()
            .map(|name| dense.conductors.iter().position(|d| d == name).unwrap())
            .collect();
        for (found, whole) in [
            (&windowed.conductance, &dense.conductance),
            (&windowed.capacitance, &dense.capacitance),
        ] {
            for (i, &row) in order.iter().enumerate() {
                for (j, &column) in order.iter().enumerate() {
                    let scale = (whole[row][row] * whole[column][column]).sqrt();
                    assert!(
                        (found[i][j] - whole[row][column]).abs() <= 1e-9 * scale,
                        "{frequency_hz} Hz, {i} {j}: {} against {}",
                        found[i][j],
                        whole[row][column]
                    );
                }
            }
        }
    }
}

#[test]
fn dielectric_loss_is_left_out_of_the_electrostatic_solve_bit_for_bit() {
    let panels = three_ports();
    let lossless = StratifiedMedium::new(&three_port_stack(0.0), 1.0, Backside::Ground).unwrap();
    let mut stack = three_port_stack(0.0);
    for (slab, tangent) in stack.dielectrics.iter_mut().zip([0.1, 0.0, 0.3]) {
        slab.loss_tangent = tangent;
    }
    let lossy = StratifiedMedium::new(&stack, 1.0, Backside::Ground).unwrap();
    let control = SolveControl::default();
    let maxwell = solve_stratified(&panels, &lossless, &control).unwrap();
    assert_eq!(
        solve_stratified(&panels, &lossy, &control).unwrap(),
        maxwell
    );
    let y = lossy_solve(&panels, &lossy, 0.0);
    assert!(y.conductance.iter().flatten().all(|&g| g == 0.0));
    assert_eq!(y.capacitance, maxwell.matrix);
}

/// Slabs under the three ports of [`three_ports`]: 4 µm of silicon of
/// `sigma` S/m, 1 µm of oxide and 0.6 µm of a nitride of `ε_r` 7.
fn three_port_stack(sigma: f64) -> Stackup {
    conductive_stack(&[
        (0.0, 4.0, SILICON, sigma),
        (4.0, 1.0, OXIDE, 0.0),
        (5.0, 0.6, 7.0, 0.0),
    ])
}

/// Two 4 µm squares side by side on the oxide, 1 µm apart, and a 5 by
/// 2 µm strip on the nitride that bridges them, all on 1 µm cells.
fn three_ports() -> PanelMesh {
    let mut panels = sheet(0, &even(4.0, 4), &even(4.0, 4), (0.0, 0.0), 5.0);
    panels.extend(sheet(1, &even(4.0, 4), &even(4.0, 4), (5.0, 0.0), 5.0));
    panels.extend(sheet(2, &even(5.0, 5), &even(2.0, 2), (2.0, 1.0), 5.6));
    named(&["left", "right", "bridge"], panels)
}

#[test]
fn lossy_multiport_admittance_is_reciprocal_and_passive() {
    let panels = three_ports();
    let relaxation = SIGMA_10_OHM_CM / (SILICON * EPSILON_0) / (2.0 * PI);
    let stack = three_port_stack(SIGMA_10_OHM_CM);
    // Over a grounded backside every excitation drives current through
    // the silicon to ground. A slab in the open is crossed by the field
    // of every excitation as well, so both fixtures dissipate strictly.
    for (back, dissipative) in [
        (Backside::Ground, true),
        (Backside::Open { epsilon_r: 1.0 }, true),
    ] {
        let medium = StratifiedMedium::new(&stack, 1.0, back).unwrap();
        for scale in [1e-4, 1.0, 1e4] {
            let frequency_hz = scale * relaxation;
            let y = lossy_solve(&panels, &medium, frequency_hz);
            let what = format!("three ports, {back:?}, {scale} of relaxation");
            check_admittance(&panels, &y, frequency_hz, dissipative, &what);
            let (g, c) = (&y.conductance, &y.capacitance);
            eprintln!(
                "lossy {what}: G diagonal {:.4e}, {:.4e}, {:.4e} S, C_eff diagonal {:.4e}, \
                 {:.4e}, {:.4e} F",
                g[0][0], g[1][1], g[2][2], c[0][0], c[1][1], c[2][2]
            );
            // Every excitation dissipates, the odd one that puts no net
            // charge on the two squares included.
            for v in [
                [1.0, 0.0, 0.0],
                [1.0, -1.0, 0.0],
                [1.0, 1.0, -1.0],
                [0.3, -0.2, 1.0],
            ] {
                let power: f64 = (0..3)
                    .flat_map(|i| (0..3).map(move |j| (i, j)))
                    .map(|(i, j)| v[i] * g[i][j] * v[j])
                    .sum();
                assert!(power > 0.0, "{what}: {v:?} dissipates {power:e} W");
            }
            // The mirror image of the fixture swaps the two squares.
            assert!(relative_error(g[0][0], g[1][1]) < 1e-6, "{what}");
            assert!(relative_error(c[0][0], c[1][1]) < 1e-6, "{what}");
            assert!(relative_error(c[0][2], c[1][2]) < 1e-6, "{what}");
        }
    }
}

#[test]
fn lossy_epi_over_bulk_keeps_both_silicon_slabs() {
    // 1 µm of oxide on 2 µm of 10 Ω·cm epi on 3 µm of 0.01 Ω·cm bulk:
    // two slabs of one permittivity that differ in conductivity alone.
    let (d_bulk, d_epi, d_ox) = (3.0, 2.0, 1.0);
    let sigma_bulk = 100.0 / 0.01;
    let stack = conductive_stack(&[
        (0.0, d_bulk, SILICON, sigma_bulk),
        (d_bulk, d_epi, SILICON, SIGMA_10_OHM_CM),
        (d_bulk + d_epi, d_ox, OXIDE, 0.0),
    ]);
    let medium = StratifiedMedium::new(&stack, 1.0, Backside::Ground).unwrap();
    let slabs = [
        (d_ox, OXIDE, 0.0),
        (d_epi, SILICON, SIGMA_10_OHM_CM),
        (d_bulk, SILICON, sigma_bulk),
    ];
    // Were the two merged, all 5 µm would conduct as the epi does.
    let merged = [
        (d_ox, OXIDE, 0.0),
        (d_bulk + d_epi, SILICON, SIGMA_10_OHM_CM),
    ];
    let area = (GUARDED_WIDTH + GUARDED_GAP).powi(2);
    let panels = guarded_plate(d_bulk + d_epi + d_ox, 4, true);
    let relaxation = SIGMA_10_OHM_CM / (SILICON * EPSILON_0);
    for scale in [0.01, 1.0, 100.0] {
        let omega = scale * relaxation;
        let frequency_hz = omega / (2.0 * PI);
        let y = lossy_solve(&panels, &medium, frequency_hz);
        let what = format!("epi over bulk at {scale} of the epi relaxation");
        check_admittance(&panels, &y, frequency_hz, true, &what);
        let current = guarded_current(&y);
        let error = phasor_error(current, series_admittance(area, omega, &slabs));
        let collapsed = phasor_error(current, series_admittance(area, omega, &merged));
        eprintln!(
            "lossy {what}: Y = {:.6e} + j {:.6e} S, relative error {error:.3e}, {collapsed:.3e} \
             to one merged slab",
            current[0], current[1]
        );
        assert!(error < 0.01, "{what}: {error:e}");
        if scale >= 1.0 {
            assert!(collapsed > 0.2, "{what}: {collapsed:e}");
        }
    }

    // At zero frequency the two are one dielectric: the electrostatic
    // solve of a single silicon slab, bit for bit, with no conductance.
    let one_slab = dielectric_stack(&[
        (0.0, d_bulk + d_epi, SILICON),
        (d_bulk + d_epi, d_ox, OXIDE),
    ]);
    let electrostatic = layered_solve(&panels, &one_slab, 1.0, Backside::Ground);
    let y = lossy_solve(&panels, &medium, 0.0);
    assert_eq!(y.capacitance, electrostatic.matrix);
    assert!(y.conductance.iter().flatten().all(|g| g.to_bits() == 0));

    // A panel through the face between epi and bulk is in two media once
    // they conduct apart, and in one while they do not.
    let wall = named(
        &["wall"],
        vec![hand_panel(
            0,
            &[[0., 0., 1.], [1., 0., 1.], [1., 0., 4.], [0., 0., 4.]],
        )],
    );
    assert!(matches!(
        solve_admittance(&wall, &medium, 1e9, &SolveControl::default()),
        Err(SolveError::CrossesInterface { panel: 0, z_um }) if (z_um - d_bulk).abs() < 1e-9
    ));
    let at_rest = lossy_solve(&wall, &medium, 0.0);
    assert!(at_rest.capacitance[0][0] > 0.0 && at_rest.conductance[0][0] == 0.0);
}

#[test]
fn lossy_solve_reduces_to_the_electrostatic_solve_without_conduction() {
    let panels = three_ports();
    let control = SolveControl::default();
    let relaxation = SIGMA_10_OHM_CM / (SILICON * EPSILON_0) / (2.0 * PI);
    for back in [Backside::Ground, Backside::Open { epsilon_r: 1.0 }] {
        let insulating = StratifiedMedium::new(&three_port_stack(0.0), 1.0, back).unwrap();
        let conductive =
            StratifiedMedium::new(&three_port_stack(SIGMA_10_OHM_CM), 1.0, back).unwrap();
        let reference = solve_stratified(&panels, &insulating, &control).unwrap();
        check_maxwell(&panels, &reference, "three ports, lossless");
        let same = |y: &Admittance, frequency_hz: f64, what: &str| {
            assert_eq!(y.conductors, reference.conductors, "{what}");
            assert_eq!(y.frequency_hz, frequency_hz, "{what}");
            assert_eq!(y.capacitance, reference.matrix, "{what}");
            assert!(
                y.conductance.iter().flatten().all(|g| g.to_bits() == 0),
                "{what}: {:?}",
                y.conductance
            );
            assert_eq!(y.conductance.len(), 3, "{what}");
        };
        // No slab conducts: the real solve at any frequency, with no G.
        for frequency_hz in [0.0, 50.0, 1e9, 1e15] {
            let y = lossy_solve(&panels, &insulating, frequency_hz);
            same(&y, frequency_hz, "lossless stack");
            assert_eq!(y.admittance(0, 1)[0], 0.0);
        }
        // Zero frequency: the real permittivities, whatever conducts.
        same(
            &lossy_solve(&panels, &conductive, 0.0),
            0.0,
            "zero frequency",
        );
        assert_eq!(
            solve_stratified(&panels, &conductive, &control).unwrap(),
            reference
        );

        // The complex solve tends to the real one from both sides: with
        // a conductivity that fades, and with a frequency so far above
        // relaxation that displacement current swamps conduction.
        let faint = StratifiedMedium::new(&three_port_stack(1e-9), 1.0, back).unwrap();
        for (what, y) in [
            ("faint conduction", lossy_solve(&panels, &faint, 1e9)),
            (
                "far above relaxation",
                lossy_solve(&panels, &conductive, 1e6 * relaxation),
            ),
        ] {
            check_admittance(&panels, &y, y.frequency_hz, false, what);
            let mut worst = [0.0_f64; 2];
            for i in 0..3 {
                for j in 0..3 {
                    let scale = (reference.matrix[i][i] * reference.matrix[j][j]).sqrt();
                    let c = (y.capacitance[i][j] - reference.matrix[i][j]).abs() / scale;
                    let g = y.conductance[i][j].abs() / (y.omega() * scale);
                    worst = [worst[0].max(c), worst[1].max(g)];
                }
            }
            eprintln!(
                "lossy {what}, {back:?}: C_eff within {:.3e} of the lossless matrix, \
                 G within {:.3e} of ω C",
                worst[0], worst[1]
            );
            assert!(worst[0] < 1e-6, "{what}: {worst:?}");
            assert!(worst[1] < 2e-6, "{what}: {worst:?}");
        }
    }
}

#[test]
fn lossy_invalid_frequencies_and_conductivities_are_refused() {
    let panels = three_ports();
    let control = SolveControl::default();
    let conductive =
        StratifiedMedium::new(&three_port_stack(SIGMA_10_OHM_CM), 1.0, Backside::Ground).unwrap();
    let insulating = StratifiedMedium::new(&three_port_stack(0.0), 1.0, Backside::Ground).unwrap();
    // Refused before anything is solved, lossless or not.
    for medium in [&conductive, &insulating] {
        for frequency_hz in [
            -1.0,
            -f64::MIN_POSITIVE,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            let error = solve_admittance(&panels, medium, frequency_hz, &control).unwrap_err();
            assert!(
                matches!(error, SolveError::InvalidFrequency(f) if f.to_bits() == frequency_hz.to_bits()),
                "{frequency_hz}: {error:?}"
            );
        }
    }
    // Positive, but σ / (ω ε₀) overflows.
    let tiny = 1e-310;
    assert_eq!(
        solve_admittance(&panels, &conductive, tiny, &control),
        Err(SolveError::InvalidFrequency(tiny))
    );
    assert!(solve_admittance(&panels, &insulating, tiny, &control).is_ok());
    assert_eq!(
        SolveError::InvalidFrequency(-1.0).to_string(),
        "frequency must be finite, not negative and large enough for the complex permittivity \
         to be finite, got -1 Hz"
    );

    for sigma in [-1.0, f64::NAN, f64::INFINITY] {
        let error =
            StratifiedMedium::new(&three_port_stack(sigma), 1.0, Backside::Ground).unwrap_err();
        assert!(
            matches!(error, SolveError::InvalidConductivity(s) if s.to_bits() == sigma.to_bits()),
            "{sigma}: {error:?}"
        );
    }
    assert_eq!(
        SolveError::InvalidConductivity(-1.0).to_string(),
        "conductivity must be finite and not negative, got -1 S/m"
    );

    // What the real solve refuses, the complex one refuses alike.
    let invalid = SolveControl {
        integral_tolerance: 0.0,
        ..control
    };
    assert_eq!(
        solve_admittance(&panels, &conductive, 1e9, &invalid),
        Err(SolveError::InvalidControl)
    );
    let buried = named(&["p"], sheet(0, &[0., 1.], &[0., 1.], (0., 0.), 0.0));
    assert_eq!(
        solve_admittance(&buried, &conductive, 1e9, &control),
        Err(SolveError::PanelNotAboveGround { panel: 0 })
    );
    let mut twice = sheet(0, &[0., 1.], &[0., 1.], (0., 0.), 5.0);
    twice.extend(sheet(0, &[0., 1.], &[0., 1.], (0., 0.), 5.0));
    assert_eq!(
        solve_admittance(&named(&["p"], twice), &conductive, 1e9, &control),
        Err(SolveError::Singular { panel: 1 })
    );
}

#[test]
fn lossy_meshed_solid_with_walls_is_passive_and_meets_the_lossless_limit() {
    // The 0.5 µm solid of `stratified_meshed_solid_on_dielectric`, faces
    // and walls, on its 0.5 µm dielectric of ε_r 4 over ground. Walls are
    // not horizontal rectangles, so their smooth remainder goes through
    // the tensor rules, here with complex weights.
    let geometry = layout(
        stackup(),
        SurfaceConvention::FiniteThickness,
        vec![shape("M1", "solid", rect(0., 0., 0.5, 0.5))],
    );
    let panels = ok(&geometry, &base_mesh());
    assert!(panels.panels.iter().any(|p| p.surface == Surface::Sidewall));
    let reference = layered_solve(&panels, stackup(), 1., Backside::Ground).matrix[0][0];
    let leaky = |sigma| {
        StratifiedMedium::new(
            &conductive_stack(&[(0., 0.5, 4., sigma)]),
            1.,
            Backside::Ground,
        )
        .unwrap()
    };
    let faint = lossy_solve(&panels, &leaky(1e-9), 1e9);
    check_admittance(&panels, &faint, 1e9, false, "faint solid");
    assert!(relative_error(faint.capacitance[0][0], reference) < 1e-6);

    // Relaxation of the slab: σ / (ω ε) = 1.
    let sigma = 1.0;
    let frequency_hz = sigma / (4.0 * EPSILON_0) / (2.0 * PI);
    let y = lossy_solve(&panels, &leaky(sigma), frequency_hz);
    check_admittance(&panels, &y, frequency_hz, true, "leaky solid");
    let (g, b) = (y.conductance[0][0], y.omega() * y.capacitance[0][0]);
    eprintln!("lossy meshed solid: Y = {g:.6e} + j {b:.6e} S, lossless C {reference:.6e} F");
    // Part of the field is in the air, which stores and does not
    // dissipate: the loss tangent of the port is below that of the slab,
    // and the conductance below σ/ε of the lossless capacitance.
    assert!(g > 0.0 && g < b);
    assert!(g < sigma / (4.0 * EPSILON_0) * reference);
}

/// The example of the design note with 0.6 µm of nitride over the oxide,
/// as a structure file: silicon of ε_r 11.9 conducting at 10 S/m, open
/// below, under 1 µm of oxide and the nitride.
const STRUCTURE_FILE: &str = r#"{ "format_version": 1, "length_unit_m": 1e-6,
  "entry_face": "top", "layers": [
    { "name": "silicon", "eps_r": [11.9, 0.0], "conductivity_s_m": 10.0 },
    { "name": "oxide", "eps_r": [3.9, 0.0], "thickness": 1.0 },
    { "name": "nitride", "eps_r": [7.0, 0.0], "thickness": 0.6 } ] }"#;

/// The process table of the three ports of [`three_ports`]: two squares
/// on the oxide, at 1 µm, and a strip bridging them on the nitride, at
/// 1.6 µm, with a cut from each square to the strip.
const STRUCTURE_FILE_PROCESS_TABLE: &str = r#"
dielectrics = []

[[conductors]]
name = "left"
gds_layer = 68
gds_datatype = 20
z_bottom_um = 1.0
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = 0.0

[[conductors]]
name = "right"
gds_layer = 68
gds_datatype = 44
z_bottom_um = 1.0
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = 0.0

[[conductors]]
name = "bridge"
gds_layer = 69
gds_datatype = 20
z_bottom_um = 1.6
thickness_um = 0.4
sheet_resistance_ohm_per_sq = 0.05
etch_bias_um = 0.0

[[vias]]
lower = "left"
upper = "bridge"
resistance_per_cut_ohm = 5.0
cut_width_um = 0.2

[[vias]]
lower = "right"
upper = "bridge"
resistance_per_cut_ohm = 5.0
cut_width_um = 0.2
"#;

/// The stack the reader builds from `STRUCTURE_FILE` cut off at 4 µm, with
/// the same conductors and vias, as a `pex` document.
const NATIVE_STACKUP: &str = r#"{ "dielectrics": [
    { "z_bottom_um": -4.0, "thickness_um": 4.0, "epsilon_r": 11.9,
      "conductivity_s_per_m": 10.0 },
    { "z_bottom_um": 0.0, "thickness_um": 1.0, "epsilon_r": 3.9 },
    { "z_bottom_um": 1.0, "thickness_um": 0.6, "epsilon_r": 7.0 } ],
  "conductors": [
    { "name": "left", "gds_layer": 68, "gds_datatype": 20, "z_bottom_um": 1.0,
      "thickness_um": 0.3, "sheet_resistance_ohm_per_sq": 0.1, "etch_bias_um": 0.0 },
    { "name": "right", "gds_layer": 68, "gds_datatype": 44, "z_bottom_um": 1.0,
      "thickness_um": 0.3, "sheet_resistance_ohm_per_sq": 0.1, "etch_bias_um": 0.0 },
    { "name": "bridge", "gds_layer": 69, "gds_datatype": 20, "z_bottom_um": 1.6,
      "thickness_um": 0.4, "sheet_resistance_ohm_per_sq": 0.05, "etch_bias_um": 0.0 } ],
  "vias": [
    { "lower": "left", "upper": "bridge", "resistance_per_cut_ohm": 5.0,
      "cut_width_um": 0.2 },
    { "lower": "right", "upper": "bridge", "resistance_per_cut_ohm": 5.0,
      "cut_width_um": 0.2 } ] }"#;

/// The ports of [`three_ports`] in the frame of the structure file, where
/// the top of the oxide is at 1 µm and that of the nitride at 1.6 µm.
fn three_ports_on_the_structure_file() -> PanelMesh {
    let mut panels = sheet(0, &even(4.0, 4), &even(4.0, 4), (0.0, 0.0), 1.0);
    panels.extend(sheet(1, &even(4.0, 4), &even(4.0, 4), (5.0, 0.0), 1.0));
    panels.extend(sheet(2, &even(5.0, 5), &even(2.0, 2), (2.0, 1.0), 1.6));
    named(&["left", "right", "bridge"], panels)
}

#[test]
fn r9_shared_and_native_stackups_solve_to_the_same_matrices() {
    let process_table = Stackup::from_toml(STRUCTURE_FILE_PROCESS_TABLE).unwrap();
    let native = Stackup::from_json(NATIVE_STACKUP).unwrap();
    let shared = Stackup::from_structure_file(STRUCTURE_FILE, &process_table, Some(4.0)).unwrap();
    assert!(shared.non_conducting_material_layers.is_empty());
    assert_eq!(shared.stackup, native);
    assert_eq!(shared.stackup.conductors.len(), 3);
    assert_eq!(shared.stackup.vias.len(), 2);

    let panels = three_ports_on_the_structure_file();
    assert_eq!(panels.conductors, ["left", "right", "bridge"]);
    let control = SolveControl::default();
    let relaxation = SIGMA_10_OHM_CM / (SILICON * EPSILON_0) / (2.0 * PI);
    for backside in [Backside::Ground, Backside::Open { epsilon_r: SILICON }] {
        let shared_medium = StratifiedMedium::new(&shared.stackup, 1.0, backside).unwrap();
        let native_medium = StratifiedMedium::new(&native, 1.0, backside).unwrap();
        let what = format!("structure file, {backside:?}");
        let shared_maxwell = solve_stratified(&panels, &shared_medium, &control).unwrap();
        let native_maxwell = solve_stratified(&panels, &native_medium, &control).unwrap();
        check_maxwell(&panels, &shared_maxwell, &what);
        assert_eq!(shared_maxwell, native_maxwell, "{what}");

        let shared_y = solve_admittance(&panels, &shared_medium, relaxation, &control).unwrap();
        let native_y = solve_admittance(&panels, &native_medium, relaxation, &control).unwrap();
        check_admittance(&panels, &shared_y, relaxation, true, &what);
        assert!(
            shared_y.conductance.iter().flatten().any(|&g| g > 0.0),
            "{what}"
        );
        assert_eq!(shared_y, native_y, "{what}");

        for medium in [&shared_medium, &native_medium] {
            let zero = solve_admittance(&panels, medium, 0.0, &control).unwrap();
            assert!(
                zero.conductance.iter().flatten().all(|&g| g == 0.0),
                "{what}"
            );
            assert_eq!(zero.capacitance, shared_maxwell.matrix, "{what}");
        }
    }
}

#[test]
fn r9_a_lossless_structure_file_gives_no_conductance() {
    let process_table = Stackup::from_toml(STRUCTURE_FILE_PROCESS_TABLE).unwrap();
    let file = STRUCTURE_FILE.replace(r#", "conductivity_s_m": 10.0"#, "");
    assert!(!file.contains("conductivity_s_m"));
    let shared = Stackup::from_structure_file(&file, &process_table, Some(4.0)).unwrap();
    let mut native = Stackup::from_json(NATIVE_STACKUP).unwrap();
    native.dielectrics[0].conductivity_s_per_m = 0.0;
    assert_eq!(shared.stackup, native);

    let panels = three_ports_on_the_structure_file();
    let control = SolveControl::default();
    let medium = StratifiedMedium::new(&shared.stackup, 1.0, Backside::Ground).unwrap();
    let maxwell = solve_stratified(&panels, &medium, &control).unwrap();
    let y = solve_admittance(&panels, &medium, 1e9, &control).unwrap();
    check_admittance(&panels, &y, 1e9, false, "lossless structure file");
    assert!(y.conductance.iter().flatten().all(|&g| g == 0.0));
    assert_eq!(y.capacitance, maxwell.matrix);
}

/// Two 1 µm squares on the oxide over the silicon, at `(0, 0)` and
/// `(2, 0)` µm, one panel each: a two-port fixture whose ports couple
/// through the lossy substrate. The first port is named as the ground node.
fn two_sheets() -> PanelMesh {
    let square =
        |conductor: usize, x: f64| sheet(conductor, &[0.0, 1.0], &[0.0, 1.0], (x, 0.0), 4.0);
    named(&["0", "right"], [square(0, 0.0), square(1, 2.0)].concat())
}

/// Three 1 µm squares on the oxide at `(0, 0)`, `(3, 0)` and `(0, 3)` µm,
/// one panel each, their ports named as the ground node of ngspice and its
/// two aliases: three ports that couple through the lossy substrate with no
/// conductor bridging them, so every coupling is a passive branch.
fn three_sheets() -> PanelMesh {
    let square =
        |conductor: usize, at: (f64, f64)| sheet(conductor, &[0.0, 1.0], &[0.0, 1.0], at, 4.0);
    named(
        &["0", "gnd", "NuLl"],
        [
            square(0, (0.0, 0.0)),
            square(1, (3.0, 0.0)),
            square(2, (0.0, 3.0)),
        ]
        .concat(),
    )
}

/// A shunt matrix written to SPICE may have a branch below zero by this
/// fraction of the largest diagonal entry of its matrix, the rounding of
/// the solve, and no more; the writer documents the same tolerance. The
/// matrices rebuilt from the written cards meet the extracted ones within
/// it.
const SPICE_BRANCH_RTOL: f64 = 1e-12;

/// Relative tolerance of a port current that ngspice reports, at the
/// extraction frequency, against the column of the admittance, to the
/// largest magnitude of the column: ngspice solves the written linear
/// network directly and writes sixteen digits, so the difference is its
/// rounding.
const NGSPICE_RTOL: f64 = 1e-9;

/// An admittance of `ports` at `frequency_hz` with the given matrices, as
/// `solve_admittance` would return it.
fn admittance(
    ports: &[&str],
    frequency_hz: f64,
    conductance: &[Vec<f64>],
    capacitance: &[Vec<f64>],
) -> Admittance {
    Admittance {
        conductors: ports.iter().map(|&name| name.to_owned()).collect(),
        frequency_hz,
        conductance: conductance.to_vec(),
        capacitance: capacitance.to_vec(),
    }
}

/// A positive definite two-port matrix with a strict coupling, of the
/// order of a capacitance in farads or of a small conductance in siemens.
fn unit2() -> Vec<Vec<f64>> {
    vec![vec![1.0, -0.25], vec![-0.25, 2.0]]
}

/// A positive definite three-port matrix with strict couplings.
fn unit3() -> Vec<Vec<f64>> {
    vec![
        vec![1.0, -0.25, 0.0],
        vec![-0.25, 1.0, -0.5],
        vec![0.0, -0.5, 1.0],
    ]
}

/// The largest diagonal entry of a matrix.
fn largest_diagonal(matrix: &[Vec<f64>]) -> f64 {
    (0..matrix.len()).map(|i| matrix[i][i]).fold(0.0, f64::max)
}

/// The cards of a written RC subcircuit, read back.
struct RcSubckt {
    name: String,
    ports: Vec<String>,
    /// The comment lines before the `.subckt` card.
    header: Vec<String>,
    /// Name of each resistor card, its two nodes and its resistance in ohms.
    resistors: Vec<(String, String, String, f64)>,
    /// Name of each capacitor card, its two nodes and its capacitance in
    /// farads.
    capacitors: Vec<(String, String, String, f64)>,
}

/// Reads back the cards of a written RC subcircuit. Every line is a
/// comment before the `.subckt` card or, up to the `.ends` card, one
/// resistor or capacitor card of a name, two nodes and a value.
fn parse_rc_subckt(text: &str) -> RcSubckt {
    let mut subckt = RcSubckt {
        name: String::new(),
        ports: Vec::new(),
        header: Vec::new(),
        resistors: Vec::new(),
        capacitors: Vec::new(),
    };
    let (mut started, mut ended) = (false, false);
    for line in text.lines() {
        assert!(!line.contains('\r') && !line.is_empty(), "{line:?}");
        let tokens: Vec<&str> = line.split_whitespace().collect();
        match tokens.as_slice() {
            [card, name, ports @ ..] if card.eq_ignore_ascii_case(".subckt") => {
                assert!(!started && !ended, "a second .subckt card: {line}");
                started = true;
                subckt.name = (*name).to_string();
                subckt.ports = ports.iter().map(|&p| p.to_string()).collect();
            }
            [card, name] if card.eq_ignore_ascii_case(".ends") => {
                assert!(started && !ended, "{line}");
                assert_eq!(*name, subckt.name, ".ends does not match .subckt");
                ended = true;
            }
            [comment, ..] if comment.starts_with('*') => {
                assert!(!started, "a comment inside the subcircuit: {line}");
                subckt.header.push(line.to_string());
            }
            [card, a, b, value] if started && !ended && card.starts_with(['r', 'R']) => {
                subckt.resistors.push((
                    card.to_string(),
                    a.to_string(),
                    b.to_string(),
                    value.parse::<f64>().unwrap(),
                ));
            }
            [card, a, b, value] if started && !ended && card.starts_with(['c', 'C']) => {
                subckt.capacitors.push((
                    card.to_string(),
                    a.to_string(),
                    b.to_string(),
                    value.parse::<f64>().unwrap(),
                ));
            }
            _ => panic!("unexpected card: {line}"),
        }
    }
    assert!(ended, "no .ends card:\n{text}");
    subckt
}

/// The branches of a matrix by the convention of the writer, in card
/// order: between ports `i < j` the negative of the mean of the two
/// reciprocal entries, then from each port to ground its row sum. A branch
/// that is not positive is left out.
fn branches(matrix: &[Vec<f64>]) -> Vec<(usize, Option<usize>, f64)> {
    let mut branches = Vec::new();
    for (i, row_i) in matrix.iter().enumerate() {
        for (j, row_j) in matrix.iter().enumerate().skip(i + 1) {
            let value = -row_i[j].midpoint(row_j[i]);
            if value > 0.0 {
                branches.push((i, Some(j), value));
            }
        }
    }
    for (i, row) in matrix.iter().enumerate() {
        let value = row.iter().sum();
        if value > 0.0 {
            branches.push((i, None, value));
        }
    }
    branches
}

/// Panics unless the `R` or the `C` cards of `subckt` are one card per
/// branch of `branches`, in order and numbered from 1, between the nodes of
/// the two ports or of the port and the reference `0`, with a resistance of
/// `1/g` ohm or the capacitance in farads, each reading back bit for bit.
fn assert_cards(kind: char, subckt: &RcSubckt, branches: &[(usize, Option<usize>, f64)]) {
    let cards = if kind == 'R' {
        &subckt.resistors
    } else {
        &subckt.capacitors
    };
    assert_eq!(cards.len(), branches.len(), "{kind} cards");
    for (k, (card, &(first, second, value))) in cards.iter().zip(branches).enumerate() {
        assert_eq!(card.0, format!("{kind}{}", k + 1));
        assert_eq!(card.1, subckt.ports[first], "{card:?}");
        let node = second.map_or("0".to_string(), |s| subckt.ports[s].clone());
        assert_eq!(card.2, node, "{card:?}");
        let written = if kind == 'R' { 1.0 / value } else { value };
        assert!(card.3.is_finite() && card.3 > 0.0, "{card:?}");
        assert_eq!(card.3.to_bits(), written.to_bits(), "{card:?}");
    }
}

/// The nodal matrix that cards rebuild, each adding its branch value,
/// `branch` of its card value, to the two diagonal entries and subtracting
/// it from the two off-diagonal ones. A card to the reference `0` reaches
/// ground, which is the last node with `ground` and is left out without.
fn branch_matrix(
    ports: &[String],
    cards: &[(String, String, String, f64)],
    branch: fn(f64) -> f64,
    ground: bool,
) -> Vec<Vec<f64>> {
    let n = ports.len();
    let mut matrix = vec![vec![0.0; n + usize::from(ground)]; n + usize::from(ground)];
    for (_, a, b, value) in cards {
        let a = ports.iter().position(|p| p == a).unwrap();
        let value = branch(*value);
        matrix[a][a] += value;
        if b == "0" {
            if ground {
                matrix[n][n] += value;
                matrix[a][n] -= value;
                matrix[n][a] -= value;
            }
        } else {
            let b = ports.iter().position(|p| p == b).unwrap();
            matrix[b][b] += value;
            matrix[a][b] -= value;
            matrix[b][a] -= value;
        }
    }
    matrix
}

/// Panics unless every entry of the square leading block of `got` is the
/// entry of `want`, within `SPICE_BRANCH_RTOL` of the largest diagonal
/// entry of `want`.
fn assert_block(label: &str, got: &[Vec<f64>], want: &[Vec<f64>], what: &str) {
    let n = want.len();
    assert!(
        got.len() >= n && got.iter().all(|row| row.len() >= n),
        "{label}"
    );
    let scale = largest_diagonal(want);
    for i in 0..n {
        for j in 0..n {
            assert!(
                (got[i][j] - want[i][j]).abs() <= SPICE_BRANCH_RTOL * scale,
                "{label}: {what}[{i}][{j}] reads back {} against {}",
                got[i][j],
                want[i][j]
            );
        }
    }
}

/// Writes `shunt` as the subcircuit `name`, reads the cards back and checks
/// that they are the branch network of its matrices: the ports in port
/// order under the documented node names; one card per positive branch,
/// pairs then ground, its value reading back bit for bit; the capacitance
/// matrix and the conductance matrix rebuilt from the cards are the
/// extracted ones within `SPICE_BRANCH_RTOL` of their largest diagonal
/// entry, and pass the `pex::verify` checks of a Maxwell matrix and of a
/// full conductance Laplacian, ground included.
fn assert_rc_round_trip(label: &str, shunt: &impl Shunt, name: &str) -> RcSubckt {
    let text = write_rc_subckt(shunt, name).unwrap();
    let subckt = parse_rc_subckt(&text);
    let ports = shunt.ports();
    assert_eq!(subckt.name, name, "{label}");
    assert_eq!(subckt.ports, node_names(ports).unwrap(), "{label}: {text}");

    let capacitance = shunt.capacitance();
    assert_cards('C', &subckt, &branches(capacitance));
    let maxwell = branch_matrix(&subckt.ports, &subckt.capacitors, |c| c, false);
    assert_block(label, &maxwell, capacitance, "C");
    verify::capacitance(&maxwell, 0.0).unwrap();

    match shunt.conductance() {
        None => assert!(subckt.resistors.is_empty(), "{label}: {text}"),
        Some(conductance) => {
            assert_cards('R', &subckt, &branches(conductance));
            let laplacian = branch_matrix(&subckt.ports, &subckt.resistors, |r| 1.0 / r, true);
            assert_block(label, &laplacian, conductance, "G");
            verify::conductance(
                &laplacian,
                SPICE_BRANCH_RTOL * largest_diagonal(conductance),
            )
            .unwrap();
        }
    }
    subckt
}

#[test]
fn spice_capacitance_subckt_is_the_branch_network_of_the_maxwell_matrix() {
    // The Maxwell matrix of the homogeneous solve and of the stratified
    // solve: capacitor cards alone, `-C[i][j]` between two ports and the
    // row sum from each port to ground, and nothing else.
    for surface in CONVENTIONS {
        let panels = three_conductors(surface, [0, 1, 2, 3]);
        for (what, medium) in [("open", OPEN), ("grounded", over_ground(1.0, 0.0))] {
            let maxwell = solved(&panels, &medium);
            let label = format!("{surface:?}, {what}, three conductors");
            let subckt = assert_rc_round_trip(&label, &maxwell, "maxwell");
            assert!(subckt.resistors.is_empty(), "{label}");
            // Neighbours: every coupling and every capacitance to ground
            // is strict, so there is a card for each.
            assert_eq!(subckt.capacitors.len(), 6, "{label}");
        }
    }
    let ports = three_ports();
    for back in [Backside::Ground, Backside::Open { epsilon_r: 1.0 }] {
        let medium = StratifiedMedium::new(&three_port_stack(0.0), 1.0, back).unwrap();
        let maxwell = solve_stratified(&ports, &medium, &SolveControl::default()).unwrap();
        assert_rc_round_trip("stratified three ports", &maxwell, "caps");
        // The same lossless stack through the admittance solve: no
        // conductance, so still capacitors alone, and the same cards.
        let y = lossy_solve(&ports, &medium, 1e9);
        assert!(y.conductance.iter().flatten().all(|g| g.to_bits() == 0));
        let subckt = assert_rc_round_trip("lossless admittance", &y, "caps");
        assert!(subckt.resistors.is_empty());
        assert_eq!(subckt.capacitors.len(), 6);
        let maxwell_subckt = parse_rc_subckt(&write_rc_subckt(&maxwell, "caps").unwrap());
        assert_eq!(subckt.capacitors, maxwell_subckt.capacitors);
    }
}

#[test]
fn spice_rc_subckt_is_the_branch_network_of_the_admittance() {
    // Over a grounded lossy substrate: G and C_eff both have negative
    // couplings and positive row sums, so each is a passive branch network,
    // and the cards rebuild both matrices.
    let relaxation = SIGMA_10_OHM_CM / (SILICON * EPSILON_0) / (2.0 * PI);
    let medium =
        StratifiedMedium::new(&three_port_stack(SIGMA_10_OHM_CM), 1.0, Backside::Ground).unwrap();
    for (label, panels, frequency_hz) in [
        ("three sheets at relaxation", three_sheets(), relaxation),
        ("three sheets at 1 GHz", three_sheets(), 1e9),
        ("two sheets at relaxation", two_sheets(), relaxation),
        ("two sheets at 1 GHz", two_sheets(), 1e9),
    ] {
        let y = lossy_solve(&panels, &medium, frequency_hz);
        check_admittance(&panels, &y, frequency_hz, true, label);
        let subckt = assert_rc_round_trip(label, &y, "rc");
        let n = panels.conductors.len();
        let strict = n * (n + 1) / 2;
        assert_eq!(subckt.resistors.len(), strict, "{label}");
        assert_eq!(subckt.capacitors.len(), strict, "{label}");
        for (i, row) in y.conductance.iter().enumerate() {
            eprintln!(
                "{label}: G row {i} {row:?} S, row sum {} S; C_eff row {:?} F",
                row.iter().sum::<f64>(),
                y.capacitance[i]
            );
        }
    }
}

#[test]
fn spice_rc_subckt_refuses_a_matrix_that_is_not_a_branch_network() {
    // The bridged three ports at the relaxation frequency: G is positive
    // definite and the invariants of the admittance hold, yet the current
    // into `left` rises with the voltage of `right`, a coupling no passive
    // branch can carry. The error names the coupling, and the admittance
    // is left as extracted.
    let relaxation = SIGMA_10_OHM_CM / (SILICON * EPSILON_0) / (2.0 * PI);
    let panels = three_ports();
    let medium =
        StratifiedMedium::new(&three_port_stack(SIGMA_10_OHM_CM), 1.0, Backside::Ground).unwrap();
    let y = lossy_solve(&panels, &medium, relaxation);
    check_admittance(&panels, &y, relaxation, true, "bridged ports");
    assert!(positive_definite(&y.conductance));
    assert!(y.conductance[0][1] > 0.0 && y.conductance[1][0] > 0.0);
    let kept = y.clone();
    let coupling = y.conductance[0][1].midpoint(y.conductance[1][0]);
    let expected = SpiceError::NegativeBranch {
        field: "conductance",
        first: 0,
        second: Some(1),
        value: -coupling,
        tolerance: 1e-12 * largest_diagonal(&y.conductance),
    };
    assert_eq!(write_rc_subckt(&y, "rc"), Err(expected.clone()));
    assert_eq!(
        expected.to_string(),
        format!(
            "branch conductance between ports 0 and 1 is {:e}, below zero by more than the \
             tolerance {:e}: not a passive branch network",
            -coupling,
            1e-12 * largest_diagonal(&y.conductance)
        )
    );
    assert_eq!(y, kept);

    // Over an open lossy substrate the two sheets couple in C_eff with the
    // wrong sign for a capacitor, whatever the conductance.
    let open = StratifiedMedium::new(
        &three_port_stack(SIGMA_10_OHM_CM),
        1.0,
        Backside::Open { epsilon_r: 1.0 },
    )
    .unwrap();
    let sheets = two_sheets();
    let y = lossy_solve(&sheets, &open, 1e9);
    check_admittance(&sheets, &y, 1e9, true, "two sheets, open");
    assert!(y.capacitance[0][1] > 0.0 && y.capacitance[1][0] > 0.0);
    assert_eq!(
        write_rc_subckt(&y, "rc"),
        Err(SpiceError::NegativeBranch {
            field: "capacitance",
            first: 0,
            second: Some(1),
            value: -y.capacitance[0][1].midpoint(y.capacitance[1][0]),
            tolerance: 1e-12 * largest_diagonal(&y.capacitance),
        })
    );

    // Hand-made matrices: positive semidefinite is not enough, and a
    // matrix that is not reciprocal is no branch network either.
    let valid = unit2();
    let unit = unit3();
    let (asymmetric, coupled, earthed) = (
        vec![vec![1.0, -0.3], vec![-0.5, 1.0]],
        vec![vec![2.0, 1.0], vec![1.0, 2.0]],
        vec![
            vec![1.0, -2.0, 0.0],
            vec![-2.0, 5.5, -1.0],
            vec![0.0, -1.0, 1.0],
        ],
    );
    assert!(positive_definite(&coupled) && positive_definite(&earthed));
    for (ports, capacitance, conductance, expected) in [
        (
            &["a", "b"][..],
            &valid,
            &asymmetric,
            SpiceError::NotReciprocal {
                field: "conductance",
                first: 0,
                second: 1,
                difference: 0.2,
                tolerance: 1e-12,
            },
        ),
        (
            &["a", "b"][..],
            &valid,
            &coupled,
            SpiceError::NegativeBranch {
                field: "conductance",
                first: 0,
                second: Some(1),
                value: -1.0,
                tolerance: 2e-12,
            },
        ),
        (
            &["a", "b", "c"][..],
            &unit,
            &earthed,
            SpiceError::NegativeBranch {
                field: "conductance",
                first: 0,
                second: None,
                value: -1.0,
                tolerance: 1e-12 * 5.5,
            },
        ),
        (
            &["a", "b"][..],
            &coupled,
            &valid,
            SpiceError::NegativeBranch {
                field: "capacitance",
                first: 0,
                second: Some(1),
                value: -1.0,
                tolerance: 2e-12,
            },
        ),
    ] {
        let y = admittance(ports, 1e9, conductance, capacitance);
        assert_eq!(
            write_rc_subckt(&y, "rc"),
            Err(expected.clone()),
            "{ports:?}"
        );
        assert_eq!(y.conductance, *conductance);
        assert_eq!(y.capacitance, *capacitance);
    }
    assert_eq!(
        SpiceError::NotReciprocal {
            field: "capacitance",
            first: 1,
            second: 2,
            difference: 0.25,
            tolerance: 1e-15,
        }
        .to_string(),
        "capacitance entries (1, 2) and (2, 1) differ by 0.25, more than the tolerance 1e-15"
    );

    // A branch below zero by no more than the tolerance is rounding: it is
    // written as no card. The tolerance is relative to the largest diagonal
    // entry, here 1.
    let within = -(1.0 + 5e-13);
    let beyond = -(1.0 + 2e-12);
    for (off_diagonal, resistors, expected) in [
        (5e-13, 2, None),
        (
            2e-12,
            0,
            Some(SpiceError::NegativeBranch {
                field: "conductance",
                first: 0,
                second: Some(1),
                value: -2e-12,
                tolerance: 1e-12,
            }),
        ),
        (within, 1, None),
        (
            beyond,
            0,
            Some(SpiceError::NegativeBranch {
                field: "conductance",
                first: 0,
                second: None,
                value: 1.0 + beyond,
                tolerance: 1e-12,
            }),
        ),
    ] {
        let conductance = vec![vec![1.0, off_diagonal], vec![off_diagonal, 1.0]];
        let y = admittance(&["a", "b"], 1e9, &conductance, &valid);
        let written = write_rc_subckt(&y, "rc");
        match expected {
            None => {
                let subckt = parse_rc_subckt(&written.unwrap());
                assert_eq!(subckt.resistors.len(), resistors, "{off_diagonal}");
            }
            Some(expected) => assert_eq!(written, Err(expected), "{off_diagonal}"),
        }
    }
}

/// The branch that the card of a branch of `value` carries: a capacitor
/// its capacitance, a resistor the reciprocal of the resistance `1/g` on
/// its card.
fn carried(field: &str, value: f64) -> f64 {
    if field == "conductance" {
        1.0 / (1.0 / value)
    } else {
        value
    }
}

#[test]
fn spice_rc_subckt_refuses_rounding_that_adds_up_beyond_the_tolerance() {
    // Three ports with the same coupling between every two, of the sign no
    // passive branch carries. Within the tolerance of 1e-12 of the largest
    // diagonal entry, here 1, each is rounding and has no card, yet each
    // stays in the row sums that are the branches to ground.
    let coupled = |coupling: f64| {
        vec![
            vec![1.0, coupling, coupling],
            vec![coupling, 1.0, coupling],
            vec![coupling, coupling, 1.0],
        ]
    };
    let ports = ["a", "b", "c"];
    let valid = unit3();
    let maxwell = |matrix: &[Vec<f64>]| {
        Maxwell::from_matrix(
            ports.iter().map(|&name| name.to_owned()).collect(),
            matrix.to_vec(),
        )
    };

    // Two couplings of 7.5e-13 in a row: no branch is beyond the
    // tolerance, and the diagonal entry that the three cards to ground
    // carry is 1.5e-12 from the matrix.
    let beyond = coupled(7.5e-13);
    let row_sum: f64 = beyond[0].iter().sum();
    assert!(beyond[0][1] < SPICE_BRANCH_RTOL && row_sum - 1.0 > SPICE_BRANCH_RTOL);
    let expected = |field: &'static str| SpiceError::NotRepresented {
        field,
        row: 0,
        column: 0,
        written: carried(field, row_sum),
        extracted: 1.0,
        tolerance: 1e-12,
    };
    for (conductance, capacitance, field) in [
        (&beyond, &beyond, "conductance"),
        (&beyond, &valid, "conductance"),
        (&valid, &beyond, "capacitance"),
    ] {
        let y = admittance(&ports, 1e9, conductance, capacitance);
        let kept = y.clone();
        assert_eq!(write_rc_subckt(&y, "rc"), Err(expected(field)), "{field}");
        // Nothing is adjusted to fit: the admittance is as extracted.
        assert_eq!(y, kept);
    }
    assert_eq!(
        write_rc_subckt(&maxwell(&beyond), "rc"),
        Err(expected("capacitance"))
    );
    assert_eq!(
        SpiceError::NotRepresented {
            field: "capacitance",
            row: 2,
            column: 1,
            written: 0.0,
            extracted: 2.5e-15,
            tolerance: 1e-15,
        }
        .to_string(),
        "the cards of capacitance carry 0 at entry (2, 1) against the extracted 2.5e-15, \
         further apart than the tolerance 1e-15: the branches are not the matrix"
    );

    // Two couplings of 2.5e-13 add up to 5e-13, within the tolerance: the
    // three cards to ground of each matrix are written and rebuild it.
    let within = coupled(2.5e-13);
    let subckt = assert_rc_round_trip(
        "rounding within the tolerance",
        &admittance(&ports, 1e9, &within, &within),
        "rc",
    );
    assert_eq!((subckt.resistors.len(), subckt.capacitors.len()), (3, 3));
    let subckt = assert_rc_round_trip("rounding within the tolerance", &maxwell(&within), "rc");
    assert_eq!((subckt.resistors.len(), subckt.capacitors.len()), (0, 3));

    // The mean of two reciprocal entries can be rounding where one of them
    // is not: 5e-13 and 1.3e-12 agree within the tolerance and their mean
    // of 9e-13 has no card, which leaves entry (1, 0) 1.3e-12 from the
    // zero that the cards carry.
    let uneven = vec![vec![1.0, 5e-13], vec![1.3e-12, 1.0]];
    let pair = unit2();
    for (conductance, capacitance, field) in [
        (&uneven, &pair, "conductance"),
        (&pair, &uneven, "capacitance"),
    ] {
        assert_eq!(
            write_rc_subckt(
                &admittance(&["a", "b"], 1e9, conductance, capacitance),
                "rc"
            ),
            Err(SpiceError::NotRepresented {
                field,
                row: 1,
                column: 0,
                written: 0.0,
                extracted: 1.3e-12,
                tolerance: 1e-12,
            }),
            "{field}"
        );
    }
}

#[test]
fn spice_rc_subckt_refuses_what_it_cannot_write() {
    let valid = unit2();
    let y = admittance(&["a", "b"], 1e9, &valid, &valid);
    let maxwell = Maxwell::from_matrix(vec!["a".to_owned(), "b".to_owned()], valid.clone());
    for name in [
        "", "1rc", "r c", "rc.x", "_r", "rc\u{e9}", "rc\n", "gnd", "Gnd",
    ] {
        let expected = SpiceError::InvalidSubcircuitName(name.to_string());
        assert_eq!(write_rc_subckt(&y, name), Err(expected.clone()), "{name:?}");
        assert_eq!(write_rc_subckt(&maxwell, name), Err(expected), "{name:?}");
    }

    // Ports collide under the node name rule as terminals do.
    for (ports, first, second, node) in [
        (&["Left", "left"][..], 0, 1, "left"),
        (&["n1", "1"][..], 0, 1, "n1"),
        (&["a-b", "a_b"][..], 0, 1, "a_b"),
        (&["a", "b", "B"][..], 1, 2, "B"),
    ] {
        let y = admittance(ports, 1e9, &valid, &valid);
        let expected = SpiceError::NodeNameCollision {
            first,
            second,
            node: node.to_string(),
        };
        assert_eq!(write_rc_subckt(&y, "rc"), Err(expected), "{ports:?}");
    }
    assert_eq!(
        write_rc_subckt(
            &Maxwell::from_matrix(
                vec!["x".to_owned(), "b".to_owned(), "B".to_owned()],
                unit3()
            ),
            "rc"
        ),
        Err(SpiceError::NodeNameCollision {
            first: 1,
            second: 2,
            node: "B".to_string()
        })
    );
    // The subcircuit name is checked before the ports, and the ports
    // before any matrix is read.
    let broken = admittance(&["Left", "left"], f64::NAN, &[], &[]);
    assert_eq!(
        write_rc_subckt(&broken, "gnd"),
        Err(SpiceError::InvalidSubcircuitName("gnd".to_string()))
    );
    assert_eq!(
        write_rc_subckt(&broken, "rc"),
        Err(SpiceError::NodeNameCollision {
            first: 0,
            second: 1,
            node: "left".to_string()
        })
    );

    // A number that is not finite names its matrix entry, row-major, or
    // the frequency.
    for (field, row, column, value) in [
        ("conductance", 0, 1, f64::NAN),
        ("capacitance", 1, 0, f64::INFINITY),
    ] {
        let (mut g, mut c) = (valid.clone(), valid.clone());
        let index = row * 2 + column;
        if field == "conductance" {
            g[row][column] = value;
        } else {
            c[row][column] = value;
        }
        let mut written = vec![write_rc_subckt(&admittance(&["a", "b"], 1e9, &g, &c), "rc")];
        if field == "capacitance" {
            written.push(write_rc_subckt(
                &Maxwell::from_matrix(vec!["a".to_owned(), "b".to_owned()], c),
                "rc",
            ));
        }
        // Bit for bit, as a NaN is not equal to itself.
        for written in written {
            assert!(
                matches!(
                    written,
                    Err(SpiceError::NonFinite { field: f, index: Some(i), value: v })
                        if f == field && i == index && v.to_bits() == value.to_bits()
                ),
                "{field}[{row}][{column}]"
            );
        }
    }
    for frequency_hz in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(matches!(
            write_rc_subckt(
                &admittance(&["a", "b"], frequency_hz, &valid, &valid),
                "rc"
            ),
            Err(SpiceError::NonFinite { field: "frequency", index: None, value })
                if value.to_bits() == frequency_hz.to_bits()
        ));
    }
    // A conductance so small that its resistance overflows.
    let tiny = vec![vec![1.0, -1e-320], vec![-1e-320, 1.0]];
    assert_eq!(
        write_rc_subckt(&admittance(&["a", "b"], 1e9, &tiny, &valid), "rc"),
        Err(SpiceError::NonFinite {
            field: "resistance",
            index: Some(0),
            value: f64::INFINITY
        })
    );
}

#[test]
fn spice_rc_subckt_refuses_finite_entries_that_overflow() {
    // Every entry is finite, and the coupling of 1e295 is within the
    // tolerance of 1e-12 of the diagonal entry, the largest binary64
    // number, so it is rounding with no card. The row sum overflows: the
    // branch to ground would be a capacitor of `inf` farads and, its
    // conductance inverted, a resistor of 0 ohm.
    let huge = vec![vec![f64::MAX, 1e295], vec![1e295, f64::MAX]];
    assert!(huge.iter().flatten().all(|entry| entry.is_finite()));
    assert!(huge[0][1] < SPICE_BRANCH_RTOL * largest_diagonal(&huge));
    assert_eq!(huge[0].iter().sum::<f64>(), f64::INFINITY);
    let valid = unit2();
    let maxwell = |matrix: &[Vec<f64>]| {
        Maxwell::from_matrix(vec!["a".to_owned(), "b".to_owned()], matrix.to_vec())
    };
    let overflow = |field: &'static str, port: usize, value: f64| SpiceError::NonFinite {
        field,
        index: Some(port),
        value,
    };
    for (conductance, capacitance, field) in [
        (&huge, &huge, "conductance_row_sum"),
        (&huge, &valid, "conductance_row_sum"),
        (&valid, &huge, "capacitance_row_sum"),
    ] {
        let y = admittance(&["a", "b"], 1e9, conductance, capacitance);
        let kept = y.clone();
        assert_eq!(
            write_rc_subckt(&y, "rc"),
            Err(overflow(field, 0, f64::INFINITY)),
            "{field}"
        );
        assert_eq!(y, kept);
    }
    assert_eq!(
        write_rc_subckt(&maxwell(&huge), "rc"),
        Err(overflow("capacitance_row_sum", 0, f64::INFINITY))
    );
    assert_eq!(
        overflow("conductance_row_sum", 0, f64::INFINITY).to_string(),
        "entry 0 of conductance_row_sum is inf, which cannot be written"
    );

    // The error names the port of the row, here the second of three, and
    // a row sum below every number is refused the same way.
    let second = vec![
        vec![1.0, 0.0, 0.0],
        vec![0.0, f64::MAX, 1e295],
        vec![0.0, 1e295, 1.0],
    ];
    let below = vec![
        vec![1.0, -f64::MAX, -f64::MAX],
        vec![-f64::MAX, f64::MAX, 0.0],
        vec![-f64::MAX, 0.0, f64::MAX],
    ];
    let unit = unit3();
    for (matrix, port, value) in [(&second, 1, f64::INFINITY), (&below, 0, f64::NEG_INFINITY)] {
        let ports = ["a", "b", "c"];
        assert_eq!(
            write_rc_subckt(&admittance(&ports, 1e9, matrix, &unit), "rc"),
            Err(overflow("conductance_row_sum", port, value))
        );
        assert_eq!(
            write_rc_subckt(&admittance(&ports, 1e9, &unit, matrix), "rc"),
            Err(overflow("capacitance_row_sum", port, value))
        );
    }

    // A conductance of the largest binary64 number has a finite card, the
    // resistance of 2^-1024 ohm that `1/g` rounds to, and that card
    // carries 2^1024 S, which overflows: the card is not the matrix. The
    // same matrix in farads is written as it is.
    let largest = vec![vec![f64::MAX, 0.0], vec![0.0, f64::MAX]];
    let resistance = 1.0 / largest[0][0];
    assert!(resistance.is_finite() && resistance > 0.0 && (1.0 / resistance).is_infinite());
    assert_eq!(
        write_rc_subckt(&admittance(&["a", "b"], 1e9, &largest, &valid), "rc"),
        Err(SpiceError::NotRepresented {
            field: "conductance",
            row: 0,
            column: 0,
            written: f64::INFINITY,
            extracted: f64::MAX,
            tolerance: 1e-12 * f64::MAX,
        })
    );
    let subckt = assert_rc_round_trip("largest capacitance", &maxwell(&largest), "rc");
    assert_eq!(subckt.capacitors.len(), 2);
    assert!(subckt.capacitors.iter().all(|card| card.3 == f64::MAX));
}

#[test]
fn spice_rc_subckt_bytes_and_port_mapping_are_deterministic() {
    // Two independent solves of one layout write the same bytes.
    let medium =
        StratifiedMedium::new(&three_port_stack(SIGMA_10_OHM_CM), 1.0, Backside::Ground).unwrap();
    let first = lossy_solve(&three_sheets(), &medium, 1e9);
    let second = lossy_solve(&three_sheets(), &medium, 1e9);
    assert_eq!(
        write_rc_subckt(&first, "rc").unwrap(),
        write_rc_subckt(&second, "rc").unwrap()
    );

    // The ports follow the conductors, under the node names of the
    // resistance writer: the ground node and both its aliases are mapped
    // away from ground, and every card runs between two ports or a port
    // and the reference.
    let text = write_rc_subckt(&first, "rc").unwrap();
    assert!(text.contains("\n.subckt rc n0 ngnd nNuLl\n"), "{text}");
    assert!(
        text.contains("*   0: \"0\" -> n0\n*   1: \"gnd\" -> ngnd\n*   2: \"NuLl\" -> nNuLl\n"),
        "{text}"
    );
    let subckt = parse_rc_subckt(&text);
    assert_eq!(subckt.ports, ["n0", "ngnd", "nNuLl"]);
    for (_, a, b, _) in subckt.resistors.iter().chain(&subckt.capacitors) {
        assert!(subckt.ports.contains(a), "{a}");
        assert!(b == "0" || subckt.ports.contains(b), "{b}");
    }
    assert_rc_round_trip("three sheets, named as ground", &first, "rc");

    // The cards follow the port order: the same admittance with its ports
    // permuted is written between the same ports, with the same values.
    let g = vec![
        vec![2e-5, -1e-6, -3e-6],
        vec![-1e-6, 3e-5, -4e-6],
        vec![-3e-6, -4e-6, 1e-5],
    ];
    let c = vec![
        vec![1e-15, -2e-16, -1e-17],
        vec![-2e-16, 2e-15, -3e-17],
        vec![-1e-17, -3e-17, 5e-16],
    ];
    let order = [2, 0, 1];
    let permuted = |m: &[Vec<f64>]| -> Vec<Vec<f64>> {
        order
            .iter()
            .map(|&i| order.iter().map(|&j| m[i][j]).collect())
            .collect()
    };
    let straight = admittance(&["a", "b", "c"], 1e9, &g, &c);
    let permuted = admittance(&["c", "a", "b"], 1e9, &permuted(&g), &permuted(&c));
    assert_rc_round_trip("permuted ports", &permuted, "rc");
    let straight = parse_rc_subckt(&write_rc_subckt(&straight, "rc").unwrap());
    let permuted = parse_rc_subckt(&write_rc_subckt(&permuted, "rc").unwrap());
    assert_eq!(straight.ports, ["a", "b", "c"]);
    assert_eq!(permuted.ports, ["c", "a", "b"]);
    // `a b c` in the order `c a b`: the pairs are `c a`, `c b`, `a b`,
    // which coupled `a c`, `b c`, `a b`, and the ports to ground follow.
    for ((from, to), (a, b)) in [
        ((1, 0), ("c", "a")),
        ((2, 1), ("c", "b")),
        ((0, 2), ("a", "b")),
        ((5, 3), ("c", "0")),
        ((3, 4), ("a", "0")),
        ((4, 5), ("b", "0")),
    ] {
        assert_eq!(
            (
                permuted.resistors[to].1.as_str(),
                permuted.resistors[to].2.as_str()
            ),
            (a, b)
        );
        for (permuted, straight) in [
            (&permuted.resistors, &straight.resistors),
            (&permuted.capacitors, &straight.capacitors),
        ] {
            if to < 3 {
                assert_eq!(permuted[to].3.to_bits(), straight[from].3.to_bits());
            } else {
                // A row sums its entries in port order, so another port
                // order rounds it apart by an ulp or two.
                assert!(
                    (permuted[to].3 / straight[from].3 - 1.0).abs() <= 1e-14,
                    "{} against {}",
                    permuted[to].3,
                    straight[from].3
                );
            }
        }
    }

    // A port name cannot add a line to the deck.
    let name = "a\n.subckt evil x y\nC9 x y 1\n*";
    let y = admittance(&[name, "b"], 1e9, &unit2(), &unit2());
    let text = write_rc_subckt(&y, "rc").unwrap();
    assert!(
        text.contains(
            "*   0: \"a\\n.subckt evil x y\\nC9 x y 1\\n*\" -> a__subckt_evil_x_y_C9_x_y_1__\n"
        ),
        "{text}"
    );
    let subckt = parse_rc_subckt(&text);
    assert_eq!(subckt.name, "rc");
    assert_eq!(subckt.ports, ["a__subckt_evil_x_y_C9_x_y_1__", "b"]);
    assert_eq!((subckt.resistors.len(), subckt.capacitors.len()), (3, 3));
}

#[test]
fn spice_rc_subckt_header_documents_the_model() {
    // The header records the model, the extraction frequency and the units
    // of the cards, then the port mapping; the cards follow in their order.
    let g = vec![vec![2e-5, -1e-6], vec![-1e-6, 3e-5]];
    let c = vec![vec![1e-15, -2e-16], vec![-2e-16, 2e-15]];
    let y = admittance(&["1v8", "a b"], 1e9, &g, &c);
    let expected = format!(
        concat!(
            "* pex ",
            env!("CARGO_PKG_VERSION"),
            ": extracted narrowband RC network\n",
            "* model: Y = G + j*2*pi*f*C, exact at the extraction frequency f alone\n",
            "* extraction frequency: 1000000000 Hz\n",
            "* conductance G in siemens as resistors of 1/g ohm, capacitance C in farads as capacitors\n",
            "* branches: between two ports the negative of the matrix entry, to ground the row sum\n",
            "* port: \"name\" -> SPICE node\n",
            "*   0: \"1v8\" -> n1v8\n",
            "*   1: \"a b\" -> a_b\n",
            ".subckt rc n1v8 a_b\n",
            "R1 n1v8 a_b {}\n",
            "R2 n1v8 0 {}\n",
            "R3 a_b 0 {}\n",
            "C1 n1v8 a_b 2e-16\n",
            "C2 n1v8 0 8.000000000000001e-16\n",
            "C3 a_b 0 1.8e-15\n",
            ".ends rc\n"
        ),
        1.0 / 1e-6,
        1.0 / 1.9e-5,
        1.0 / 2.9e-5
    );
    assert_eq!(write_rc_subckt(&y, "rc").unwrap(), expected);

    // Without a frequency the network is the lossless Maxwell matrix, the
    // same at every frequency, and there are no resistor cards.
    let maxwell = Maxwell::from_matrix(vec!["1v8".to_owned(), "a b".to_owned()], c);
    let expected = concat!(
        "* pex ",
        env!("CARGO_PKG_VERSION"),
        ": extracted Maxwell capacitance network\n",
        "* model: q = C v, lossless, the same at every frequency\n",
        "* capacitance C in farads as capacitors\n",
        "* branches: between two ports the negative of the matrix entry, to ground the row sum\n",
        "* port: \"name\" -> SPICE node\n",
        "*   0: \"1v8\" -> n1v8\n",
        "*   1: \"a b\" -> a_b\n",
        ".subckt rc n1v8 a_b\n",
        "C1 n1v8 a_b 2e-16\n",
        "C2 n1v8 0 8.000000000000001e-16\n",
        "C3 a_b 0 1.8e-15\n",
        ".ends rc\n"
    )
    .to_string();
    assert_eq!(write_rc_subckt(&maxwell, "rc").unwrap(), expected);
}

/// The current ngspice's AC analysis at `frequency_hz` gives as entering
/// each port of the written subcircuit `text` when port `driven` is at 1 V
/// and every other port at 0 V. Each port is driven through its own source
/// to ground from a node of its own, so a port may carry a name that
/// ngspice reads as ground; ngspice reports the current through a source
/// from its positive to its negative node, so the current entering the
/// port is its negative.
fn ngspice_ac_currents(text: &str, driven: usize, frequency_hz: f64) -> Vec<Phasor> {
    let subckt = parse_rc_subckt(text);
    let ports = &subckt.ports;
    let outer: Vec<String> = (0..ports.len()).map(|s| format!("drive{s}")).collect();
    let sources: Vec<String> = (0..ports.len()).map(|s| format!("vdrive{s}")).collect();
    let vectors: Vec<String> = sources.iter().map(|s| format!("i({s})")).collect();
    let raw = ngspice_raw(|raw| {
        let mut deck = text.to_string();
        writeln!(deck, "x1 {} {}", outer.join(" "), subckt.name).unwrap();
        for (s, source) in sources.iter().enumerate() {
            writeln!(
                deck,
                "{source} {} 0 DC 0 AC {} 0",
                outer[s],
                u8::from(s == driven)
            )
            .unwrap();
        }
        // A linear sweep whose ends coincide is one point, at the
        // extraction frequency; `run` executes the analysis of the card, as
        // the control command `ac` reads the card again and finds it spent.
        write!(
            deck,
            ".ac lin 2 {frequency_hz} {frequency_hz}\n.control\nset filetype=ascii\nrun\nwrite \
             {} {}\n.endc\n.end\n",
            raw.display(),
            vectors.join(" ")
        )
        .unwrap();
        deck
    });
    assert!(raw.contains("Flags: complex\n"), "{raw}");
    let Raw { names, points } = parse_raw(&raw);
    // The frequency and the current of every source.
    assert_eq!(names.len(), ports.len() + 1, "{raw}");
    assert_eq!(points.len(), 1, "{raw}");
    let point = &points[0];
    let frequency = point[0];
    assert!(
        (frequency[0] - frequency_hz).abs() <= 1e-12 * frequency_hz && frequency[1] == 0.0,
        "{frequency:?} Hz against {frequency_hz}"
    );
    (0..ports.len())
        .map(|p| [-point[1 + p][0], -point[1 + p][1]])
        .collect()
}

#[test]
fn ngspice_ac_port_currents_match_the_admittance_columns() {
    // ngspice holds one port of the written subcircuit at 1 V and the
    // others at 0 V in an AC analysis at the extraction frequency: the
    // complex current entering each port is its entry of that column of
    // the extracted admittance `Y = G + j*2*pi*f*C_eff`, within `NGSPICE_RTOL`
    // of the largest magnitude of the column. A lossless capacitor network
    // over a grounded and over an open backside, and lossy networks over
    // the grounded substrate. Skipped without ngspice on `PATH`.
    if !ngspice_on_path() {
        eprintln!("skipped: ngspice is not on PATH");
        return;
    }
    let relaxation = SIGMA_10_OHM_CM / (SILICON * EPSILON_0) / (2.0 * PI);
    let fixtures = [
        (
            "lossless three ports over ground, 1 GHz",
            three_ports(),
            three_port_stack(0.0),
            Backside::Ground,
            1e9,
        ),
        (
            "lossless three ports, open backside, 1 GHz",
            three_ports(),
            three_port_stack(0.0),
            Backside::Open { epsilon_r: 1.0 },
            1e9,
        ),
        (
            "lossy three sheets over ground, at relaxation",
            three_sheets(),
            three_port_stack(SIGMA_10_OHM_CM),
            Backside::Ground,
            relaxation,
        ),
        (
            "dielectric loss, three sheets over ground, 1 GHz",
            three_sheets(),
            {
                let mut stack = three_port_stack(0.0);
                for slab in &mut stack.dielectrics {
                    slab.loss_tangent = 0.05;
                }
                stack
            },
            Backside::Ground,
            1e9,
        ),
        (
            "lossy two sheets over ground, 1 GHz",
            two_sheets(),
            three_port_stack(SIGMA_10_OHM_CM),
            Backside::Ground,
            1e9,
        ),
    ];
    let mut worst = 0.0f64;
    for (label, panels, stack, backside, frequency_hz) in fixtures {
        let medium = StratifiedMedium::new(&stack, 1.0, backside).unwrap();
        let y = lossy_solve(&panels, &medium, frequency_hz);
        let text = write_rc_subckt(&y, "net").unwrap();
        let n = panels.conductors.len();
        for driven in 0..n {
            let currents = ngspice_ac_currents(&text, driven, frequency_hz);
            let column: Vec<Phasor> = (0..n).map(|s| y.admittance(s, driven)).collect();
            let scale = column.iter().fold(0.0f64, |m, y| m.max(y[0].hypot(y[1])));
            for s in 0..n {
                let difference =
                    (currents[s][0] - column[s][0]).hypot(currents[s][1] - column[s][1]);
                assert!(
                    difference <= NGSPICE_RTOL * scale,
                    "{label}, 1 V on port {driven} at {frequency_hz} Hz: port {s} draws {} + j {} \
                     A, the admittance column says {} + j {} A",
                    currents[s][0],
                    currents[s][1],
                    column[s][0],
                    column[s][1]
                );
                worst = worst.max(difference / scale);
            }
            eprintln!(
                "{label}, 1 V on port {driven}: port currents {:?} A against {:?} A",
                currents
                    .iter()
                    .map(|i| format!("{:.9e} + j {:.9e}", i[0], i[1]))
                    .collect::<Vec<_>>(),
                column
                    .iter()
                    .map(|y| format!("{:.9e} + j {:.9e}", y[0], y[1]))
                    .collect::<Vec<_>>()
            );
        }
    }
    eprintln!("largest relative difference of a port current: {worst:e}");
}
