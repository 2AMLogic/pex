//! Geometry, refinement and validation fixtures for `pex::capacitance`.
//!
//! Every length in this file is a micrometre, drawn in a database unit of
//! 1 nm. The mesh hands back metres; a summed panel area is checked
//! against its analytic value within `AREA_RTOL` of that value.

use std::collections::BTreeSet;
use std::sync::OnceLock;

use pex::capacitance::{
    mesh, Error, Geometry, MeshControl, Panel, PanelMesh, Shape, Surface, SurfaceConvention,
};
use pex::resistance::Point;
use pex::stackup::Stackup;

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
        shapes,
    }
}

/// Every interval cut so that no panel is wider than `max_edge_um`.
fn cells(max_edge_um: f64) -> MeshControl {
    MeshControl { max_edge_um }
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
/// mesh: the shoelace formula on a horizontal face, the product of two
/// sides of a rectangular wall.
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
            (0..n)
                .map(|i| {
                    let a = panel.vertices[i];
                    let b = panel.vertices[(i + 1) % n];
                    a[0] * b[1] - b[0] * a[1]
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

/// Meshes one region at every refinement under both conventions and
/// checks every surface against the shoelace area and the perimeter times
/// the 0.3 µm thickness of M1, every panel being sound.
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
            let mesh = ok(
                &bare(stackup, surface, outline.to_vec(), holes.to_vec()),
                &cells(*max_edge),
            );
            let face = match surface {
                SurfaceConvention::ThinSheet => Surface::Midplane,
                SurfaceConvention::FiniteThickness => Surface::Top,
            };
            let face_area = area_of(&mesh.panels, face);
            let error = (face_area - footprint).abs() / footprint;
            assert!(
                error < AREA_RTOL,
                "{what}: {face_area:e} against {footprint:e}"
            );
            if face == Surface::Top {
                let bottom = area_of(&mesh.panels, Surface::Bottom);
                assert!(
                    (bottom - footprint).abs() <= AREA_RTOL * footprint,
                    "{what}"
                );
                let walls = m2(perimeter * 0.3);
                let wall_area = area_of(&mesh.panels, Surface::Sidewall);
                assert!(
                    (wall_area - walls).abs() <= AREA_RTOL * walls,
                    "{what}: walls {wall_area:e} against {walls:e}"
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
