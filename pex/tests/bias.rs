//! Acceptance tests for the etch bias: `pex::bias`, the shapes
//! `pex::capacitance::mesh` cuts as their layers etch them, and the sheet
//! `pex::resistance::extract_biased` solves.
//!
//! Every length is a micrometre, drawn in a database unit of 1 nm. The
//! reference of a biased shape is the same shape drawn at its final size
//! on a layer of zero bias, written out by hand: a biased geometry is to
//! mesh, solve and extract exactly as that one does.

use pex::bias;
use pex::capacitance::{
    mesh, solve, Boundary, Error as MeshError, Geometry, Maxwell, Medium, MeshControl, PanelMesh,
    Shape, SolveControl, SurfaceConvention,
};
use pex::rc;
use pex::resistance::{
    extract, extract_biased, Conductor, Error, Extraction, MeshControl as SheetMesh, Point,
    Terminal,
};
use pex::stackup::Stackup;
use pex::verify;

const DBU_UM: f64 = 0.001;

const R_SQ: f64 = 0.03;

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

[[vias]]
lower = "M1"
upper = "M2"
resistance_per_cut_ohm = 5.0
cut_width_um = 0.2
"#;

/// The test stackup with M1 etched by `bias_um` micrometres.
fn stackup(bias_um: f64) -> Stackup {
    let mut stackup = Stackup::from_toml(STACKUP).unwrap();
    stackup.conductors[0].etch_bias_um = bias_um;
    stackup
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

fn shape(conductor: &str, layer: &str, outline: Vec<Point>, holes: Vec<Vec<Point>>) -> Shape {
    Shape {
        layer: layer.to_owned(),
        conductor: conductor.to_owned(),
        outline,
        holes,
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

/// Panels of at most `max_edge_um`, the cells by the conductor edges
/// graded `grading` times.
fn panels(max_edge_um: f64, grading: u32) -> MeshControl {
    MeshControl {
        max_edge_um,
        edge_grading: grading,
    }
}

const OPEN: Medium = Medium {
    epsilon_r: 3.9,
    boundary: Boundary::Open,
};

fn maxwell(panels: &PanelMesh) -> Maxwell {
    solve(panels, &OPEN, &SolveControl::default()).unwrap()
}

/// An L of arms 6 by 2 and 2 by 6 µm with a slot 2 by 1 µm in its bar.
fn ell(conductor: &str) -> Shape {
    let outline = vec![
        Point::new(0, 0),
        Point::new(6000, 0),
        Point::new(6000, 2000),
        Point::new(2000, 2000),
        Point::new(2000, 6000),
        Point::new(0, 6000),
    ];
    shape(conductor, "M1", outline, vec![rect(3.0, 0.5, 5.0, 1.5)])
}

/// The L grown by 0.1 µm: every edge 0.1 µm further from the metal, the
/// slot 0.2 µm narrower each way, the concave corner 0.1 µm into the bay.
fn ell_grown(conductor: &str) -> Shape {
    shape(
        conductor,
        "M1",
        vec![
            Point::new(-100, -100),
            Point::new(6100, -100),
            Point::new(6100, 2100),
            Point::new(2100, 2100),
            Point::new(2100, 6100),
            Point::new(-100, 6100),
        ],
        vec![rect(3.1, 0.6, 4.9, 1.4)],
    )
}

/// The L shrunk by 0.1 µm: every edge 0.1 µm into the metal, the slot
/// 0.2 µm wider each way, the concave corner 0.1 µm into the metal.
fn ell_shrunk(conductor: &str) -> Shape {
    shape(
        conductor,
        "M1",
        vec![
            Point::new(100, 100),
            Point::new(5900, 100),
            Point::new(5900, 1900),
            Point::new(1900, 1900),
            Point::new(1900, 5900),
            Point::new(100, 5900),
        ],
        vec![rect(2.9, 0.4, 5.1, 1.6)],
    )
}

/// The L of `conductor` on M1 over a 4 by 2 µm sheet of `other` on M2.
fn pair(other: &str, plate: Shape) -> Vec<Shape> {
    vec![
        shape(other, "M2", rect(1.0, 3.0, 5.0, 5.0), Vec::new()),
        plate,
    ]
}

const CONVENTIONS: [SurfaceConvention; 2] = [
    SurfaceConvention::ThinSheet,
    SurfaceConvention::FiniteThickness,
];

#[test]
fn a_biased_shape_meshes_and_solves_as_the_same_shape_drawn_at_its_final_size() {
    for surface in CONVENTIONS {
        let biased = pair("b", ell("a"));
        let grown = pair("b", ell_grown("a"));
        let shrunk = pair("b", ell_shrunk("a"));
        for (bias, to_size) in [(0.1, &grown), (-0.1, &shrunk)] {
            let etched = mesh(
                &layout(&stackup(bias), surface, biased.clone()),
                &panels(1.0, 2),
            );
            let drawn = mesh(
                &layout(&stackup(0.0), surface, to_size.clone()),
                &panels(1.0, 2),
            );
            let (etched, drawn) = (etched.unwrap(), drawn.unwrap());
            assert_eq!(etched, drawn, "the panels differ, bias {bias}");
            assert_eq!(
                maxwell(&etched).matrix,
                maxwell(&drawn).matrix,
                "bias {bias}"
            );
            let c = maxwell(&etched).matrix;
            verify::capacitance(&c, 1e-12 * c[0][0]).unwrap();
        }
    }
}

#[test]
fn the_capacitance_checks_fail_if_the_bias_is_ignored_or_reversed() {
    let surface = SurfaceConvention::FiniteThickness;
    let control = panels(1.0, 2);
    let etched = maxwell(
        &mesh(
            &layout(&stackup(0.1), surface, pair("b", ell("a"))),
            &control,
        )
        .unwrap(),
    )
    .matrix;
    // The bias ignored: the shape as drawn, at zero bias.
    let ignored = maxwell(
        &mesh(
            &layout(&stackup(0.0), surface, pair("b", ell("a"))),
            &control,
        )
        .unwrap(),
    )
    .matrix;
    // The bias reversed: the shape shrunk by 0.1 µm.
    let reversed = maxwell(
        &mesh(
            &layout(&stackup(-0.1), surface, pair("b", ell("a"))),
            &control,
        )
        .unwrap(),
    )
    .matrix;
    assert_ne!(etched, ignored);
    assert_ne!(etched, reversed);
    assert!(etched[0][0] > ignored[0][0] && ignored[0][0] > reversed[0][0]);
}

/// A 40 by 10 µm strap with two 20 by 1 µm slots at y in [3, 4] and
/// [6, 7], from x = 10 to x = 30.
fn slotted_strap(conductor: &str) -> Shape {
    shape(
        conductor,
        "M1",
        rect(0.0, 0.0, 40.0, 10.0),
        vec![rect(10.0, 3.0, 30.0, 4.0), rect(10.0, 6.0, 30.0, 7.0)],
    )
}

#[test]
fn a_positive_bias_narrows_a_slot_by_twice_the_bias() {
    let strap = slotted_strap("a");
    let moved = bias::apply(&strap.outline, &strap.holes, 0.1, DBU_UM).unwrap();
    assert_eq!(moved.outline, rect(-0.1, -0.1, 40.1, 10.1));
    // Each wall of each slot is 0.1 µm further in: 1 µm wide drawn,
    // 0.8 µm as etched.
    assert_eq!(
        moved.holes,
        vec![rect(10.1, 3.1, 29.9, 3.9), rect(10.1, 6.1, 29.9, 6.9)]
    );
    let shrunk = bias::apply(&strap.outline, &strap.holes, -0.1, DBU_UM).unwrap();
    assert_eq!(
        shrunk.holes,
        vec![rect(9.9, 2.9, 30.1, 4.1), rect(9.9, 5.9, 30.1, 7.1)]
    );
    // The mesh of the etched strap is that of the strap drawn with its
    // slots 0.8 µm wide, and a negative bias is refused: 1 µm drawn is
    // twice 0.5, so by 0.5 the slots close.
    let etched = mesh(
        &layout(
            &stackup(0.1),
            SurfaceConvention::ThinSheet,
            vec![strap.clone()],
        ),
        &panels(0.5, 1),
    )
    .unwrap();
    let drawn = mesh(
        &layout(
            &stackup(0.0),
            SurfaceConvention::ThinSheet,
            vec![shape(
                "a",
                "M1",
                rect(-0.1, -0.1, 40.1, 10.1),
                vec![rect(10.1, 3.1, 29.9, 3.9), rect(10.1, 6.1, 29.9, 6.9)],
            )],
        ),
        &panels(0.5, 1),
    )
    .unwrap();
    assert_eq!(etched, drawn);
}

#[test]
fn zero_bias_leaves_oblique_shapes_as_they_are() {
    let oblique = shape(
        "a",
        "M1",
        vec![Point::new(0, 0), Point::new(3000, 0), Point::new(0, 4000)],
        Vec::new(),
    );
    for bias in [0.0, -0.0] {
        let etched = mesh(
            &layout(
                &stackup(bias),
                SurfaceConvention::ThinSheet,
                vec![oblique.clone()],
            ),
            &panels(1.0, 0),
        );
        let drawn = mesh(
            &layout(
                &stackup(0.0),
                SurfaceConvention::ThinSheet,
                vec![oblique.clone()],
            ),
            &panels(1.0, 0),
        );
        assert_eq!(etched.unwrap(), drawn.unwrap());
    }
}

fn etch_error(bias: f64, shapes: Vec<Shape>) -> MeshError {
    mesh(
        &layout(&stackup(bias), SurfaceConvention::ThinSheet, shapes),
        &panels(1.0, 0),
    )
    .unwrap_err()
}

#[test]
fn a_bias_that_cannot_be_applied_names_the_shape() {
    // A corner sharper than 30 degrees is refused under a nonzero bias,
    // and named: the tip of a wedge at (9000, 0).
    let wedge = shape(
        "a",
        "M1",
        vec![
            Point::new(5000, 0),
            Point::new(9000, 0),
            Point::new(5000, 600),
        ],
        Vec::new(),
    );
    assert_eq!(
        etch_error(
            0.1,
            vec![rect_shape("a", 0.0, 0.0, 2.0, 2.0), wedge.clone()]
        ),
        MeshError::EtchBias {
            shape: 1,
            source: bias::Error::SharpCorner {
                hole: None,
                vertex: 1
            }
        }
    );
    // A bias that is not a whole number of database units.
    assert_eq!(
        etch_error(0.0005, vec![rect_shape("a", 0.0, 0.0, 2.0, 2.0)]),
        MeshError::EtchBias {
            shape: 0,
            source: bias::Error::FractionalBias {
                etch_bias_um: 0.0005,
                dbu_um: DBU_UM
            }
        }
    );
    // A stackup built field by field may carry a bias that is not finite.
    assert!(matches!(
        etch_error(f64::NAN, vec![rect_shape("a", 0.0, 0.0, 2.0, 2.0)]),
        MeshError::EtchBias {
            shape: 0,
            source: bias::Error::NonFiniteBias(_)
        }
    ));
    // The shape removed: a bar 0.2 µm wide under a bias of 0.1 µm.
    assert_eq!(
        etch_error(-0.1, vec![rect_shape("a", 0.0, 0.0, 4.0, 0.2)]),
        MeshError::EtchBias {
            shape: 0,
            source: bias::Error::Vanished
        }
    );
    // The shape split: two 2 by 2 µm pads on a neck 0.2 µm tall, under a
    // bias of 0.1 µm.
    let necked = shape(
        "a",
        "M1",
        vec![
            Point::new(0, 0),
            Point::new(4000, 0),
            Point::new(4000, 2000),
            Point::new(2600, 2000),
            Point::new(2600, 200),
            Point::new(1400, 200),
            Point::new(1400, 2000),
            Point::new(0, 2000),
        ],
        Vec::new(),
    );
    assert_eq!(
        etch_error(-0.1, vec![necked]),
        MeshError::EtchBias {
            shape: 0,
            source: bias::Error::Split
        }
    );
    // The hole closed: a slot 0.2 µm wide under a bias of 0.1 µm, in
    // the second of two shapes.
    let slotted = shape(
        "b",
        "M1",
        rect(0.0, 0.0, 4.0, 4.0),
        vec![rect(1.0, 1.9, 3.0, 2.1)],
    );
    assert_eq!(
        etch_error(0.1, vec![rect_shape("a", 10.0, 0.0, 12.0, 2.0), slotted]),
        MeshError::EtchBias {
            shape: 1,
            source: bias::Error::ClosedHole { hole: 0 }
        }
    );
    // The hole let through to the outline: a rim of 0.2 µm under a bias
    // of 0.1 µm.
    let rimmed = shape(
        "a",
        "M1",
        rect(0.0, 0.0, 4.0, 4.0),
        vec![rect(0.2, 0.2, 3.8, 3.8)],
    );
    assert_eq!(
        etch_error(-0.1, vec![rimmed]),
        MeshError::EtchBias {
            shape: 0,
            source: bias::Error::HoleTouchesBoundary { hole: 0 }
        }
    );
    // The message names the shape.
    assert_eq!(
        etch_error(-0.1, vec![rect_shape("a", 0.0, 0.0, 4.0, 0.2)]).to_string(),
        "etch bias of shape 0 cannot be applied: the etch bias leaves the shape no area"
    );
}

fn rect_shape(conductor: &str, x0: f64, y0: f64, x1: f64, y1: f64) -> Shape {
    shape(conductor, "M1", rect(x0, y0, x1, y1), Vec::new())
}

#[test]
fn two_conductors_a_bias_brings_together_are_refused() {
    // Two 2 µm squares 0.2 µm apart: grown by 0.1 µm each they touch, and
    // by 0.11 µm they overlap.
    for bias in [0.1, 0.11] {
        let apart = vec![
            rect_shape("a", 0.0, 0.0, 2.0, 2.0),
            rect_shape("b", 2.2, 0.0, 4.2, 2.0),
        ];
        assert_eq!(
            etch_error(bias, apart),
            MeshError::IncompatibleOverlap {
                first: 0,
                second: 1
            }
        );
        let one = vec![
            rect_shape("a", 0.0, 0.0, 2.0, 2.0),
            rect_shape("a", 2.2, 0.0, 4.2, 2.0),
        ];
        assert_eq!(
            etch_error(bias, one),
            MeshError::CoincidentConductor {
                first: 0,
                second: 1
            }
        );
        // On layers apart in height they meet freely.
        let stacked = vec![
            rect_shape("a", 0.0, 0.0, 2.0, 2.0),
            shape("b", "M2", rect(0.5, 0.5, 2.5, 2.5), Vec::new()),
        ];
        assert!(mesh(
            &layout(&stackup(bias), SurfaceConvention::ThinSheet, stacked),
            &panels(1.0, 0),
        )
        .is_ok());
    }
    // Short of meeting they are two conductors as drawn.
    assert!(mesh(
        &layout(
            &stackup(0.09),
            SurfaceConvention::ThinSheet,
            vec![
                rect_shape("a", 0.0, 0.0, 2.0, 2.0),
                rect_shape("b", 2.2, 0.0, 4.2, 2.0),
            ],
        ),
        &panels(1.0, 0),
    )
    .is_ok());
}

#[test]
fn shapes_that_meet_as_drawn_are_refused_whatever_the_bias_does() {
    // Two squares of different conductors sharing an edge as drawn. A
    // negative bias would pull them 0.2 µm apart, and does not make the
    // drawing one the mesh takes.
    let touching = vec![
        rect_shape("a", 0.0, 0.0, 2.0, 2.0),
        rect_shape("b", 2.0, 0.0, 4.0, 2.0),
    ];
    assert_eq!(
        etch_error(-0.1, touching),
        MeshError::IncompatibleOverlap {
            first: 0,
            second: 1
        }
    );
    let one = vec![
        rect_shape("a", 0.0, 0.0, 2.0, 2.0),
        rect_shape("a", 2.0, 0.0, 4.0, 2.0),
    ];
    assert_eq!(
        etch_error(-0.1, one),
        MeshError::CoincidentConductor {
            first: 0,
            second: 1
        }
    );
    // A drawing that meets is refused before a later shape's bias is
    // looked at.
    let later = vec![
        rect_shape("a", 0.0, 0.0, 2.0, 2.0),
        rect_shape("b", 2.0, 0.0, 4.0, 2.0),
        shape(
            "c",
            "M1",
            vec![
                Point::new(0, 5000),
                Point::new(3000, 5000),
                Point::new(0, 9000),
            ],
            Vec::new(),
        ),
    ];
    assert_eq!(
        etch_error(-0.1, later),
        MeshError::IncompatibleOverlap {
            first: 0,
            second: 1
        }
    );
}

/// A strip between vertical ends, its walls of direction `(run, rise)`
/// from the origin and `parallel` above them in `y`, run `length` along
/// `x`: the strip between the lines of slope `rise / run` through the
/// origin and through `(0, parallel)`.
fn sloped_strip(run: i64, rise: i64, parallel: i64, length: i64) -> Vec<Point> {
    let steps = length / run;
    vec![
        Point::new(0, 0),
        Point::new(length, steps * rise),
        Point::new(length, steps * rise + parallel),
        Point::new(0, parallel),
    ]
}

/// A strip at 45 degrees grown by 0.1 µm: its ends 100 out, each wall
/// `100 / sqrt(2)`, 71 units on each axis, the corners where the moved
/// edges cross.
fn strip_grown() -> Vec<Point> {
    vec![
        Point::new(-100, -242),
        Point::new(30100, 29958),
        Point::new(30100, 50242),
        Point::new(-100, 20042),
    ]
}

/// The strip at 45 degrees shrunk by 0.1 µm.
fn strip_shrunk() -> Vec<Point> {
    vec![
        Point::new(100, 242),
        Point::new(29900, 30042),
        Point::new(29900, 49758),
        Point::new(100, 19958),
    ]
}

#[test]
fn a_sloped_shape_meshes_and_solves_as_the_same_shape_drawn_at_its_etched_size() {
    // A strip at 45 degrees is of edges parallel to an axis or at 45
    // degrees, so its biased shape is its moved edges exactly, and is
    // that of the strip written out by hand at its etched size.
    let drawn = sloped_strip(1, 1, 20000, 30000);
    assert_eq!(
        bias::apply(&drawn, &[], 0.1, DBU_UM).unwrap().outline,
        strip_grown()
    );
    assert_eq!(
        bias::apply(&drawn, &[], -0.1, DBU_UM).unwrap().outline,
        strip_shrunk()
    );
    for surface in CONVENTIONS {
        for (bias_um, to_size) in [(0.1, strip_grown()), (-0.1, strip_shrunk())] {
            let etched = mesh(
                &layout(
                    &stackup(bias_um),
                    surface,
                    vec![shape("a", "M1", drawn.clone(), Vec::new())],
                ),
                &panels(1.0, 2),
            )
            .unwrap();
            let reference = mesh(
                &layout(
                    &stackup(0.0),
                    surface,
                    vec![shape("a", "M1", to_size.clone(), Vec::new())],
                ),
                &panels(1.0, 2),
            )
            .unwrap();
            assert_eq!(etched, reference, "the panels differ, bias {bias_um}");
            let (c, d) = (maxwell(&etched).matrix, maxwell(&reference).matrix);
            assert_eq!(c, d, "bias {bias_um}");
            verify::capacitance(&c, 1e-12 * c[0][0]).unwrap();
        }
    }
}

#[test]
fn a_sloped_strip_extracted_with_a_bias_is_the_strip_drawn_at_its_etched_size() {
    let mesh = SheetMesh::default();
    let solver = Default::default();
    // Contacts on the vertical ends of the strip at 45 degrees, each of
    // them the whole of its end: they follow the corners of the end.
    let ends = |a: (i64, i64), b: (i64, i64), c: (i64, i64), d: (i64, i64)| {
        vec![edge("a", a, b), edge("b", c, d)]
    };
    let drawn = conductor(
        sloped_strip(1, 1, 20000, 30000),
        Vec::new(),
        ends((0, 20000), (0, 0), (30000, 30000), (30000, 50000)),
    );
    for (bias_um, to_size, contacts) in [
        (
            0.1,
            strip_grown(),
            ends((-100, 20042), (-100, -242), (30100, 29958), (30100, 50242)),
        ),
        (
            -0.1,
            strip_shrunk(),
            ends((100, 19958), (100, 242), (29900, 30042), (29900, 49758)),
        ),
    ] {
        let biased = drawn.biased(bias_um, DBU_UM).unwrap();
        let etched = extract_biased(&drawn, bias_um, DBU_UM, &mesh, &solver).unwrap();
        let reference = conductor(to_size, Vec::new(), contacts);
        assert_eq!(biased, reference);
        let to_size = extract(&reference, &mesh, &solver).unwrap();
        assert_eq!(etched.conductance, to_size.conductance);
        assert_eq!(etched.effective_resistance, to_size.effective_resistance);
        check_resistance(&etched);
    }
    // More metal: less resistance than drawn, and more than shrunk.
    let r = |extraction: &Extraction| extraction.effective_resistance_at(0, 1);
    let (ignored, shrunk) = (
        extract(&drawn, &mesh, &solver).unwrap(),
        extract_biased(&drawn, -0.1, DBU_UM, &mesh, &solver).unwrap(),
    );
    let grown = extract_biased(&drawn, 0.1, DBU_UM, &mesh, &solver).unwrap();
    assert!(r(&grown) < r(&ignored) && r(&ignored) < r(&shrunk));

    // A strip with walls of slope 4 / 3, grown by 0.3 µm: its walls go
    // (240, -180) and (-240, 180) exactly, and each intersection with a
    // vertical end falls on the grid.
    let drawn = conductor(
        sloped_strip(3, 4, 4000, 12000),
        Vec::new(),
        ends((0, 4000), (0, 0), (12000, 16000), (12000, 20000)),
    );
    let etched_size = vec![
        Point::new(-300, -900),
        Point::new(12300, 15900),
        Point::new(12300, 20900),
        Point::new(-300, 4100),
    ];
    let contacts = ends((-300, 4100), (-300, -900), (12300, 15900), (12300, 20900));
    assert_eq!(
        drawn.biased(0.3, DBU_UM).unwrap(),
        conductor(etched_size.clone(), Vec::new(), contacts.clone())
    );
    let etched = extract_biased(&drawn, 0.3, DBU_UM, &mesh, &solver).unwrap();
    let reference = conductor(etched_size, Vec::new(), contacts);
    let to_size = extract(&reference, &mesh, &solver).unwrap();
    assert_eq!(etched.conductance, to_size.conductance);
    check_resistance(&etched);
    let (drawn_end, etched_end): (f64, f64) = (4000.0, 5000.0);
    let exact_end = drawn_end + 2.0 * 300.0 * 5.0 / 3.0;
    assert!((etched_end - exact_end).abs() <= 5.0f64.sqrt() * std::f64::consts::SQRT_2 / 2.0);
}

#[test]
fn a_partial_terminal_is_checked_against_its_own_etched_edge() {
    let mesh = SheetMesh::default();
    let solver = Default::default();
    let drawn = conductor(
        vec![
            Point::new(0, 0),
            Point::new(40, 0),
            Point::new(70, 40),
            Point::new(0, 40),
        ],
        Vec::new(),
        vec![
            edge("part", (10, 0), (20, 0)),
            edge("top", (70, 40), (0, 40)),
        ],
    );
    let etched = drawn.biased(0.002, DBU_UM).unwrap();
    assert_eq!(
        etched.outline[..2],
        [Point::new(-2, -2), Point::new(41, -2)]
    );
    assert_eq!(etched.terminals[0], edge("part", (10, -2), (20, -2)));
    check_resistance(&extract_biased(&drawn, 0.002, DBU_UM, &mesh, &solver).unwrap());

    // The far corner is on the etched vertical edge that follows the
    // contact's edge, while rounding takes it off the contact's own line.
    let drawn = conductor(
        vec![
            Point::new(0, 0),
            Point::new(30, 40),
            Point::new(30, 100),
            Point::new(0, 60),
        ],
        Vec::new(),
        vec![
            edge("part", (9, 12), (18, 24)),
            edge("side", (30, 40), (30, 100)),
        ],
    );
    let region = bias::apply(&drawn.outline, &[], 0.005, DBU_UM).unwrap();
    assert_eq!(
        region.outline[..2],
        [Point::new(-5, -15), Point::new(35, 38)]
    );
    let error = Error::EtchBias(bias::Error::EdgeOffGrid {
        hole: None,
        edge: 0,
    });
    assert_eq!(drawn.biased(0.005, DBU_UM).unwrap_err(), error);
    assert_eq!(
        extract_biased(&drawn, 0.005, DBU_UM, &mesh, &solver).unwrap_err(),
        error
    );
}

#[test]
fn a_terminal_on_a_sloped_edge_follows_the_edge() {
    let sheet = SheetMesh::default();
    let solver = Default::default();
    // The strip at 45 degrees, grown then shrunk by 0.1 µm: a contact over
    // a part of a wall moves with the wall, 71 units on each axis, and one
    // over the whole of a wall runs from corner to corner.
    let drawn = conductor(
        sloped_strip(1, 1, 20000, 30000),
        Vec::new(),
        vec![
            edge("part", (10000, 10000), (20000, 20000)),
            edge("whole", (30000, 50000), (0, 20000)),
            Terminal::rect("patch", Point::new(15000, 30000), Point::new(16000, 31000)),
        ],
    );
    let etched = drawn.biased(0.1, DBU_UM).unwrap();
    assert_eq!(etched.outline, strip_grown());
    assert_eq!(
        etched.terminals[0],
        edge("part", (10071, 9929), (20071, 19929))
    );
    assert_eq!(
        etched.terminals[1],
        edge("whole", (30100, 50242), (-100, 20042))
    );
    assert_eq!(etched.terminals[2], drawn.terminals[2]);
    check_resistance(&extract(&etched, &sheet, &solver).unwrap());
    let etched = drawn.biased(-0.1, DBU_UM).unwrap();
    assert_eq!(etched.outline, strip_shrunk());
    assert_eq!(
        etched.terminals[0],
        edge("part", (9929, 10071), (19929, 20071))
    );
    assert_eq!(
        etched.terminals[1],
        edge("whole", (29900, 49758), (100, 19958))
    );
    check_resistance(&extract(&etched, &sheet, &solver).unwrap());
    // A wall of slope 4 / 3 grown by 0.3 µm goes (240, -180): a contact
    // on it follows, and the corners of the wall being on their database
    // points it extracts.
    let drawn = conductor(
        sloped_strip(3, 4, 4000, 12000),
        Vec::new(),
        vec![
            edge("part", (3000, 4000), (6000, 8000)),
            Terminal::rect("patch", Point::new(9000, 15000), Point::new(10000, 16000)),
        ],
    );
    let etched = drawn.biased(0.3, DBU_UM).unwrap();
    assert_eq!(
        etched.terminals[0],
        edge("part", (3240, 3820), (6240, 7820))
    );
    check_resistance(&extract(&etched, &sheet, &solver).unwrap());
    // Two nets the bias brings together: two strips at 45 degrees 0.2 µm
    // apart, grown by 0.1 µm each they meet.
    let strip = |conductor: &str, at: i64| {
        shape(
            conductor,
            "M1",
            vec![
                Point::new(0, at),
                Point::new(30000, 30000 + at),
                Point::new(30000, 50000 + at),
                Point::new(0, 20000 + at),
            ],
            Vec::new(),
        )
    };
    // Two strips at 45 degrees, the second 284 units above the first as
    // etched: grown by 0.1 µm each, their walls meet on one line, and they
    // are refused; a unit further apart they are two conductors.
    assert_eq!(
        etch_error(0.1, vec![strip("a", 0), strip("b", 20284)]),
        MeshError::IncompatibleOverlap {
            first: 0,
            second: 1
        }
    );
    assert_eq!(
        etch_error(0.1, vec![strip("a", 0), strip("a", 20284)]),
        MeshError::CoincidentConductor {
            first: 0,
            second: 1
        }
    );
    assert!(mesh(
        &layout(
            &stackup(0.1),
            SurfaceConvention::ThinSheet,
            vec![strip("a", 0), strip("b", 20285)],
        ),
        &panels(1.0, 0),
    )
    .is_ok());
}

fn edge(name: &str, start: (i64, i64), end: (i64, i64)) -> Terminal {
    Terminal::edge(name, Point::new(start.0, start.1), Point::new(end.0, end.1))
}

fn conductor(outline: Vec<Point>, holes: Vec<Vec<Point>>, terminals: Vec<Terminal>) -> Conductor {
    Conductor {
        sheet_resistance: R_SQ,
        outline,
        holes,
        terminals,
    }
}

/// Full-width contacts on the ends `x0` and `x1` of a bar from `y0` to
/// `y1`.
fn end_contacts(x0: i64, y0: i64, x1: i64, y1: i64) -> Vec<Terminal> {
    vec![edge("a", (x0, y0), (x0, y1)), edge("b", (x1, y1), (x1, y0))]
}

/// A bar 100 by 5 µm with full-width contacts on its ends, as drawn.
fn bar() -> Conductor {
    conductor(
        rect(0.0, 0.0, 100.0, 5.0),
        Vec::new(),
        end_contacts(0, 0, 100_000, 5000),
    )
}

/// The same bar etched by `bias` µm, drawn at its final size.
fn etched_bar(bias: f64) -> Conductor {
    conductor(
        rect(-bias, -bias, 100.0 + bias, 5.0 + bias),
        Vec::new(),
        end_contacts(dbu(-bias), dbu(-bias), dbu(100.0 + bias), dbu(5.0 + bias)),
    )
}

#[test]
fn a_biased_bar_with_full_width_contacts_is_rsq_l_over_w() {
    let mesh = SheetMesh::default();
    let solver = Default::default();
    for bias in [0.1, -0.1, 0.001, -0.002] {
        let drawn = bar();
        let etched = extract_biased(&drawn, bias, DBU_UM, &mesh, &solver).unwrap();
        // The line is `W + 2 b` wide and its contacts `L + 2 b` apart.
        let expected = R_SQ * (100.0 + 2.0 * bias) / (5.0 + 2.0 * bias);
        let actual = etched.effective_resistance_at(0, 1);
        assert!(
            (actual - expected).abs() <= 1e-9 * expected,
            "bias {bias}: {actual} against {expected}"
        );
        // The etched bar is the bar drawn at its final size, contact for
        // contact, and extracts as it does.
        assert_eq!(drawn.biased(bias, DBU_UM).unwrap(), etched_bar(bias));
        let to_size = extract(&etched_bar(bias), &mesh, &solver).unwrap();
        assert_eq!(etched.conductance, to_size.conductance);
        assert_eq!(etched.sheet_resistance(), R_SQ);
        check_resistance(&etched);
    }
}

#[test]
fn the_resistance_checks_fail_if_the_bias_is_ignored_or_reversed() {
    let mesh = SheetMesh::default();
    let solver = Default::default();
    let etched = extract_biased(&bar(), 0.1, DBU_UM, &mesh, &solver).unwrap();
    let ignored = extract_biased(&bar(), 0.0, DBU_UM, &mesh, &solver).unwrap();
    let reversed = extract_biased(&bar(), -0.1, DBU_UM, &mesh, &solver).unwrap();
    let r = |e: &Extraction| e.effective_resistance_at(0, 1);
    assert_ne!(etched.conductance, ignored.conductance);
    assert_ne!(etched.conductance, reversed.conductance);
    assert!(r(&etched) < r(&ignored) && r(&ignored) < r(&reversed));
}

/// A square plate 10 by 10 µm with three kinds of terminal.
fn plate() -> Conductor {
    conductor(
        rect(0.0, 0.0, 10.0, 10.0),
        Vec::new(),
        vec![
            // From the middle of the bottom edge.
            edge("mid", (4000, 0), (6000, 0)),
            // From the corner at the origin up the left edge.
            edge("corner", (0, 0), (0, 2000)),
            // A patch of contact metal.
            Terminal::rect("patch", Point::new(8000, 8000), Point::new(9000, 9000)),
        ],
    )
}

#[test]
fn terminals_follow_their_edges() {
    // Grown by 0.1 µm: `mid` slides down with its edge and keeps its
    // length, `corner` follows the corner out and down and so grows by
    // 0.1 µm, and `patch` stays where it was drawn.
    assert_eq!(
        plate().biased(0.1, DBU_UM).unwrap(),
        conductor(
            rect(-0.1, -0.1, 10.1, 10.1),
            Vec::new(),
            vec![
                edge("mid", (4000, -100), (6000, -100)),
                edge("corner", (-100, -100), (-100, 2000)),
                Terminal::rect("patch", Point::new(8000, 8000), Point::new(9000, 9000)),
            ],
        )
    );
    // Shrunk by 0.1 µm the same way, inwards.
    assert_eq!(
        plate().biased(-0.1, DBU_UM).unwrap(),
        conductor(
            rect(0.1, 0.1, 9.9, 9.9),
            Vec::new(),
            vec![
                edge("mid", (4000, 100), (6000, 100)),
                edge("corner", (100, 100), (100, 2000)),
                Terminal::rect("patch", Point::new(8000, 8000), Point::new(9000, 9000)),
            ],
        )
    );
    // A terminal from a concave corner along an edge: the corner of the
    // L at (2, 2) moves into the bay under a positive bias, and the end
    // contact of its bar follows both of its corners.
    let ell = conductor(
        vec![
            Point::new(0, 0),
            Point::new(10000, 0),
            Point::new(10000, 2000),
            Point::new(2000, 2000),
            Point::new(2000, 10000),
            Point::new(0, 10000),
        ],
        Vec::new(),
        vec![
            edge("bay", (2000, 2000), (6000, 2000)),
            edge("end", (10000, 0), (10000, 2000)),
        ],
    );
    let etched = ell.biased(0.1, DBU_UM).unwrap();
    assert_eq!(etched.terminals[0], edge("bay", (2100, 2100), (6000, 2100)));
    assert_eq!(
        etched.terminals[1],
        edge("end", (10100, -100), (10100, 2100))
    );
    assert!(extract(&etched, &SheetMesh::default(), &Default::default()).is_ok());
}

#[test]
fn bias_leaves_a_terminal_outside_the_coordinate_range_in_place() {
    let mut drawn = plate();
    drawn.terminals = vec![edge("outside", (i64::MIN, 0), (i64::MIN, 1000))];
    assert_eq!(
        drawn.biased(0.1, DBU_UM).unwrap().terminals,
        drawn.terminals
    );
}

#[test]
fn a_terminal_left_off_the_boundary_or_of_no_length_is_refused() {
    let mesh = SheetMesh::default();
    let solver = Default::default();
    // A contact of 1 µm from the corner of the plate along an edge the
    // bias takes 2 µm in: the corner end follows the corner and the
    // other stays with its edge, which leaves it off the boundary.
    let drawn = conductor(
        rect(0.0, 0.0, 10.0, 10.0),
        Vec::new(),
        vec![
            edge("a", (0, 0), (1000, 0)),
            Terminal::rect("b", Point::new(5000, 5000), Point::new(6000, 6000)),
        ],
    );
    let etched = drawn.biased(-2.0, DBU_UM).unwrap();
    assert_eq!(
        extract(&etched, &mesh, &solver).unwrap_err(),
        Error::TerminalOffBoundary(0)
    );
    // By exactly 1 µm the contact is of no length.
    let etched = drawn.biased(-1.0, DBU_UM).unwrap();
    assert_eq!(
        extract(&etched, &mesh, &solver).unwrap_err(),
        Error::DegenerateTerminal(0)
    );
    // A rectangle the etched metal no longer enters.
    let drawn = conductor(
        rect(0.0, 0.0, 10.0, 10.0),
        Vec::new(),
        vec![
            edge("a", (10000, 0), (10000, 10000)),
            Terminal::rect("patch", Point::new(0, 0), Point::new(500, 500)),
        ],
    );
    let etched = drawn.biased(-1.0, DBU_UM).unwrap();
    assert_eq!(
        extract(&etched, &mesh, &solver).unwrap_err(),
        Error::TerminalOutsideConductor(1)
    );
}

/// The strap of [`slotted_strap`] as a sheet with full-width end
/// contacts, drawn at its final size under a bias of `bias` µm.
fn strap_sheet(outline: Vec<Point>, holes: Vec<Vec<Point>>) -> Conductor {
    let contacts = end_contacts(outline[0].x, outline[0].y, outline[2].x, outline[2].y);
    conductor(outline, holes, contacts)
}

/// A 40 by 10 µm strap with two 20 by 1 µm slots, full-width contacts on
/// its ends.
fn strap() -> Conductor {
    let outline = rect(0.0, 0.0, 40.0, 10.0);
    strap_sheet(
        outline,
        vec![rect(10.0, 3.0, 30.0, 4.0), rect(10.0, 6.0, 30.0, 7.0)],
    )
}

#[test]
fn a_biased_slotted_strap_extracts_as_the_same_strap_drawn_at_its_final_size() {
    let mesh = SheetMesh {
        max_cell: 500.0,
        regions: Vec::new(),
    };
    let solver = Default::default();
    let etched = extract_biased(&strap(), 0.1, DBU_UM, &mesh, &solver).unwrap();
    let to_size = extract(
        &strap_sheet(
            rect(-0.1, -0.1, 40.1, 10.1),
            vec![rect(10.1, 3.1, 29.9, 3.9), rect(10.1, 6.1, 29.9, 6.9)],
        ),
        &mesh,
        &solver,
    )
    .unwrap();
    assert_eq!(etched.conductance, to_size.conductance);
    assert_eq!(etched.effective_resistance, to_size.effective_resistance);
    assert_eq!(etched.terminals, to_size.terminals);
    // More metal, slots narrower: less resistance than drawn, and the
    // drawing less than the shrunk strap.
    let drawn = extract(&strap(), &mesh, &solver).unwrap();
    let shrunk = extract_biased(&strap(), -0.1, DBU_UM, &mesh, &solver).unwrap();
    let r = |e: &Extraction| e.effective_resistance_at(0, 1);
    assert!(r(&etched) < r(&drawn) && r(&drawn) < r(&shrunk));
    assert_ne!(etched.conductance, drawn.conductance);
    check_resistance(&etched);
}

/// The terminal matrix of `extraction` is reciprocal, passive and
/// conserves current.
fn check_resistance(extraction: &Extraction) {
    let n = extraction.terminal_count();
    let matrix = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| extraction.conductance_at(i, j))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    verify::conductance(&matrix, 1e-12 * matrix[0][0]).unwrap();
}

#[test]
fn the_resistance_path_refuses_what_the_bias_cannot_apply() {
    let mesh = SheetMesh::default();
    let solver = Default::default();
    // A corner sharper than 30 degrees under a nonzero bias, the tip of
    // a wedge; at zero bias the same conductor extracts.
    let wedge = conductor(
        vec![Point::new(0, 0), Point::new(4000, 0), Point::new(0, 600)],
        Vec::new(),
        vec![edge("a", (0, 0), (4000, 0)), edge("b", (0, 600), (0, 0))],
    );
    assert_eq!(
        extract_biased(&wedge, 0.1, DBU_UM, &mesh, &solver).unwrap_err(),
        Error::EtchBias(bias::Error::SharpCorner {
            hole: None,
            vertex: 1
        })
    );
    assert!(extract_biased(&wedge, 0.0, DBU_UM, &mesh, &solver).is_ok());
    // An edge terminal within a sloped edge whose biased corners fall off
    // the line the bias moves the edge to: the edge is named, not a
    // terminal off the boundary. Grown by 0.007 µm, the walls of slope
    // 4 / 3 go (6, -4), and their corners with the ends do not land on
    // the moved walls.
    let strip = conductor(
        vec![
            Point::new(0, 0),
            Point::new(12_000, 16_000),
            Point::new(12_000, 16_000 + 4000),
            Point::new(0, 4000),
        ],
        Vec::new(),
        vec![
            edge("a", (3000, 4000), (6000, 8000)),
            Terminal::rect("b", Point::new(11_500, 17_500), Point::new(12_000, 18_000)),
        ],
    );
    assert_eq!(
        strip.biased(0.007, DBU_UM).unwrap_err(),
        Error::EtchBias(bias::Error::EdgeOffGrid {
            hole: None,
            edge: 0
        })
    );
    assert_eq!(
        strip.biased(0.007, DBU_UM).unwrap_err().to_string(),
        "etched edge 0 of the outline is off the database grid, so a terminal within it cannot \
         follow it"
    );
    // A fractional bias, and a database unit that is not one.
    let drawn = bar();
    assert_eq!(
        extract_biased(&drawn, 0.0005, DBU_UM, &mesh, &solver).unwrap_err(),
        Error::EtchBias(bias::Error::FractionalBias {
            etch_bias_um: 0.0005,
            dbu_um: DBU_UM
        })
    );
    assert_eq!(
        extract_biased(&drawn, 0.1, 0.0, &mesh, &solver).unwrap_err(),
        Error::InvalidCoordinateScale(0.0)
    );
    assert!(matches!(
        extract_biased(&drawn, f64::NAN, DBU_UM, &mesh, &solver).unwrap_err(),
        Error::EtchBias(bias::Error::NonFiniteBias(_))
    ));
    // A bar 0.2 µm wide is removed by a bias of 0.1 µm.
    let thin = conductor(
        rect(0.0, 0.0, 4.0, 0.2),
        Vec::new(),
        vec![
            edge("a", (0, 0), (4000, 0)),
            edge("b", (4000, 200), (0, 200)),
        ],
    );
    assert_eq!(
        extract_biased(&thin, -0.1, DBU_UM, &mesh, &solver).unwrap_err(),
        Error::EtchBias(bias::Error::Vanished)
    );
    // A zero bias is the extraction of the conductor as it is.
    assert_eq!(
        extract_biased(&drawn, 0.0, DBU_UM, &mesh, &solver)
            .unwrap()
            .conductance,
        extract(&drawn, &mesh, &solver).unwrap().conductance
    );
}

#[test]
fn a_biased_wire_gives_the_same_distributed_rc_network_as_one_drawn_to_size() {
    // A 20 by 2 µm wire with full-width end contacts, a thin sheet.
    let wire = |x0: f64, y0: f64, x1: f64, y1: f64| {
        conductor(
            rect(x0, y0, x1, y1),
            Vec::new(),
            vec![
                edge("a", (dbu(x0), dbu(y0)), (dbu(x0), dbu(y1))),
                edge("b", (dbu(x1), dbu(y1)), (dbu(x1), dbu(y0))),
            ],
        )
    };
    let sheet = SheetMesh {
        max_cell: 500.0,
        regions: Vec::new(),
    };
    let etched_sheet = extract_biased(
        &wire(0.0, 0.0, 20.0, 2.0),
        0.1,
        DBU_UM,
        &sheet,
        &Default::default(),
    )
    .unwrap();
    let final_sheet = extract(&wire(-0.1, -0.1, 20.1, 2.1), &sheet, &Default::default()).unwrap();
    let drawn = shape("net", "M1", rect(0.0, 0.0, 20.0, 2.0), Vec::new());
    let to_size = shape("net", "M1", rect(-0.1, -0.1, 20.1, 2.1), Vec::new());
    let control = panels(0.5, 1);
    let etched_panels = mesh(
        &layout(&stackup(0.1), SurfaceConvention::ThinSheet, vec![drawn]),
        &control,
    )
    .unwrap();
    let final_panels = mesh(
        &layout(&stackup(0.0), SurfaceConvention::ThinSheet, vec![to_size]),
        &control,
    )
    .unwrap();
    let etched = rc::extract(
        &[rc::Net {
            conductor: "net",
            sheet: &etched_sheet,
        }],
        &etched_panels,
        &maxwell(&etched_panels),
        DBU_UM,
    )
    .unwrap();
    let to_size = rc::extract(
        &[rc::Net {
            conductor: "net",
            sheet: &final_sheet,
        }],
        &final_panels,
        &maxwell(&final_panels),
        DBU_UM,
    )
    .unwrap();
    assert_eq!(etched, to_size);
    // A sheet left as drawn does not go with panels that moved: their
    // charge lands on other cells, or the panels fall off it.
    let stale = extract(&wire(0.0, 0.0, 20.0, 2.0), &sheet, &Default::default()).unwrap();
    let stale = rc::extract(
        &[rc::Net {
            conductor: "net",
            sheet: &stale,
        }],
        &etched_panels,
        &maxwell(&etched_panels),
        DBU_UM,
    );
    assert_ne!(stale.as_ref().ok(), Some(&to_size));
}
