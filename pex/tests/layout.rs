//! The layout model of `pex::layout`: drawn shapes merge into regions the
//! engines take, connectivity follows overlap, abutment and via cuts, and
//! every fault is a named error. `cargo test --test layout` runs them.

use pex::capacitance::{self, MeshControl, SurfaceConvention};
use pex::layout::{Cut, Direction, Error, Layout, Pin, PinKind, Shape};
use pex::resistance::{self, Conductor, Point, Solver};
use pex::stackup::{ConductorLayer, Stackup, ViaLayer};

fn conductor(name: &str, layer: u32, z: f64, sheet: f64, bias: f64) -> ConductorLayer {
    ConductorLayer {
        name: name.into(),
        gds_layer: layer,
        gds_datatype: 20,
        z_bottom_um: z,
        thickness_um: 0.2,
        sheet_resistance_ohm_per_sq: sheet,
        etch_bias_um: bias,
        tc1_per_k: None,
        tc2_per_k2: None,
    }
}

fn via(lower: &str, upper: &str, ohm: f64, width_um: f64) -> ViaLayer {
    ViaLayer {
        lower: lower.into(),
        upper: upper.into(),
        resistance_per_cut_ohm: ohm,
        cut_width_um: width_um,
        tc1_per_k: None,
        tc2_per_k2: None,
    }
}

/// `M1` at 0 µm, `M2` at 0.6 µm and `M3` at 1.2 µm, 0.1, 0.05 and 0.03
/// ohm per square, two via layers of 2 ohm and 0.2 µm a cut, every
/// conductor drawn with the etch bias `bias`.
fn stackup(bias: f64) -> Stackup {
    Stackup {
        dielectrics: vec![],
        conductors: vec![
            conductor("M1", 68, 0.0, 0.1, bias),
            conductor("M2", 69, 0.6, 0.05, bias),
            conductor("M3", 70, 1.2, 0.03, bias),
        ],
        vias: vec![via("M1", "M2", 2.0, 0.2), via("M2", "M3", 2.0, 0.2)],
        reference_temperature_c: None,
    }
}

fn rect(x0: i64, y0: i64, x1: i64, y1: i64) -> Vec<Point> {
    vec![
        Point::new(x0, y0),
        Point::new(x1, y0),
        Point::new(x1, y1),
        Point::new(x0, y1),
    ]
}

fn shape(layer: &str, net: Option<&str>, outline: Vec<Point>) -> Shape {
    Shape {
        layer: layer.into(),
        floating: false,
        net: net.map(str::to_owned),
        outline,
        holes: vec![],
    }
}

fn pin(name: &str, layer: &str, x0: i64, y0: i64, x1: i64, y1: i64) -> Pin {
    Pin {
        name: name.into(),
        kind: PinKind::Port,
        direction: Direction::Input,
        layer: layer.into(),
        min: Point::new(x0, y0),
        max: Point::new(x1, y1),
    }
}

fn instance_pin(name: &str, path: &[&str], x0: i64, y0: i64, x1: i64, y1: i64) -> Pin {
    Pin {
        kind: PinKind::Instance {
            path: path.iter().map(|level| (*level).to_string()).collect(),
        },
        direction: Direction::Output,
        layer: "M1".into(),
        ..pin(name, "M1", x0, y0, x1, y1)
    }
}

fn cut(via: usize, x: i64, y: i64) -> Cut {
    Cut {
        via,
        centre: Point::new(x, y),
    }
}

/// The nets in one line each, for a failing comparison to print.
fn show(nets: &pex::layout::Nets<'_>) -> String {
    nets.nets()
        .iter()
        .map(|net| {
            format!(
                "{} {:?} cuts {:?}",
                net.name,
                net.regions
                    .iter()
                    .map(|r| (
                        r.layer.as_str(),
                        r.region
                            .outline
                            .iter()
                            .map(|p| (p.x, p.y))
                            .collect::<Vec<_>>(),
                        r.region.holes.len(),
                        r.pins.iter().map(|p| p.name.as_str()).collect::<Vec<_>>()
                    ))
                    .collect::<Vec<_>>(),
                net.cuts
                    .iter()
                    .map(|c| (c.via, c.lower, c.upper))
                    .collect::<Vec<_>>()
            )
        })
        .collect::<Vec<_>>()
        .join("\n")
}

fn points(raw: &[(i64, i64)]) -> Vec<Point> {
    raw.iter().map(|&(x, y)| Point::new(x, y)).collect()
}

fn layout(shapes: Vec<Shape>, cuts: Vec<Cut>, pins: Vec<Pin>) -> Layout {
    Layout {
        dbu_um: 0.001,
        shapes,
        cuts,
        pins,
    }
}

/// The sheets and cuts of `net`, as [`resistance::extract_multilayer`]
/// takes them.
fn layers(sheets: &[(String, Conductor)]) -> Vec<(&str, &Conductor)> {
    sheets
        .iter()
        .map(|(name, conductor)| (name.as_str(), conductor))
        .collect()
}

#[test]
fn abutting_overlapping_and_contained_shapes_merge_into_outlines_with_holes() {
    let stack = stackup(0.0);
    // An L of two abutting rectangles, a T of a bar and a stem that
    // abuts it, a ring of four bars around a hole, and a rectangle inside
    // another, all on M1, each with two pins.
    let shapes = vec![
        shape("M1", None, rect(0, 400, 400, 1000)),
        shape("M1", None, rect(0, 0, 1000, 400)),
        shape("M1", None, rect(2400, 400, 2600, 1000)),
        shape("M1", None, rect(2000, 0, 3000, 400)),
        shape("M1", None, rect(4000, 0, 4400, 1000)),
        shape("M1", None, rect(4600, 0, 5000, 1000)),
        shape("M1", None, rect(4400, 0, 4600, 300)),
        shape("M1", None, rect(4400, 700, 4600, 1000)),
        shape("M1", None, rect(6200, 6300, 6800, 6700)),
        shape("M1", None, rect(6000, 6000, 7000, 7000)),
    ];
    let pins = vec![
        pin("l1", "M1", 50, 50, 150, 150),
        pin("l2", "M1", 50, 850, 150, 950),
        pin("t1", "M1", 2050, 50, 2150, 150),
        pin("t2", "M1", 2450, 900, 2550, 990),
        pin("r1", "M1", 4050, 50, 4150, 150),
        pin("r2", "M1", 4050, 850, 4150, 950),
        pin("c1", "M1", 6050, 6050, 6150, 6150),
        pin("c2", "M1", 6850, 6850, 6950, 6950),
    ];
    let nets = layout(shapes, vec![], pins).resolve(&stack).unwrap();
    assert_eq!(nets.nets().len(), 4);
    let outlines: Vec<&Vec<Point>> = nets
        .nets()
        .iter()
        .map(|net| &net.regions[0].region.outline)
        .collect();
    assert_eq!(
        outlines,
        vec![
            &points(&[
                (0, 0),
                (1000, 0),
                (1000, 400),
                (400, 400),
                (400, 1000),
                (0, 1000)
            ]),
            &points(&[
                (2000, 0),
                (3000, 0),
                (3000, 400),
                (2600, 400),
                (2600, 1000),
                (2400, 1000),
                (2400, 400),
                (2000, 400)
            ]),
            &points(&[(4000, 0), (5000, 0), (5000, 1000), (4000, 1000)]),
            &points(&[(6000, 6000), (7000, 6000), (7000, 7000), (6000, 7000)]),
        ]
    );
    let holes: Vec<&Vec<Vec<Point>>> = nets
        .nets()
        .iter()
        .map(|net| &net.regions[0].region.holes)
        .collect();
    assert!(holes[0].is_empty());
    assert!(holes[1].is_empty());
    // The hole of the ring, clockwise from its lowest vertex.
    assert_eq!(
        holes[2],
        &vec![points(&[
            (4400, 300),
            (4400, 700),
            (4600, 700),
            (4600, 300)
        ])]
    );
    // The rectangle inside another leaves no hole: it is buried.
    assert!(holes[3].is_empty());
    assert_eq!(
        nets.nets()
            .iter()
            .map(|net| net.name.as_str())
            .collect::<Vec<_>>(),
        ["net0", "net1", "net2", "net3"]
    );
    for net in nets.nets() {
        assert_eq!(net.regions.len(), 1);
        assert_eq!(net.regions[0].pins.len(), 2);
    }

    // The capacitance mesh takes every region.
    let geometry = nets.geometry(SurfaceConvention::FiniteThickness);
    let mesh = capacitance::mesh(
        &geometry,
        &MeshControl {
            max_edge_um: 0.5,
            edge_grading: 0,
        },
    )
    .unwrap();
    assert_eq!(mesh.conductors, ["net0", "net1", "net2", "net3"]);
    assert_eq!(mesh.panels.iter().map(|p| p.conductor).max(), Some(3));

    // And so does the resistance extraction, terminal by terminal.
    for (index, net) in nets.nets().iter().enumerate() {
        let sheets = nets.conductors(index, false).unwrap();
        let network = resistance::extract_multilayer(
            &layers(&sheets.layers),
            &sheets.cuts,
            nets.dbu_um(),
            &resistance::MeshControl::default(),
            &Solver::default(),
        )
        .unwrap();
        let expected: Vec<&str> = net.pins().map(|p| p.name.as_str()).collect();
        assert_eq!(network.terminals, expected);
        let r = network.effective_resistance_at(0, 1);
        assert!(r.is_finite() && r > 0.0, "{}: {r}", net.name);
    }
    // The L of legs 1000 by 400 at 0.1 ohm per square between patches
    // inset 150 from its ends: two legs of 250 to 450 and the corner's
    // 0.559 squares (Hall 1968, see `pex/src/resistance.rs`) put it
    // between 0.18 and 0.31 ohm.
    let sheets = nets.conductors(0, false).unwrap();
    let network = resistance::extract_multilayer(
        &layers(&sheets.layers),
        &sheets.cuts,
        nets.dbu_um(),
        &resistance::MeshControl::default(),
        &Solver::default(),
    )
    .unwrap();
    let r = network.effective_resistance_at(0, 1);
    assert!(0.18 < r && r < 0.31, "{r}");
}

#[test]
fn holes_are_ordered_by_the_x_then_y_of_their_lowest_vertices() {
    // The lower hole lies to the right of the higher one.
    let mut drawn = shape("M1", None, rect(0, 0, 1000, 1000));
    drawn.holes = vec![rect(600, 100, 700, 200), rect(200, 500, 300, 600)];
    let stack = stackup(0.0);
    let nets = layout(vec![drawn], vec![], vec![]).resolve(&stack).unwrap();
    assert_eq!(
        nets.nets()[0].regions[0].region.holes,
        vec![
            points(&[(200, 500), (200, 600), (300, 600), (300, 500)]),
            points(&[(600, 100), (600, 200), (700, 200), (700, 100)]),
        ]
    );
}

#[test]
fn holes_of_shapes_merge_and_orientation_does_not_matter() {
    let stack = stackup(0.0);
    // A square with a hole and a rectangle filling the lower half of the
    // hole, the square drawn clockwise and twice.
    let mut square = rect(0, 0, 1000, 1000);
    square.reverse();
    let with_hole = Shape {
        layer: "M1".into(),
        floating: false,
        net: None,
        outline: square.clone(),
        holes: vec![rect(200, 200, 800, 800)],
    };
    let nets = layout(
        vec![
            with_hole.clone(),
            shape("M1", None, rect(200, 200, 800, 500)),
            with_hole,
        ],
        vec![],
        vec![
            pin("a", "M1", 50, 50, 150, 150),
            pin("b", "M1", 850, 850, 950, 950),
        ],
    )
    .resolve(&stack)
    .unwrap();
    assert_eq!(nets.nets().len(), 1);
    let region = &nets.nets()[0].regions[0].region;
    assert_eq!(region.outline, rect(0, 0, 1000, 1000));
    assert_eq!(
        region.holes,
        vec![points(&[(200, 500), (200, 800), (800, 800), (800, 500)])]
    );
}

#[test]
fn large_crossing_rectangles_merge_exactly() {
    let stack = stackup(0.0);
    for k in [1_i64 << 33, 1_i64 << 39] {
        let shapes = vec![
            shape("M1", None, rect(-2 * k, -k, 2 * k, k)),
            shape("M1", None, rect(-k, -2 * k, k, 2 * k)),
        ];
        let nets = layout(shapes, vec![], vec![]).resolve(&stack).unwrap();
        let shapes = nets.shapes();
        assert_eq!(shapes.len(), 1);
        assert!(shapes[0].holes.is_empty());
        assert_eq!(
            shapes[0].outline,
            points(&[
                (-k, -2 * k),
                (k, -2 * k),
                (k, -k),
                (2 * k, -k),
                (2 * k, k),
                (k, k),
                (k, 2 * k),
                (-k, 2 * k),
                (-k, k),
                (-2 * k, k),
                (-2 * k, -k),
                (-k, -k),
            ])
        );
    }
}

#[test]
fn invalid_holes_are_reported_on_the_input_shape() {
    let stack = stackup(0.0);
    let inside = rect(2, 2, 8, 8);
    for (holes, hole) in [
        (vec![rect(20, 20, 30, 30)], 0),             // outside
        (vec![rect(0, 3, 4, 7)], 0),                 // touching the outline
        (vec![inside.clone(), rect(4, 4, 9, 9)], 1), // overlapping holes
        (vec![inside, rect(3, 3, 6, 6)], 1),         // nested holes
    ] {
        let mut invalid = shape("M1", None, rect(0, 0, 10, 10));
        invalid.holes = holes;
        // Another drawing over the whole region cannot repair an invalid input.
        let cover = shape("M1", None, rect(-10, -10, 40, 40));
        let error = layout(vec![cover, invalid], vec![], vec![])
            .resolve(&stack)
            .unwrap_err();
        assert_eq!(
            error,
            Error::InvalidRing {
                layer: "M1".into(),
                shape: 1,
                hole: Some(hole),
                source: resistance::RegionError::HoleTouchesBoundary { hole },
            }
        );
    }
    let mut invalid = shape("M2", None, rect(0, 0, 100, 100));
    invalid.holes = vec![
        rect(1, 1, 5, 5),
        points(&[(20, 20), (40, 40), (40, 20), (20, 40)]),
    ];
    let error = layout(vec![invalid], vec![], vec![])
        .resolve(&stack)
        .unwrap_err();
    assert!(matches!(
        error,
        Error::InvalidRing {
            shape: 0,
            hole: Some(1),
            source: resistance::RegionError::SelfIntersecting { .. },
            ..
        }
    ));
}

#[test]
fn sloped_edges_merge_where_they_cross_on_the_grid() {
    let stack = stackup(0.0);
    // Two diamonds of 45 degree edges overlapping: their edges cross at
    // (15, 5) and (15, 15), both database points.
    let a = points(&[(0, 10), (10, 0), (20, 10), (10, 20)]);
    let b = points(&[(10, 10), (20, 0), (30, 10), (20, 20)]);
    let nets = layout(
        vec![shape("M1", None, b), shape("M1", None, a)],
        vec![],
        vec![],
    )
    .resolve(&stack)
    .unwrap();
    assert_eq!(nets.nets().len(), 1);
    assert_eq!(
        nets.nets()[0].regions[0].region.outline,
        points(&[
            (10, 0),
            (15, 5),
            (20, 0),
            (30, 10),
            (20, 20),
            (15, 15),
            (10, 20),
            (0, 10)
        ])
    );
    assert!(nets.nets()[0].regions[0].region.holes.is_empty());
    // Twice the area, exactly 700: 200 and 200 less the 50 they share.
    let outline = &nets.nets()[0].regions[0].region.outline;
    let twice: i128 = outline
        .iter()
        .zip(outline.iter().cycle().skip(1))
        .map(|(p, q)| i128::from(p.x) * i128::from(q.y) - i128::from(q.x) * i128::from(p.y))
        .sum();
    assert_eq!(twice, 700);
}

#[test]
fn a_crossing_off_the_database_grid_is_refused() {
    let stack = stackup(0.0);
    // Edges of slope 1/2 and -1/2 cross at (5, 2.5).
    let a = points(&[(0, 0), (10, 5), (0, 10)]);
    let b = points(&[(0, 5), (10, 0), (10, 10)]);
    let error = layout(
        vec![shape("M1", None, b), shape("M1", None, a)],
        vec![],
        vec![],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(
        error,
        Error::OffGridCrossing {
            layer: "M1".into(),
            first: 0,
            second: 1
        }
    );
    assert!(
        error.to_string().contains("cross off the database grid"),
        "{error}"
    );
}

#[test]
fn a_pinch_point_is_a_named_error() {
    let stack = stackup(0.0);
    // Two squares that meet at a corner alone are two regions: not
    // connected, and refused whether they are named alike or not.
    let squares = vec![
        shape("M1", None, rect(0, 0, 10, 10)),
        shape("M1", None, rect(10, 10, 20, 20)),
    ];
    let error = layout(squares.clone(), vec![], vec![])
        .resolve(&stack)
        .unwrap_err();
    assert_eq!(
        error,
        Error::CornerContact {
            layer: "M1".into(),
            first: 0,
            second: 1,
            at: Point::new(10, 10)
        }
    );
    let named = vec![
        shape("M1", Some("n"), rect(0, 0, 10, 10)),
        shape("M1", Some("n"), rect(10, 10, 20, 20)),
    ];
    let error = layout(named, vec![], vec![]).resolve(&stack).unwrap_err();
    assert_eq!(
        error,
        Error::PinchPoint {
            layer: "M1".into(),
            at: Point::new(10, 10)
        }
    );

    // Joined through a third shape, the same two squares close a hole
    // that touches the outline at the corner: the boundary passes
    // (10, 10) twice, which no engine takes as one outline with holes.
    let bridge = points(&[
        (2, -2),
        (4, -2),
        (4, 20),
        (16, 20),
        (16, 12),
        (18, 12),
        (18, 22),
        (2, 22),
    ]);
    let joined = vec![
        shape("M1", None, rect(10, 10, 20, 20)),
        shape("M1", None, bridge),
        shape("M1", None, rect(0, 0, 10, 10)),
    ];
    let error = layout(joined, vec![], vec![]).resolve(&stack).unwrap_err();
    assert_eq!(
        error,
        Error::PinchPoint {
            layer: "M1".into(),
            at: Point::new(10, 10)
        }
    );
}

#[test]
fn a_via_joins_layers_and_layers_crossing_without_one_stay_apart() {
    let stack = stackup(0.0);
    let m1 = shape("M1", None, rect(0, 0, 1000, 200));
    let m2 = shape("M2", None, rect(400, -500, 600, 1500));
    let m3 = shape("M3", None, rect(400, -500, 600, 1500));
    let pins = vec![
        pin("a", "M1", 100, 50, 200, 150),
        pin("b", "M2", 450, 1300, 550, 1400),
        pin("c", "M3", 450, 1300, 550, 1400),
    ];

    // Three wires crossing in the drawing, on three layers: three nets.
    let nets = layout(
        vec![m3.clone(), m2.clone(), m1.clone()],
        vec![],
        pins.clone(),
    )
    .resolve(&stack)
    .unwrap();
    assert_eq!(
        nets.nets()
            .iter()
            .map(|net| net.name.as_str())
            .collect::<Vec<_>>(),
        ["net0", "net1", "net2"]
    );
    assert!(nets
        .nets()
        .iter()
        .all(|net| net.regions.len() == 1 && net.cuts.is_empty()));

    // A cut joins M1 and M2; M3, with no cut, stays apart.
    let nets = layout(vec![m3, m2, m1], vec![cut(0, 500, 100)], pins)
        .resolve(&stack)
        .unwrap();
    assert_eq!(nets.nets().len(), 2);
    let joined = &nets.nets()[0];
    assert_eq!(joined.name, "net0");
    assert_eq!(
        joined
            .regions
            .iter()
            .map(|r| r.layer.as_str())
            .collect::<Vec<_>>(),
        ["M1", "M2"]
    );
    assert_eq!(joined.cuts.len(), 1);
    assert_eq!(
        (
            joined.cuts[0].lower,
            joined.cuts[0].upper,
            joined.cuts[0].centre
        ),
        (0, 1, Point::new(500, 100))
    );
    assert_eq!(
        joined.pins().map(|p| p.name.as_str()).collect::<Vec<_>>(),
        ["a", "b"]
    );
    assert_eq!(
        nets.nets()[1]
            .pins()
            .map(|p| p.name.as_str())
            .collect::<Vec<_>>(),
        ["c"]
    );

    // The joined net extracts as one network through the cut: the two
    // sheets and the 2 ohm cut in series between `a` and `b`.
    let sheets = nets.conductors(0, false).unwrap();
    assert_eq!(sheets.layers.len(), 2);
    assert_eq!(sheets.cuts.len(), 1);
    let network = resistance::extract_multilayer(
        &layers(&sheets.layers),
        &sheets.cuts,
        nets.dbu_um(),
        &resistance::MeshControl::default(),
        &Solver::default(),
    )
    .unwrap();
    assert_eq!(network.terminals, ["a", "b"]);
    let r = network.effective_resistance_at(0, 1);
    // M1 from `a` to the cut: about 0.1 * 400 / 200 ohm; the cut, 2 ohm;
    // M2 from the cut to `b`: about 0.05 * 1250 / 200 ohm.
    let expected = 0.1 * 400.0 / 200.0 + 2.0 + 0.05 * 1250.0 / 200.0;
    assert!(
        (r - expected).abs() < 0.1 * expected,
        "{r} against {expected}"
    );
}

#[test]
fn each_physical_via_cut_contributes_once() {
    let stack = stackup(0.0);
    let shapes = vec![
        shape("M1", None, rect(0, 0, 1000, 1000)),
        shape("M2", None, rect(0, 0, 1000, 1000)),
    ];
    // The terminals cover the pads. Only the 2 ohm cuts contribute resistance.
    let pins = vec![
        pin("a", "M1", 0, 0, 1000, 1000),
        pin("b", "M2", 0, 0, 1000, 1000),
    ];
    let a = cut(0, 250, 500);
    let b = cut(0, 750, 500);
    for (drawn, count, ohms) in [
        (vec![a], 1, 2.0),
        (vec![a, a], 1, 2.0),
        (vec![b, a, b], 2, 1.0),
    ] {
        let nets = layout(shapes.clone(), drawn, pins.clone())
            .resolve(&stack)
            .unwrap();
        let sheets = nets.conductors(0, false).unwrap();
        let network = resistance::extract_multilayer(
            &layers(&sheets.layers),
            &sheets.cuts,
            nets.dbu_um(),
            &resistance::MeshControl::default(),
            &Solver::default(),
        )
        .unwrap();
        let r = network.effective_resistance_at(0, 1);
        assert!(
            (r - ohms).abs() < 1e-12,
            "expected {ohms} ohm for {count} physical cuts, got {r}"
        );
        assert_eq!(nets.nets()[0].cuts.len(), count);
        assert_eq!(sheets.cuts.len(), count);
    }

    // Vertically aligned cuts on different via layers are distinct.
    let mut pads = shapes;
    pads.push(shape("M3", None, rect(0, 0, 1000, 1000)));
    let nets = layout(pads, vec![a, cut(1, 250, 500), a], vec![])
        .resolve(&stack)
        .unwrap();
    assert_eq!(nets.nets().len(), 1);
    let cuts = &nets.nets()[0].cuts;
    assert_eq!(cuts.len(), 2);
    assert_eq!((cuts[0].via, cuts[1].via), (0, 1));
}

#[test]
fn the_cuts_of_each_net_are_by_via_layer_then_centre() {
    let stack = stackup(0.0);
    // Two nets on three layers each, `a` below `b`.
    let shapes = vec![
        shape("M1", Some("a"), rect(0, 0, 4000, 1000)),
        shape("M2", Some("a"), rect(0, 0, 4000, 1000)),
        shape("M3", Some("a"), rect(0, 0, 4000, 1000)),
        shape("M1", Some("b"), rect(0, 1200, 4000, 2200)),
        shape("M2", Some("b"), rect(0, 1200, 4000, 2200)),
        shape("M3", Some("b"), rect(0, 1200, 4000, 2200)),
    ];
    // The cuts of both nets interleaved, one drawn twice and two of `a`
    // tied on x.
    let cuts = vec![
        cut(1, 2000, 1800),
        cut(0, 500, 200),
        cut(0, 1000, 1400),
        cut(0, 500, 800),
        cut(1, 1500, 200),
        cut(0, 500, 800),
        cut(1, 1000, 1400),
    ];
    // Via layer, centre and the two landings, by via layer, x, then y.
    let expected = [
        [
            (0, 500, 200, 0, 1),
            (0, 500, 800, 0, 1),
            (1, 1500, 200, 1, 2),
        ],
        [
            (0, 1000, 1400, 0, 1),
            (1, 1000, 1400, 1, 2),
            (1, 2000, 1800, 1, 2),
        ],
    ];
    for (shapes, cuts) in [
        (shapes.clone(), cuts.clone()),
        (
            shapes.into_iter().rev().collect(),
            cuts.into_iter().rev().collect(),
        ),
    ] {
        let nets = layout(shapes, cuts, vec![]).resolve(&stack).unwrap();
        assert_eq!(
            nets.nets()
                .iter()
                .map(|net| net.name.as_str())
                .collect::<Vec<_>>(),
            ["a", "b"]
        );
        for (index, (net, expected)) in nets.nets().iter().zip(expected).enumerate() {
            let drawn: Vec<_> = net
                .cuts
                .iter()
                .map(|c| (c.via, c.centre.x, c.centre.y, c.lower, c.upper))
                .collect();
            assert_eq!(drawn, expected, "the cuts of {}", net.name);
            let sheets = nets.conductors(index, false).unwrap();
            let drawn: Vec<_> = sheets
                .cuts
                .iter()
                .map(|c| {
                    (
                        c.layer.lower.as_str(),
                        c.layer.upper.as_str(),
                        c.centre.x,
                        c.centre.y,
                    )
                })
                .collect();
            let wanted: Vec<_> = expected
                .iter()
                .map(|&(via, x, y, ..)| {
                    (
                        stack.vias[via].lower.as_str(),
                        stack.vias[via].upper.as_str(),
                        x,
                        y,
                    )
                })
                .collect();
            assert_eq!(drawn, wanted, "the cuts handed on for {}", net.name);
        }
    }
}

#[test]
fn two_named_nets_that_connect_are_a_short() {
    let stack = stackup(0.0);
    let abutting = vec![
        shape("M1", Some("a"), rect(0, 0, 100, 100)),
        shape("M1", Some("b"), rect(100, 0, 200, 100)),
    ];
    let error = layout(abutting, vec![], vec![])
        .resolve(&stack)
        .unwrap_err();
    assert_eq!(
        error,
        Error::Short {
            first: "a".into(),
            second: "b".into()
        }
    );

    // Through a cut as well, and through an unnamed shape between them.
    let through_via = vec![
        shape("M1", Some("b"), rect(0, 0, 1000, 200)),
        shape("M2", Some("a"), rect(400, -500, 600, 1500)),
    ];
    let error = layout(through_via, vec![cut(0, 500, 100)], vec![])
        .resolve(&stack)
        .unwrap_err();
    assert_eq!(
        error,
        Error::Short {
            first: "a".into(),
            second: "b".into()
        }
    );
    let chain = vec![
        shape("M1", Some("a"), rect(0, 0, 100, 100)),
        shape("M1", None, rect(100, 0, 200, 100)),
        shape("M1", Some("b"), rect(200, 0, 300, 100)),
    ];
    let error = layout(chain, vec![], vec![]).resolve(&stack).unwrap_err();
    assert_eq!(
        error,
        Error::Short {
            first: "a".into(),
            second: "b".into()
        }
    );

    // An unnamed shape takes the name of the net it joins.
    let nets = layout(
        vec![
            shape("M1", Some("a"), rect(0, 0, 100, 100)),
            shape("M1", None, rect(100, 0, 200, 100)),
        ],
        vec![],
        vec![],
    )
    .resolve(&stack)
    .unwrap();
    assert_eq!(nets.nets().len(), 1);
    assert_eq!(nets.nets()[0].name, "a");
    assert_eq!(
        nets.nets()[0].regions[0].region.outline,
        rect(0, 0, 200, 100)
    );
}

#[test]
fn a_pin_off_metal_and_a_cut_without_a_landing_are_named_errors() {
    let stack = stackup(0.0);
    let wire = shape("M1", None, rect(0, 0, 1000, 200));
    let above = shape("M2", None, rect(0, 400, 1000, 600));

    // A patch beside the wire, and one only touching it along an edge.
    let error = layout(
        vec![wire.clone()],
        vec![],
        vec![pin("p", "M1", 2000, 0, 2100, 100)],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(error, Error::PinOffMetal { pin: 0 });
    let error = layout(
        vec![wire.clone()],
        vec![],
        vec![pin("p", "M1", 100, 200, 200, 300)],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(error, Error::PinOffMetal { pin: 0 });

    // A patch over two regions of one layer.
    let two = vec![wire.clone(), shape("M1", None, rect(0, 400, 1000, 600))];
    let error = layout(two, vec![], vec![pin("p", "M1", 400, 100, 500, 500)])
        .resolve(&stack)
        .unwrap_err();
    assert_eq!(error, Error::AmbiguousPin { pin: 0 });

    // A cut whose footprint is over no metal of M2.
    let error = layout(
        vec![wire.clone(), above.clone()],
        vec![cut(0, 500, 100)],
        vec![],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(
        error,
        Error::MissingLanding {
            cut: 0,
            layer: "M2".into()
        }
    );

    // A cut over two regions of one layer.
    let split = vec![
        shape("M1", None, rect(0, 0, 400, 200)),
        shape("M1", None, rect(500, 0, 900, 200)),
        shape("M2", None, rect(0, 0, 1000, 200)),
    ];
    let error = layout(split, vec![cut(0, 450, 100)], vec![])
        .resolve(&stack)
        .unwrap_err();
    assert_eq!(
        error,
        Error::AmbiguousLanding {
            cut: 0,
            layer: "M1".into()
        }
    );

    // A cut of unknown via layer, and one out of range.
    let error = layout(vec![above], vec![cut(5, 0, 500)], vec![])
        .resolve(&stack)
        .unwrap_err();
    assert_eq!(error, Error::UnknownVia { cut: 0 });
}

#[test]
fn pin_patches_must_have_positive_area() {
    let stack = stackup(0.0);
    let metal = shape("M1", None, rect(0, 0, 100, 100));
    for (x, y) in [(20, 20), (20, 70), (70, 20)] {
        let pins = vec![pin("p", "M1", x, y, 20, 20)];
        let error = layout(vec![metal.clone()], vec![], pins)
            .resolve(&stack)
            .unwrap_err();
        assert_eq!(error, Error::ZeroAreaPin { pin: 0 });
    }
    let pins = vec![pin("p", "M1", 70, 70, 20, 20)];
    let nets = layout(vec![metal], vec![], pins).resolve(&stack).unwrap();
    let pin = nets.nets()[0].pins().next().unwrap();
    assert_eq!(pin.min, Point::new(20, 20));
    assert_eq!(pin.max, Point::new(70, 70));
}

#[test]
fn blank_and_repeated_names_and_unknown_layers_are_refused() {
    let stack = stackup(0.0);
    let wire = shape("M1", None, rect(0, 0, 1000, 200));
    let error = layout(
        vec![wire.clone()],
        vec![],
        vec![pin(" ", "M1", 0, 0, 100, 100)],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(error, Error::BlankPin(0));
    let error = layout(
        vec![wire.clone()],
        vec![],
        vec![
            pin("p", "M1", 0, 0, 100, 100),
            pin("p", "M1", 500, 0, 600, 100),
        ],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(error, Error::DuplicatePin(1));
    let error = layout(
        vec![wire.clone()],
        vec![],
        vec![pin("p", "M9", 0, 0, 100, 100)],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(
        error,
        Error::UnknownPinLayer {
            pin: 0,
            layer: "M9".into()
        }
    );
    let error = layout(vec![shape("M9", None, rect(0, 0, 10, 10))], vec![], vec![])
        .resolve(&stack)
        .unwrap_err();
    assert_eq!(
        error,
        Error::UnknownShapeLayer {
            shape: 0,
            layer: "M9".into()
        }
    );
    let error = layout(
        vec![shape("M1", Some(" "), rect(0, 0, 10, 10))],
        vec![],
        vec![],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(error, Error::BlankNet { shape: 0 });

    // A self-intersecting outline.
    let bow = points(&[(0, 0), (100, 100), (100, 0), (0, 100)]);
    let error = layout(vec![shape("M1", None, bow)], vec![], vec![])
        .resolve(&stack)
        .unwrap_err();
    assert!(
        matches!(error, Error::InvalidRing { shape: 0, .. }),
        "{error}"
    );
}

#[test]
fn an_instance_pin_is_named_by_its_path_and_its_pin() {
    let stack = stackup(0.0);
    let wire = shape("M1", None, rect(0, 0, 1000, 200));
    // The same pin name on two instances: two node names, apart.
    let nets = layout(
        vec![wire.clone()],
        vec![],
        vec![
            instance_pin("A", &["U1"], 100, 0, 200, 100),
            instance_pin("A", &["U2", "U3"], 500, 0, 600, 100),
            pin("enable", "M1", 800, 100, 900, 200),
        ],
    )
    .resolve(&stack)
    .unwrap();
    let pins: Vec<(&str, String, &PinKind, Direction)> = nets.nets()[0]
        .pins()
        .map(|pin| (pin.name.as_str(), pin.node_name(), &pin.kind, pin.direction))
        .collect();
    assert_eq!(pins[0].0, "A");
    assert_eq!(
        pins[0],
        (
            "A",
            "U1:A".to_string(),
            &PinKind::Instance {
                path: vec!["U1".into()]
            },
            Direction::Output
        )
    );
    assert_eq!(pins[1].1, "U2/U3:A");
    assert_eq!(
        pins[2],
        (
            "enable",
            "enable".to_string(),
            &PinKind::Port,
            Direction::Input
        )
    );
    // The terminals of the sheet are the node names.
    let sheets = nets.conductors(0, false).unwrap();
    let terminals: Vec<&str> = sheets.layers[0]
        .1
        .terminals
        .iter()
        .map(|terminal| terminal.name.as_str())
        .collect();
    assert_eq!(terminals, ["U1:A", "U2/U3:A", "enable"]);

    // A port that spells the node name of an instance pin repeats it.
    let error = layout(
        vec![wire.clone()],
        vec![],
        vec![
            instance_pin("A", &["U1"], 100, 0, 200, 100),
            pin("U1:A", "M1", 800, 100, 900, 200),
        ],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(error, Error::DuplicatePin(1));
    for path in [vec![], vec!["U1", " "]] {
        let mut bad = instance_pin("A", &["U1"], 100, 0, 200, 100);
        bad.kind = PinKind::Instance {
            path: path.iter().map(|level| (*level).to_string()).collect(),
        };
        let error = layout(vec![wire.clone()], vec![], vec![bad])
            .resolve(&stack)
            .unwrap_err();
        assert_eq!(error, Error::BlankInstancePath(0), "{path:?}");
    }
    let json = Layout::from_json(
        r#"{ "dbu_um": 0.001,
            "shapes": [{ "layer": "M1", "outline": [[0, 0], [1000, 0], [1000, 200], [0, 200]] }],
            "cuts": [{ "via": 0, "centre": { "x": 500, "y": 100 } }],
            "pins": [
              { "name": "in", "kind": "port", "direction": "inout", "layer": "M1",
                "min": [100, 0], "max": [200, 100] },
              { "name": "A", "kind": "instance", "path": ["U1"], "direction": "output",
                "layer": "M1", "min": [800, 100], "max": [900, 200] }
            ] }"#,
    )
    .unwrap();
    assert_eq!(json.dbu_um, 0.001);
    assert_eq!(json.cuts, vec![cut(0, 500, 100)]);
    assert_eq!(json.pins[0].direction, Direction::InOut);
    assert_eq!(json.pins[1].node_name(), "U1:A");
    assert_eq!(
        Layout::from_json(r#"{ "dbu_um": 0.001, "shapes": [ { "layer": "M1", "outline": [[0, 0]] , "net": null } ] }"#)
            .unwrap()
            .shapes[0]
            .net,
        None
    );
    assert!(Layout::from_json(r#"{ "shapes": [] }"#).is_err());
    assert!(Layout::from_json(
        r#"{ "dbu_um": 0.001, "shapes": [ { "layer": "M1", "outline": [[0, 0, 0]] } ] }"#
    )
    .is_err());
    assert!(Layout::from_json(
        r#"{ "dbu_um": 0.001, "pins": [ { "name": "a", "kind": "port", "direction": "both", "layer": "M1", "min": [0, 0], "max": [1, 1] } ] }"#
    )
    .is_err());
}

#[test]
fn derived_names_skip_supplied_names_in_canonical_order() {
    let stack = stackup(0.0);
    let mut shapes = vec![
        shape("M1", None, rect(0, 0, 100, 100)),
        shape("M1", None, rect(200, 0, 300, 100)),
        shape("M2", Some("net2"), rect(0, 0, 100, 100)),
        shape("M2", Some("net0"), rect(200, 0, 300, 100)),
    ];
    let nets = layout(shapes.clone(), vec![], vec![])
        .resolve(&stack)
        .unwrap();
    assert_eq!(nets.nets().len(), 4);
    assert_eq!(
        nets.net("net1").unwrap().regions[0].region.outline,
        shapes[0].outline
    );
    assert_eq!(
        nets.net("net3").unwrap().regions[0].region.outline,
        shapes[1].outline
    );
    shapes.reverse();
    assert_eq!(
        layout(shapes, vec![], vec![]).resolve(&stack).unwrap(),
        nets
    );
}

#[test]
fn a_net_no_cut_joins_is_kept_as_one_net() {
    let stack = stackup(0.0);
    let apart = vec![
        shape("M1", Some("a"), rect(0, 0, 100, 100)),
        shape("M2", Some("a"), rect(0, 0, 100, 100)),
    ];
    let nets = layout(
        apart,
        vec![],
        vec![
            pin("p", "M1", 10, 10, 20, 20),
            pin("q", "M1", 80, 10, 90, 20),
        ],
    )
    .resolve(&stack)
    .unwrap();
    assert_eq!(nets.nets().len(), 1);
    assert_eq!(nets.nets()[0].regions.len(), 2);
    assert_eq!(
        nets.shapes()
            .iter()
            .map(|s| s.conductor.as_str())
            .collect::<Vec<_>>(),
        ["a", "a"]
    );
    // Both terminals are on M1. Terminal extraction can solve for them,
    // while the mesh extraction checks connectivity of every layer entry.
    let sheets = nets.conductors(0, false).unwrap();
    let network = resistance::extract_multilayer(
        &layers(&sheets.layers),
        &sheets.cuts,
        nets.dbu_um(),
        &resistance::MeshControl::default(),
        &Solver::default(),
    )
    .unwrap();
    assert_eq!(network.terminals, ["p", "q"]);
    let error = resistance::extract_multilayer_mesh(
        &layers(&sheets.layers),
        &sheets.cuts,
        nets.dbu_um(),
        &resistance::MeshControl::default(),
        &Solver::default(),
    )
    .unwrap_err();
    assert_eq!(error, resistance::Error::UnjoinedLayer { layer: 1 });
}

#[test]
fn the_etch_bias_is_applied_once() {
    let stack = stackup(0.0);
    let biased_stack = stackup(0.02);
    // Every layer grows by 0.02 µm a side, 20 units at 1 nm a unit.
    let drawn = rect(0, 0, 1000, 500);
    let nets = layout(
        vec![
            shape("M1", None, drawn.clone()),
            shape("M2", None, rect(0, 0, 1000, 500)),
        ],
        vec![],
        vec![
            pin("a", "M1", 100, 100, 200, 200),
            pin("b", "M1", 800, 300, 900, 400),
            pin("c", "M2", 100, 100, 200, 200),
            pin("d", "M2", 800, 300, 900, 400),
        ],
    )
    .resolve(&biased_stack)
    .unwrap();
    // The regions are as drawn: the capacitance mesh applies the bias.
    for shape in nets.shapes() {
        assert_eq!(shape.outline, drawn);
        assert!(shape.holes.is_empty());
    }
    let grown = capacitance::mesh(
        &nets.geometry(SurfaceConvention::FiniteThickness),
        &MeshControl {
            max_edge_um: 0.5,
            edge_grading: 1,
        },
    )
    .unwrap();
    // The same panel mesh as the shapes drawn at their etched size on
    // layers of no bias.
    let etched = vec![
        capacitance::Shape {
            layer: "M1".into(),
            conductor: "net0".into(),
            outline: rect(-20, -20, 1020, 520),
            holes: vec![],
        },
        capacitance::Shape {
            layer: "M2".into(),
            conductor: "net1".into(),
            outline: rect(-20, -20, 1020, 520),
            holes: vec![],
        },
    ];
    let reference = capacitance::Geometry {
        stackup: &stack,
        dbu_um: 0.001,
        surface: SurfaceConvention::FiniteThickness,
        floating: Default::default(),
        shapes: etched,
    };
    let reference = capacitance::mesh(
        &reference,
        &MeshControl {
            max_edge_um: 0.5,
            edge_grading: 1,
        },
    )
    .unwrap();
    assert_eq!(grown, reference);

    // The sheets come as drawn, or as etched.
    let sheet =
        |net: usize, etched: bool| nets.conductors(net, etched).unwrap().layers[0].1.clone();
    assert_eq!(sheet(0, false).outline, drawn);
    assert_eq!(sheet(0, true).outline, rect(-20, -20, 1020, 520));
    assert_eq!(sheet(1, true).outline, rect(-20, -20, 1020, 520));
    // A patch inside the wire stays where it is.
    assert_eq!(
        sheet(0, true).terminals[0].shape,
        resistance::TerminalShape::Rect {
            min: Point::new(100, 100),
            max: Point::new(200, 200)
        }
    );

    // Both engines see the same etched metal: the resistance of the
    // etched sheet against the sheet drawn at its final size.
    let etched = nets.conductors(0, true).unwrap();
    let network = resistance::extract_multilayer(
        &layers(&etched.layers),
        &etched.cuts,
        nets.dbu_um(),
        &resistance::MeshControl::default(),
        &Solver::default(),
    )
    .unwrap();
    let final_size = Conductor {
        sheet_resistance: 0.1,
        outline: rect(-20, -20, 1020, 520),
        holes: vec![],
        terminals: etched.layers[0].1.terminals.clone(),
    };
    let reference = resistance::extract(
        &final_size,
        &resistance::MeshControl::default(),
        &Solver::default(),
    )
    .unwrap();
    let expected = reference.effective_resistance_at(0, 1);
    assert!((network.effective_resistance_at(0, 1) - expected).abs() < 1e-9 * expected);
}

#[test]
fn the_output_is_the_same_for_any_input_order() {
    let stack = stackup(0.0);
    let shapes = vec![
        shape("M1", Some("a"), rect(0, 0, 1000, 200)),
        shape("M2", Some("a"), rect(400, -500, 600, 1500)),
        shape("M1", Some("b"), rect(0, 800, 1000, 1000)),
        shape("M3", None, rect(2600, 0, 3000, 1500)),
        shape("M3", None, rect(2000, 0, 3000, 500)),
        shape("M1", None, rect(0, -2000, 100, -1900)),
    ];
    let cuts = vec![cut(0, 500, 100)];
    let pins = vec![
        pin("in", "M1", 100, 50, 200, 150),
        pin("out", "M3", 2100, 100, 2200, 200),
        pin("b1", "M1", 100, 850, 200, 950),
        pin("b2", "M1", 800, 850, 900, 950),
    ];
    let reference = layout(shapes.clone(), cuts.clone(), pins.clone())
        .resolve(&stack)
        .unwrap();
    for step in 1..shapes.len() {
        // Rotations, reversed on every other step, of the shapes, cuts
        // and pins alike: every permutation keeps every element.
        let shuffle = |items: &[Shape]| {
            let mut items = items.to_vec();
            items.rotate_left(step);
            if step % 2 == 0 {
                items.reverse();
            }
            items
        };
        let (cut_shift, pin_shift) = (step % cuts.len(), (step + 1) % pins.len());
        let mut other_cuts = cuts.clone();
        other_cuts.rotate_right(cut_shift);
        let mut other_pins = pins.clone();
        other_pins.rotate_left(pin_shift);
        if step % 2 == 1 {
            other_pins.reverse();
        }
        let other = layout(shuffle(&shapes), other_cuts, other_pins)
            .resolve(&stack)
            .unwrap();
        assert!(
            other == reference,
            "step {step}: {} vs {}",
            show(&other),
            show(&reference)
        );
        assert_eq!(other.shapes(), reference.shapes());
    }
    assert_eq!(
        reference
            .nets()
            .iter()
            .map(|net| net.name.as_str())
            .collect::<Vec<_>>(),
        ["a", "b", "net0", "net1"]
    );
    assert_eq!(reference.nets()[0].regions.len(), 2);
    assert_eq!(reference.nets()[0].cuts.len(), 1);
}

#[test]
fn a_two_net_two_layer_layout_extracts_end_to_end() {
    let stack = stackup(0.0);
    // Two parallel nets: `a` runs on M1, rises to M2 through a cut and
    // runs on; `b` runs beside it on M1.
    let shapes = vec![
        shape("M1", Some("a"), rect(0, 0, 2000, 400)),
        shape("M2", Some("a"), rect(1800, -1000, 2200, 1400)),
        shape("M1", Some("b"), rect(0, 800, 2000, 1200)),
    ];
    let pins = vec![
        pin("in", "M1", 100, 100, 300, 300),
        pin("out", "M2", 1900, 1100, 2100, 1300),
        pin("b1", "M1", 100, 900, 300, 1100),
        pin("b2", "M1", 1700, 900, 1900, 1100),
    ];
    let nets = layout(shapes, vec![cut(0, 2000, 200)], pins)
        .resolve(&stack)
        .unwrap();
    assert_eq!(
        nets.nets()
            .iter()
            .map(|net| net.name.as_str())
            .collect::<Vec<_>>(),
        ["a", "b"]
    );
    assert_eq!(nets.nets()[0].cuts.len(), 1);
    assert!(nets.nets()[1].cuts.is_empty());

    // The capacitance solve: reciprocal, positive on the diagonal, a
    // negative coupling, in the order of the nets.
    let mesh = capacitance::mesh(
        &nets.geometry(SurfaceConvention::FiniteThickness),
        &MeshControl {
            max_edge_um: 1.0,
            edge_grading: 1,
        },
    )
    .unwrap();
    assert_eq!(mesh.conductors, ["a", "b"]);
    let maxwell = capacitance::solve(
        &mesh,
        &capacitance::Medium {
            epsilon_r: 3.9,
            boundary: capacitance::Boundary::Open,
        },
        &capacitance::SolveControl::default(),
    )
    .unwrap();
    let c = &maxwell.matrix;
    assert!((c[0][1] - c[1][0]).abs() < 1e-12 * c[0][0]);
    assert!(c[0][0] > 0.0 && c[1][1] > 0.0 && c[0][1] < 0.0 && c[0][0] + c[0][1] > 0.0);

    // Each net extracts, with its pins as terminals and non-negative
    // branch resistances.
    for (index, expected) in [["in", "out"], ["b1", "b2"]].iter().enumerate() {
        let sheets = nets.conductors(index, false).unwrap();
        let network = resistance::extract_multilayer(
            &layers(&sheets.layers),
            &sheets.cuts,
            nets.dbu_um(),
            &resistance::MeshControl::default(),
            &Solver::default(),
        )
        .unwrap();
        assert_eq!(network.terminals, expected);
        assert!(network.edges.iter().all(|e| e.resistance > 0.0));
        let r = network.effective_resistance_at(0, 1);
        assert!(r > 0.0 && r.is_finite());
    }
    // `b` is a bar of 0.1 ohm per square, 1400 to 1600 long by 400 wide
    // between the edges and the centres of its patches: 0.35 to 0.4 ohm.
    let sheets = nets.conductors(1, false).unwrap();
    let network = resistance::extract_multilayer(
        &layers(&sheets.layers),
        &sheets.cuts,
        nets.dbu_um(),
        &resistance::MeshControl::default(),
        &Solver::default(),
    )
    .unwrap();
    let r = network.effective_resistance_at(0, 1);
    assert!(0.35 < r && r < 0.4, "{r}");
}

#[test]
fn a_footprint_that_only_touches_metal_does_not_land() {
    // A database unit of 2^-12 µm and a cut of 400 units a side, so the
    // footprint is exactly the square of half-width 200 about its centre:
    // the arithmetic of the width and the unit has no rounding to hide a
    // sliver of overlap in.
    let stack = Stackup {
        dielectrics: vec![],
        conductors: vec![
            conductor("M1", 68, 0.0, 0.1, 0.0),
            conductor("M2", 69, 0.6, 0.05, 0.0),
        ],
        vias: vec![via("M1", "M2", 2.0, 0.09765625)],
        reference_temperature_c: None,
    };
    let draw = |shapes: Vec<Shape>, cut_at: Cut| Layout {
        dbu_um: 0.000244140625,
        shapes,
        cuts: vec![cut_at],
        pins: vec![],
    };
    let under = shape("M1", None, rect(0, 0, 1000, 400));
    let touching = shape("M2", None, rect(0, 200, 1000, 600));
    let corner = shape("M2", None, rect(400, 200, 900, 600));

    // The footprint [300, 700] x [-200, 200] shares an edge of the wire
    // of M2, and [0, 400] x [-200, 200] one corner of it: neither lands.
    let error = draw(vec![under.clone(), touching.clone()], cut(0, 500, 0))
        .resolve(&stack)
        .unwrap_err();
    assert_eq!(
        error,
        Error::MissingLanding {
            cut: 0,
            layer: "M2".into()
        }
    );
    let error = draw(vec![under, corner], cut(0, 200, 0))
        .resolve(&stack)
        .unwrap_err();
    assert_eq!(
        error,
        Error::MissingLanding {
            cut: 0,
            layer: "M2".into()
        }
    );

    // One unit further onto the wire, [300, 700] x [-199, 201], it lands
    // and joins the two layers.
    let nets = draw(
        vec![shape("M1", None, rect(0, 0, 1000, 400)), touching],
        cut(0, 500, 1),
    )
    .resolve(&stack)
    .unwrap();
    assert_eq!(nets.nets().len(), 1);
    assert_eq!(nets.nets()[0].regions.len(), 2);
    assert_eq!(nets.nets()[0].cuts.len(), 1);
}

/// A shape marked floating, on `layer` and `outline`.
fn floating(layer: &str, outline: Vec<Point>) -> Shape {
    Shape {
        floating: true,
        ..shape(layer, None, outline)
    }
}

#[test]
fn floating_metal_is_marked_by_its_shapes_and_joins_the_net_it_touches() {
    let stack = stackup(0.0);
    let wire = shape("M1", Some("a"), rect(0, 0, 1000, 200));
    // Three squares of fill beside the wire: three floating nets, derived
    // their names, given none, holding no pin, and the conductors of the
    // geometry the solve floats.
    let fill = |x: i64| floating("M1", rect(x, 400, x + 100, 500));
    let nets = layout(
        vec![wire.clone(), fill(100), fill(300), fill(500)],
        vec![],
        vec![
            pin("a0", "M1", 0, 0, 100, 100),
            pin("a1", "M1", 900, 0, 1000, 100),
        ],
    )
    .resolve(&stack)
    .unwrap();
    let names: Vec<&str> = nets.nets().iter().map(|net| net.name.as_str()).collect();
    assert_eq!(names, ["a", "net0", "net1", "net2"]);
    for net in nets.nets() {
        assert_eq!(net.floating, net.name != "a", "{net:?}");
        assert_eq!(net.given, net.name == "a", "{net:?}");
    }
    assert_eq!(
        nets.floating(),
        ["net0", "net1", "net2"]
            .map(String::from)
            .into_iter()
            .collect()
    );
    let geometry = nets.geometry(SurfaceConvention::ThinSheet);
    assert_eq!(geometry.floating, nets.floating());
    assert_eq!(geometry.shapes.len(), 4);
    assert!(geometry
        .shapes
        .iter()
        .all(|shape| !shape.outline.is_empty()));

    // A marked shape that touches the wire, overlaps it, or is joined to
    // it by a cut, is part of the net: the net is named, so it floats
    // never, and the mark is spent.
    let (touching, overlapping) = (
        floating("M1", rect(100, 200, 200, 300)),
        floating("M1", rect(300, 100, 400, 250)),
    );
    for (marked, with) in [(touching, 1), (overlapping, 1)] {
        let nets = layout(vec![wire.clone(), marked], vec![], vec![])
            .resolve(&stack)
            .unwrap();
        assert_eq!(nets.nets().len(), with);
        assert!(!nets.nets()[0].floating && nets.nets()[0].given);
        assert_eq!(nets.nets()[0].regions.len(), 1);
        assert!(nets.floating().is_empty());
    }
    // A marked shape that carries a net name is that net.
    let named = Shape {
        net: Some("f".into()),
        ..floating("M1", rect(0, 400, 100, 500))
    };
    let nets = layout(vec![wire.clone(), named], vec![], vec![])
        .resolve(&stack)
        .unwrap();
    assert_eq!(nets.nets().len(), 2);
    assert!(nets.nets().iter().all(|net| net.given && !net.floating));
    // A marked shape on M2 over the wire, joined by a cut: part of `a`.
    let over = floating("M2", rect(200, 0, 300, 100));
    let nets = layout(vec![wire.clone(), over], vec![cut(0, 250, 50)], vec![])
        .resolve(&stack)
        .unwrap();
    assert_eq!(nets.nets().len(), 1);
    assert_eq!(nets.nets()[0].name, "a");
    assert_eq!(nets.nets()[0].regions.len(), 2);
    assert!(!nets.nets()[0].floating);
    // A group of marked shapes with one unmarked among them is a net,
    // derived its name: the mark does not carry over to it.
    let unmarked = shape("M1", None, rect(700, 400, 800, 500));
    let nets = layout(
        vec![
            wire.clone(),
            floating("M1", rect(500, 400, 600, 500)),
            floating("M1", rect(600, 400, 700, 500)),
            unmarked,
        ],
        vec![],
        vec![],
    )
    .resolve(&stack)
    .unwrap();
    assert_eq!(nets.nets().len(), 2);
    assert_eq!(nets.nets()[1].name, "net0");
    assert!(!nets.nets()[1].floating && !nets.nets()[1].given);
    assert!(nets.floating().is_empty());
    // A pin on floating metal is refused by name: no node names the metal.
    let error = layout(
        vec![wire.clone(), fill(100)],
        vec![],
        vec![
            pin("a0", "M1", 0, 0, 100, 100),
            instance_pin("U1:z", &["U1"], 100, 400, 200, 500),
        ],
    )
    .resolve(&stack)
    .unwrap_err();
    assert_eq!(error, Error::PinOnFloating { pin: 1 });
    assert_eq!(
        error.to_string(),
        "pin 1 lies on floating metal, which no net holds and no node names: unmark the metal \
         or move the pin"
    );
    // A name reserved before the derived ones: `net0` given to the wire
    // leaves the fill `net1` upwards.
    let wire = shape("M1", Some("net0"), rect(0, 0, 1000, 200));
    let nets = layout(vec![wire, fill(100)], vec![], vec![])
        .resolve(&stack)
        .unwrap();
    assert_eq!(
        nets.nets()
            .iter()
            .map(|net| net.name.as_str())
            .collect::<Vec<_>>(),
        ["net0", "net1"]
    );
    assert!(nets.nets()[1].floating);
}

#[test]
fn the_json_form_marks_a_shape_floating() {
    let layout = Layout::from_json(
        r#"{ "dbu_um": 0.001, "shapes": [
              { "layer": "M1", "outline": [[0, 0], [10, 0], [10, 2], [0, 2]] },
              { "layer": "M1", "floating": true, "outline": [[0, 4], [1, 4], [1, 5], [0, 5]] },
              { "layer": "M1", "floating": false, "outline": [[0, 6], [1, 6], [1, 7], [0, 7]] }
            ] }"#,
    )
    .unwrap();
    assert_eq!(
        layout
            .shapes
            .iter()
            .map(|shape| shape.floating)
            .collect::<Vec<_>>(),
        [false, true, false]
    );
    assert!(Layout::from_json(
        r#"{ "dbu_um": 0.001, "shapes": [ { "layer": "M1", "floating": "yes", "outline": [[0, 0], [10, 0], [10, 2], [0, 2]] } ] }"#
    )
    .is_err());
}
