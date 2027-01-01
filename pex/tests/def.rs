//! Acceptance tests for `pex::def`, the reader of a DEF 5.8 design with
//! its LEF 5.8 library into the layout model, and for the `pex` command
//! on a design.
//!
//! The committed fixture, `pex/tests/fixtures/routed.lef` and
//! `routed-cells.lef` for the library and `routed.def` for the design,
//! is written here from scratch: three placements of one buffer cell,
//! upright, turned and mirrored, four signal nets between two layers and
//! a supply net of explicit widths through a generated via, two ports on
//! `m2` and one on `m1`. The geometry is held to the model drawn by
//! hand, shape for shape, the pipeline to give the same bytes from the
//! design as from that model, and the network to hold its invariants
//! before and after reduction. With `openroad` on `PATH`, OpenSTA reads
//! the SPEF file of the fixture and annotates every net; elsewhere a
//! committed capture of a run stands in for it. The record of chronos on
//! the same SPEF, which annotates the one net that is a resistive tree and
//! refuses the four that carry a loop as `NotATree`, is
//! `pex/tests/fixtures/chronos-def-spef.txt`, with the version and the
//! command it was made with.

use std::fs;

#[path = "common/acceptance.rs"]
mod acceptance;
#[path = "common/network.rs"]
mod network;
#[path = "common/openroad.rs"]
#[allow(dead_code)] // The buffer cell of the other crates is not this fixture's.
mod openroad;

use acceptance::{close, options, schur, Directory};
use network::capacitance;
use openroad::{openroad_output, openroad_version};
use pex::def::{Design, Error, Library, Place, Read, Warning};
use pex::layout::{Cut, Direction, Layout, Pin, PinKind, Shape};
use pex::pipeline::{self, Dielectric, Extraction, Options};
use pex::resistance::Point;
use pex::stackup::Stackup;

const LEF: &str = include_str!("fixtures/routed.lef");
const CELLS: &str = include_str!("fixtures/routed-cells.lef");
const DEF: &str = include_str!("fixtures/routed.def");
const STACKUP: &str = include_str!("fixtures/routed-stackup.toml");
const DBU_UM: f64 = 0.001;
const OXIDE: f64 = 3.9;

/// A rectangle of the model, as `(x0, y0, x1, y1)` in database units.
type Rect = (i64, i64, i64, i64);

// The fixture, as the reader reads it.

fn stackup() -> Stackup {
    Stackup::from_toml(STACKUP).unwrap()
}

fn library() -> Library {
    let mut library = Library::parse(LEF).unwrap();
    library.load_cells(CELLS).unwrap();
    library
}

fn read() -> Read {
    Design::parse(DEF, &library())
        .unwrap()
        .read(&stackup())
        .unwrap()
}

fn rect(x0: i64, y0: i64, x1: i64, y1: i64) -> Vec<Point> {
    vec![
        Point::new(x0, y0),
        Point::new(x1, y0),
        Point::new(x1, y1),
        Point::new(x0, y1),
    ]
}

fn shape(layer: &str, net: &str, outline: Vec<Point>) -> Shape {
    Shape {
        layer: layer.to_owned(),
        net: Some(net.to_owned()),
        floating: false,
        outline,
        holes: Vec::new(),
    }
}

fn port(name: &str, direction: Direction, layer: &str, min: (i64, i64), max: (i64, i64)) -> Pin {
    Pin {
        name: name.to_owned(),
        kind: PinKind::Port,
        direction,
        layer: layer.to_owned(),
        min: Point::new(min.0, min.1),
        max: Point::new(max.0, max.1),
    }
}

fn instance(
    name: &str,
    component: &str,
    direction: Direction,
    min: (i64, i64),
    max: (i64, i64),
) -> Pin {
    Pin {
        name: name.to_owned(),
        kind: PinKind::Instance {
            path: vec![component.to_owned()],
        },
        direction,
        layer: "m1".to_owned(),
        min: Point::new(min.0, min.1),
        max: Point::new(max.0, max.1),
    }
}

/// The rectangles of the shapes of `net` on `layer`, as sorted
/// `(x0, y0, x1, y1)`; every shape of the fixture is a rectangle.
fn rectangles(layout: &Layout, net: &str, layer: &str) -> Vec<Rect> {
    let mut found: Vec<Rect> = layout
        .shapes
        .iter()
        .filter(|shape| shape.layer == layer && shape.net.as_deref() == Some(net))
        .map(|shape| {
            assert_eq!(shape.outline.len(), 4, "{shape:?}");
            let xs: Vec<i64> = shape.outline.iter().map(|p| p.x).collect();
            let ys: Vec<i64> = shape.outline.iter().map(|p| p.y).collect();
            (
                *xs.iter().min().unwrap(),
                *ys.iter().min().unwrap(),
                *xs.iter().max().unwrap(),
                *ys.iter().max().unwrap(),
            )
        })
        .collect();
    found.sort_unstable();
    found
}

fn cuts(layout: &Layout) -> Vec<(i64, i64)> {
    let mut found: Vec<(i64, i64)> = layout
        .cuts
        .iter()
        .map(|cut| (cut.centre.x, cut.centre.y))
        .collect();
    found.sort_unstable();
    found
}

/// The layout of the fixture as drawn by hand.
fn model() -> Layout {
    let mut shapes = Vec::new();
    let mut add = |net: &str, layer: &str, rects: &[Rect]| {
        shapes.extend(
            rects
                .iter()
                .map(|&(x0, y0, x1, y1)| shape(layer, net, rect(x0, y0, x1, y1))),
        );
    };
    // `in`: the port on m2, a wire down, a via onto the pin of U1.
    add(
        "in",
        "m2",
        &[
            (50, 200, 350, 600),
            (100, 1900, 300, 2100),
            (130, 330, 270, 2070),
        ],
    );
    add("in", "m1", &[(0, 250, 400, 550), (100, 300, 300, 500)]);
    // `out`: from U1 to U2 on m1, an explicit extension, a patch and
    // two vias through m2.
    add(
        "out",
        "m1",
        &[
            (1080, 300, 1280, 500),
            (1110, 380, 2900, 520),
            (2830, 380, 3670, 520),
            (3400, 50, 3800, 350),
            (3400, 300, 3800, 600),
            (3500, 100, 3700, 300),
        ],
    );
    add(
        "out",
        "m2",
        &[
            (3400, 300, 3800, 600),
            (3450, 0, 3750, 400),
            (3450, 250, 3750, 650),
            (3530, 130, 3670, 520),
        ],
    );
    // `mid`: from U2 to U3 under a nondefault rule, then tapering to the
    // default, and through m2.
    add(
        "mid",
        "m1",
        &[
            (3500, 1050, 5100, 1350),
            (3500, 1080, 3700, 1280),
            (4930, 1130, 6270, 1270),
            (6000, 1050, 6400, 1350),
            (6000, 450, 6400, 750),
            (6100, 500, 6300, 700),
        ],
    );
    add(
        "mid",
        "m2",
        &[
            (6050, 1000, 6350, 1400),
            (6050, 400, 6350, 800),
            (6130, 530, 6270, 1270),
        ],
    );
    // `out3`: from U3 to its port, under a taper rule.
    add(
        "out3",
        "m1",
        &[
            (7080, 500, 7280, 700),
            (7110, 530, 7670, 670),
            (7500, 450, 8100, 750),
            (7900, 500, 8100, 700),
        ],
    );
    // `vdd`: a supply of width 300 through a generated via, a bend, and
    // four single vias onto the pins.
    add(
        "vdd",
        "m1",
        &[
            (100, 800, 300, 900),
            (200, 700, 2600, 1000),
            (2150, 600, 3050, 1100),
            (2600, 700, 5700, 1000),
            (2950, 50, 3350, 350),
            (3100, 100, 3200, 300),
            (5500, 700, 5900, 1000),
            (6000, -50, 6400, 250),
            (6100, 100, 6300, 200),
            (800, 700, 1200, 1000),
        ],
    );
    add(
        "vdd",
        "m2",
        &[
            (850, 1850, 1150, 2150),
            (850, 650, 1150, 1050),
            (850, 850, 1150, 2000),
            (2100, 650, 3100, 1050),
            (2450, 200, 2750, 850),
            (2600, 50, 3150, 350),
            (2450, 50, 2750, 350),
            (3000, 0, 3300, 400),
            (5550, 650, 5850, 1050),
            (5550, 100, 5850, 850),
            (5700, -50, 6200, 250),
            (5550, -50, 5850, 250),
            (6050, -100, 6350, 300),
        ],
    );
    let cuts = [
        (200, 400),
        (3600, 200),
        (3600, 450),
        (6200, 600),
        (6200, 1200),
        (2350, 850),
        (2850, 850),
        (3150, 200),
        (5700, 850),
        (6200, 100),
        (1000, 850),
    ]
    .into_iter()
    .map(|(x, y)| Cut {
        via: 0,
        centre: Point::new(x, y),
    })
    .collect();
    let pins = vec![
        port("in", Direction::Input, "m2", (100, 1900), (300, 2100)),
        port("out3", Direction::Output, "m1", (7900, 500), (8100, 700)),
        port("vdd", Direction::InOut, "m2", (850, 1850), (1150, 2150)),
        instance("A", "U1", Direction::Input, (100, 300), (300, 500)),
        instance("Z", "U1", Direction::Output, (1080, 300), (1280, 500)),
        instance("VPWR", "U1", Direction::InOut, (100, 800), (300, 900)),
        instance("A", "U2", Direction::Input, (3500, 100), (3700, 300)),
        instance("Z", "U2", Direction::Output, (3500, 1080), (3700, 1280)),
        instance("VPWR", "U2", Direction::InOut, (3100, 100), (3200, 300)),
        instance("A", "U3", Direction::Input, (6100, 500), (6300, 700)),
        instance("Z", "U3", Direction::Output, (7080, 500), (7280, 700)),
        instance("VPWR", "U3", Direction::InOut, (6100, 100), (6300, 200)),
    ];
    Layout {
        dbu_um: DBU_UM,
        shapes,
        cuts,
        pins,
    }
}

// The pipeline on the fixture.

/// Finite-thickness surfaces with panels and cells of at most 0.2 µm:
/// the stepped wire of `mid`, 300 wide under its rule and 140 after the
/// taper, lumps a negative share on a node of a coarser mesh, which
/// `pex::rc` refuses.
fn mesh() -> Options {
    Options {
        panels: pex::capacitance::MeshControl {
            max_edge_um: 0.2,
            edge_grading: 0,
        },
        ..options()
    }
}

fn dielectric() -> Dielectric {
    Dielectric::Homogeneous(pex::capacitance::Medium {
        epsilon_r: OXIDE,
        boundary: pex::capacitance::Boundary::Open,
    })
}

fn extract(layout: &Layout, stackup: &Stackup, options: &Options) -> Extraction {
    pipeline::extract(layout, stackup, &dielectric(), options).unwrap()
}

fn bytes(extraction: &Extraction) -> [String; 3] {
    [
        extraction.spef().unwrap(),
        extraction.spice("dut").unwrap(),
        extraction.json().unwrap(),
    ]
}

#[test]
fn the_fixture_reads_to_the_model_by_hand() {
    let read = read();
    let layout = read.layout;
    assert_eq!(layout.dbu_um, DBU_UM);
    // Shapes, net by net and layer by layer, each rectangle.
    for net in ["in", "out", "mid", "out3", "vdd"] {
        for layer in ["m1", "m2"] {
            let found = rectangles(&layout, net, layer);
            let expected = rectangles(&model(), net, layer);
            assert_eq!(found, expected, "net {net} on {layer}");
        }
    }
    assert_eq!(cuts(&layout), cuts(&model()));
    assert_eq!(layout.cuts.len(), 11);
    // The pins, by node name: the ports and the pins of the instances,
    // their kinds and directions.
    let mut pins: Vec<Pin> = layout.pins.clone();
    pins.sort_by_key(|pin| pin.node_name());
    let mut expected: Vec<Pin> = model().pins;
    expected.sort_by_key(|pin| pin.node_name());
    assert_eq!(pins, expected);
    assert_eq!(
        pins.iter().map(Pin::node_name).collect::<Vec<_>>(),
        [
            "U1:A", "U1:VPWR", "U1:Z", "U2:A", "U2:VPWR", "U2:Z", "U3:A", "U3:VPWR", "U3:Z", "in",
            "out3", "vdd"
        ]
    );
    assert_eq!(
        pins.iter().map(|pin| pin.direction).collect::<Vec<_>>(),
        [
            Direction::Input,
            Direction::InOut,
            Direction::Output,
            Direction::Input,
            Direction::InOut,
            Direction::Output,
            Direction::Input,
            Direction::InOut,
            Direction::Output,
            Direction::Input,
            Direction::Output,
            Direction::InOut,
        ]
    );
    // The OBS of the cell and the pin no net connects add no metal.
    assert_eq!(layout.shapes.len(), model().shapes.len());
    // What the LEF states of its electrical values is a warning.
    assert_eq!(
        read.warnings,
        vec![Warning::Omitted {
            statements: 5,
            keywords: vec!["BUSBITCHARS", "DIVIDERCHAR", "RESISTANCE", "CAPACITANCE"],
        }],
        "{:?}",
        read.warnings
    );
    assert!(
        read.warnings[0].to_string().starts_with(
            "5 LEF statements are not modelled, none of them a shape: `BUSBITCHARS`, \
                 `DIVIDERCHAR`, `RESISTANCE`, `CAPACITANCE`"
        ),
        "{}",
        read.warnings[0]
    );
}

#[test]
fn the_fixture_resolves_to_its_nets_and_pins() {
    let read = read();
    let stackup = stackup();
    let nets = read.layout.resolve(&stackup).unwrap();
    assert_eq!(
        nets.nets()
            .iter()
            .map(|net| net.name.as_str())
            .collect::<Vec<_>>(),
        ["in", "mid", "out", "out3", "vdd"]
    );
    for net in nets.nets() {
        assert!(net.given && !net.floating, "{}", net.name);
    }
    let in_net = nets.net("in").unwrap();
    assert_eq!(in_net.regions.len(), 2);
    assert_eq!(in_net.cuts.len(), 1);
    assert_eq!(
        in_net
            .pins()
            .map(|pin| (pin.node_name(), pin.direction))
            .collect::<Vec<_>>(),
        [
            ("U1:A".to_owned(), Direction::Input),
            ("in".to_owned(), Direction::Input)
        ]
    );
    let vdd = nets.net("vdd").unwrap();
    assert_eq!(vdd.cuts.len(), 6);
    assert_eq!(
        vdd.pins()
            .map(|pin| (pin.node_name(), pin.kind.clone(), pin.direction))
            .collect::<Vec<_>>(),
        [
            (
                "U1:VPWR".to_owned(),
                PinKind::Instance {
                    path: vec!["U1".to_owned()]
                },
                Direction::InOut
            ),
            (
                "U2:VPWR".to_owned(),
                PinKind::Instance {
                    path: vec!["U2".to_owned()]
                },
                Direction::InOut
            ),
            (
                "U3:VPWR".to_owned(),
                PinKind::Instance {
                    path: vec!["U3".to_owned()]
                },
                Direction::InOut
            ),
            ("vdd".to_owned(), PinKind::Port, Direction::InOut),
        ]
    );
    // The model by hand resolves to the same nets.
    let by_hand = model().resolve(&stackup).unwrap();
    assert_eq!(by_hand, nets);
}

#[test]
fn the_pipeline_gives_the_same_bytes_from_the_design_as_from_the_model() {
    let stackup = stackup();
    let from_design = bytes(&extract(&read().layout, &stackup, &mesh()));
    let from_model = bytes(&extract(&model(), &stackup, &mesh()));
    assert_eq!(from_design, from_model);
    let spef = &from_design[0];
    assert!(spef.contains("*DESIGN \"top\""), "{spef}");
    for name in ["in", "mid", "out", "out3", "vdd"] {
        assert!(spef.contains(&format!("*D_NET {name} ")), "{spef}");
    }
    // The ports as `*P`, the pins of instances as `*I`, each with its direction.
    assert!(spef.contains("*CONN\n*I U1:A I\n*P in I\n"), "{spef}");
    assert!(spef.contains("*I U1:Z O\n"), "{spef}");
    assert!(spef.contains("*I U1:VPWR B\n"), "{spef}");
    assert!(spef.contains("*P vdd B\n"), "{spef}");
    assert!(spef.contains("*P out3 O\n"), "{spef}");
    assert!(spef.contains("*CAP\n"), "{spef}");
    assert!(spef.contains("*RES\n"), "{spef}");
    // The SPEF names every port and every pin of the instances once, in
    // a connection record of its kind and direction.
    let connections: Vec<(char, &str, char)> = spef
        .lines()
        .filter_map(|line| line.strip_prefix('*'))
        .filter_map(|rest| {
            let mut fields = rest.split_whitespace();
            let kind = fields.next()?.chars().next()?;
            let name = fields.next()?;
            let direction = fields.next()?.chars().next()?;
            Some((kind, name, direction))
        })
        .filter(|(kind, _, _)| *kind == 'I' && false || matches!(kind, 'I' | 'P'))
        .collect();
    let mut names: Vec<(char, &str, char)> = connections.clone();
    names.sort();
    names.dedup();
    assert_eq!(
        names,
        [
            ('I', "U1:A", 'I'),
            ('I', "U1:VPWR", 'B'),
            ('I', "U1:Z", 'O'),
            ('I', "U2:A", 'I'),
            ('I', "U2:VPWR", 'B'),
            ('I', "U2:Z", 'O'),
            ('I', "U3:A", 'I'),
            ('I', "U3:VPWR", 'B'),
            ('I', "U3:Z", 'O'),
            ('P', "in", 'I'),
            ('P', "out3", 'O'),
            ('P', "vdd", 'B'),
        ]
    );
    assert_eq!(connections.len(), names.len(), "{spef}");
    // Repeated extraction gives the same bytes.
    assert_eq!(
        from_design,
        bytes(&extract(&read().layout, &stackup, &mesh()))
    );
}

// Units, layers and orientations.

/// `text` with `from` replaced by `to`, which must be there.
fn with(text: &str, from: &str, to: &str) -> String {
    assert!(text.contains(from), "{from:?} is not in the text");
    text.replace(from, to)
}

/// The design read with `lef`, `cells` and `def` in place of the fixture's.
#[allow(clippy::result_large_err)] // The error is the reader's, by value.
fn read_with(def: &str, lef: &str, cells: &str, stackup: &Stackup) -> Result<Read, Error> {
    let mut library = Library::parse(lef)?;
    library.load_cells(cells)?;
    Design::parse(def, &library)?.read(stackup)
}

#[test]
fn units_follow_the_def_and_layers_the_stackup_names() {
    // A library and a design at 2000 units per micron: the half of every
    // distance in the files is the coordinate in the model.
    let lef = "VERSION 5.8 ;\n\
               UNITS\n  DATABASE MICRONS 2000 ;\nEND UNITS\n\
               LAYER m1\n  TYPE ROUTING ;\n  DIRECTION HORIZONTAL ;\n  PITCH 0.34 ;\n  WIDTH 0.14 ;\n  END m1\n\
               LAYER via1\n  TYPE CUT ;\n  END via1\n\
               LAYER m2\n  TYPE ROUTING ;\n  DIRECTION VERTICAL ;\n  PITCH 0.34 ;\n  WIDTH 0.1 ;\n  END m2\n\
               VIA v\n  DEFAULT\n  LAYER m1 ;\n    RECT -0.1 -0.1 0.1 0.1 ;\n  LAYER via1 ;\n    RECT -0.1 -0.1 0.1 0.1 ;\n\
               LAYER m2 ;\n    RECT -0.1 -0.1 0.1 0.1 ;\nEND v\n\
               END LIBRARY\n";
    let def = "VERSION 5.8 ;\nDESIGN fine ;\nUNITS DISTANCE MICRONS 2000 ;\n\
               NETS 1 ;\n  - a + ROUTED m2 ( 400 4000 ) ( 400 400 ) v ( 2000 400 ) ;\nEND NETS\n\
               END DESIGN\n";
    let library = Library::parse(lef).unwrap();
    assert_eq!(library.dbu_per_micron(), 2000);
    assert_eq!(library.macros().collect::<Vec<_>>(), Vec::<&str>::new());
    let design = Design::parse(def, &library).unwrap();
    assert_eq!(design.dbu_per_micron(), Some(2000));
    let stackup =
        Stackup::from_toml(&with(STACKUP, "cut_width_um = 0.2", "cut_width_um = 0.2")).unwrap();
    let read = design.read(&stackup).unwrap();
    let layout = read.layout;
    assert_eq!(layout.dbu_um, 0.0005);
    // The wire on m2, 0.1 µm wide, reaches half its width past its ends;
    // the via's cut is 0.2 µm, and its enclosures 0.2 µm squares; the
    // wire on m1 is 0.14 µm wide.
    assert_eq!(
        rectangles(&layout, "a", "m2"),
        [(200, 200, 600, 600), (300, 300, 500, 4100)]
    );
    assert_eq!(
        rectangles(&layout, "a", "m1"),
        [(200, 200, 600, 600), (260, 260, 2140, 540)]
    );
    assert_eq!(cuts(&layout), [(400, 400)]);
    assert_eq!(layout.cuts[0].via, 0);
    assert!(read.warnings.is_empty(), "{:?}", read.warnings);
    // The layers are the conductors of the stackup of the same names, in
    // whatever order and with whatever GDS layers the stackup has them.
    assert!(layout
        .shapes
        .iter()
        .all(|shape| ["m1", "m2"].contains(&shape.layer.as_str())));
    // A stackup that names its conductors otherwise resolves no layer.
    let other = Stackup::from_toml(
        &with(
            &with(STACKUP, "name = \"m1\"", "name = \"Met1\""),
            "name = \"m2\"",
            "name = \"Met2\"",
        )
        .replace("lower = \"m1\"", "lower = \"Met1\"")
        .replace("upper = \"m2\"", "upper = \"Met2\""),
    )
    .unwrap();
    let error = design.read(&other).unwrap_err();
    assert_eq!(
        error,
        Error::UnknownLayer {
            layer: "m2".to_owned(),
            at: Place::Wire {
                net: "a".to_owned(),
                layer: "m2".to_owned(),
                at: (400, 4000),
            }
        }
    );
    assert_eq!(
        error.to_string(),
        "the wire of net `a` on `m2` at (400, 4000) is on `m2`, no conductor layer of the stackup"
    );
    // A design at another scale than its library is the parser's.
    let error = Design::parse(&with(def, "MICRONS 2000", "MICRONS 1000"), &library).unwrap_err();
    assert!(matches!(error, Error::Def(_)), "{error}");
    assert!(
        error
            .to_string()
            .contains("DEF UNITS DISTANCE MICRONS 1000 differs from the LEF"),
        "{error}"
    );
    // A design that states no units, and so no coordinate, has no length.
    let bare = Design::parse("VERSION 5.8 ;\nDESIGN bare ;\nEND DESIGN\n", &library).unwrap();
    assert_eq!(bare.dbu_per_micron(), None);
    let error = bare.read(&stackup).unwrap_err();
    assert_eq!(error, Error::NoUnits);
}

#[test]
fn instance_pins_follow_every_orientation() {
    // The pin `A` of BUF, `RECT 0.1 0.3 0.3 0.5` in a cell 1.38 by 1.0:
    // where it lies under each of the eight orientations, at (10000, 5000).
    let expected: [(&str, Rect); 8] = [
        ("N", (10100, 5300, 10300, 5500)),
        ("S", (11080, 5500, 11280, 5700)),
        ("W", (10500, 5100, 10700, 5300)),
        ("E", (10300, 6080, 10500, 6280)),
        ("FN", (11080, 5300, 11280, 5500)),
        ("FS", (10100, 5500, 10300, 5700)),
        ("FW", (10300, 5100, 10500, 5300)),
        ("FE", (10500, 6080, 10700, 6280)),
    ];
    let mut pins = Vec::new();
    for (orientation, rect) in expected {
        let def = format!(
            "VERSION 5.8 ;\nDESIGN o ;\nDIVIDERCHAR \"/\" ;\nUNITS DISTANCE MICRONS 1000 ;\n\
             COMPONENTS 1 ;\n  - U1 BUF + PLACED ( 10000 5000 ) {orientation} ;\nEND COMPONENTS\n\
             NETS 1 ;\n  - a ( U1 A ) ;\nEND NETS\nEND DESIGN\n"
        );
        let read = read_with(&def, LEF, CELLS, &stackup()).unwrap();
        assert_eq!(rectangles(&read.layout, "a", "m1"), [rect], "{orientation}");
        assert_eq!(read.layout.pins.len(), 1, "{orientation}");
        let pin = &read.layout.pins[0];
        assert_eq!(pin.node_name(), "U1:A", "{orientation}");
        assert_eq!(
            (pin.min.x, pin.min.y, pin.max.x, pin.max.y),
            rect,
            "{orientation}"
        );
        pins.push(pin.clone());
    }
    // The same cell, placed eight ways, in one design: every pin once.
    let mut def = String::from(
        "VERSION 5.8 ;\nDESIGN o ;\nDIVIDERCHAR \"/\" ;\nUNITS DISTANCE MICRONS 1000 ;\nCOMPONENTS 8 ;\n",
    );
    let mut nets = String::from("NETS 8 ;\n");
    for (index, (orientation, _)) in expected.iter().enumerate() {
        let x = 10000 + 3000 * index as i64;
        def.push_str(&format!(
            "  - U{index} BUF + PLACED ( {x} 5000 ) {orientation} ;\n"
        ));
        nets.push_str(&format!("  - n{index} ( U{index} A ) ;\n"));
    }
    def.push_str("END COMPONENTS\n");
    def.push_str(&nets);
    def.push_str("END NETS\nEND DESIGN\n");
    let read = read_with(&def, LEF, CELLS, &stackup()).unwrap();
    let mut found: Vec<Pin> = read
        .layout
        .pins
        .iter()
        .map(|pin| Pin {
            kind: PinKind::Instance { path: Vec::new() },
            ..pin.clone()
        })
        .collect();
    for (index, pin) in found.iter_mut().enumerate() {
        pin.min.x -= 3000 * index as i64;
        pin.max.x -= 3000 * index as i64;
    }
    let mut expected: Vec<Pin> = pins
        .iter()
        .map(|pin| Pin {
            kind: PinKind::Instance { path: Vec::new() },
            ..pin.clone()
        })
        .collect();
    let key = |pin: &Pin| (pin.min.x, pin.min.y);
    found.sort_by_key(key);
    expected.sort_by_key(key);
    assert_eq!(found, expected);
}

// Diagnostics.

/// The fixture stackup with a third conductor, `m3`, above `m2`, and
/// with `vias` more via layers than the fixture's one, each `lower` and
/// `upper`.
fn three_toml(vias: &[(&str, &str)]) -> String {
    let mut text = with(
        STACKUP,
        "[[vias]]",
        "[[conductors]]\nname = \"m3\"\ngds_layer = 70\ngds_datatype = 20\nz_bottom_um = 1.8\n\
         thickness_um = 0.3\nsheet_resistance_ohm_per_sq = 0.05\netch_bias_um = 0.0\n\n[[vias]]",
    );
    for (lower, upper) in vias {
        text.push_str(&format!(
            "\n[[vias]]\nlower = \"{lower}\"\nupper = \"{upper}\"\nresistance_per_cut_ohm = 3.0\ncut_width_um = 0.2\n"
        ));
    }
    text
}

/// The library with a routing layer `m3` above `m2`, its cut layer
/// `via2`, and a fixed via `via2_x` from `m2` to `m3`.
fn three_lef() -> String {
    let lef = with(
        LEF,
        "VIA via1_x\n",
        "LAYER via2\n  TYPE CUT ;\n  END via2\nLAYER m3\n  TYPE ROUTING ;\n  DIRECTION HORIZONTAL ;\n  PITCH 0.34 ;\n  WIDTH 0.14 ;\n  END m3\nVIA via1_x\n",
    );
    with(
        &lef,
        "VIARULE via1_gen GENERATE",
        "VIA via2_x\n  LAYER m2 ;\n    RECT -0.2 -0.15 0.2 0.15 ;\n  LAYER via2 ;\n    RECT -0.1 -0.1 0.1 0.1 ;\n  LAYER m3 ;\n    RECT -0.15 -0.2 0.15 0.2 ;\nEND via2_x\nVIARULE via1_gen GENERATE",
    )
}

#[test]
fn an_unresolved_layer_is_refused_by_name() {
    let stackup = stackup();
    let lef = three_lef();
    // A wire on a routing layer the stackup does not have.
    let def = with(
        DEF,
        "+ ROUTED m2 ( 200 2000 ) ( 200 400 ) via1_x ;",
        "+ ROUTED m3 ( 200 2000 ) ( 200 400 ) ;",
    );
    let error = read_with(&def, &lef, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::UnknownLayer {
            layer: "m3".to_owned(),
            at: Place::Wire {
                net: "in".to_owned(),
                layer: "m3".to_owned(),
                at: (200, 2000),
            }
        }
    );
    assert_eq!(
        error.to_string(),
        "the wire of net `in` on `m3` at (200, 2000) is on `m3`, no conductor layer of the stackup"
    );
    // A pin of a cell drawn on a layer the stackup does not have.
    let cells = with(
        CELLS,
        "RECT 0.1 0.3 0.3 0.5 ;",
        "RECT 0.1 0.3 0.3 0.5 ;\n      LAYER m3 ;\n        RECT 0.1 0.3 0.3 0.5 ;",
    );
    let error = read_with(DEF, &lef, &cells, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::UnknownLayer {
            layer: "m3".to_owned(),
            at: Place::Pin {
                pin: "U1:A".to_owned(),
                layer: "m3".to_owned(),
            }
        }
    );
    assert_eq!(
        error.to_string(),
        "a shape of `U1:A` on `m3` is on `m3`, no conductor layer of the stackup"
    );
    // A port drawn on a layer the stackup does not have.
    let def = with(
        DEF,
        "+ LAYER m1 ( -100 -100 ) ( 100 100 )\n    + PLACED ( 8000 600 ) N ;",
        "+ LAYER m3 ( -100 -100 ) ( 100 100 )\n    + PLACED ( 8000 600 ) N ;",
    );
    let error = read_with(&def, &lef, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::UnknownLayer {
            layer: "m3".to_owned(),
            at: Place::Port {
                pin: "out3".to_owned(),
                layer: "m3".to_owned(),
            }
        }
    );
}

#[test]
fn an_unresolved_via_or_rule_is_refused_by_name() {
    let lef = three_lef();
    let def = with(
        DEF,
        "+ ROUTED m2 ( 200 2000 ) ( 200 400 ) via1_x ;",
        "+ ROUTED m2 ( 200 2000 ) ( 200 400 ) via2_x ;",
    );
    let at = Place::Via {
        net: "in".to_owned(),
        via: "via2_x".to_owned(),
        at: (200, 400),
    };
    // The stackup has m3 but no via layer between m2 and m3.
    let three = Stackup::from_toml(&three_toml(&[])).unwrap();
    assert_eq!(three.conductors.len(), 3);
    let error = read_with(&def, &lef, CELLS, &three).unwrap_err();
    assert_eq!(
        error,
        Error::UnknownVia {
            lower: "m2".to_owned(),
            upper: "m3".to_owned(),
            at: at.clone(),
        }
    );
    assert_eq!(
        error.to_string(),
        "via `via2_x` of net `in` at (200, 400) joins `m2` and `m3`, which is no via layer of the stackup"
    );
    // Two via layers for the pair, in either order: the stackup is to hold one.
    let pair = Stackup::from_toml(&three_toml(&[("m2", "m3"), ("m3", "m2")])).unwrap();
    assert_eq!(pair.vias.len(), 3);
    let error = read_with(&def, &lef, CELLS, &pair).unwrap_err();
    assert_eq!(
        error,
        Error::AmbiguousVia {
            candidates: vec!["m2-m3".to_owned(), "m3-m2".to_owned()].into_boxed_slice(),
            at: at.clone(),
        }
    );
    assert_eq!(
        error.to_string(),
        "via `via2_x` of net `in` at (200, 400) joins two conductors with 2 via layers of the \
         stackup between them, `m2-m3`, `m3-m2`: the stackup is to hold one"
    );
    // One via layer for the pair, found whichever way round it is written.
    // One via layer for the pair, found whichever way round it is written:
    // the cut is a cut of that via layer, and the enclosures are metal.
    let one = Stackup::from_toml(&three_toml(&[("m3", "m2")])).unwrap();
    let read = read_with(&def, &lef, CELLS, &one).unwrap();
    assert_eq!(read.layout.cuts.len(), 11);
    let cut = read
        .layout
        .cuts
        .iter()
        .find(|cut| cut.centre == Point::new(200, 400))
        .unwrap();
    assert_eq!(cut.via, 1);
    assert_eq!(rectangles(&read.layout, "in", "m3"), [(50, 200, 350, 600)]);
    assert_eq!(
        rectangles(&read.layout, "in", "m2"),
        [
            (0, 250, 400, 550),
            (100, 1900, 300, 2100),
            (130, 330, 270, 2070)
        ]
    );
    // A via on a wire that is on neither of its layers leads on to nothing.
    let def = with(
        DEF,
        "+ ROUTED m2 ( 200 2000 ) ( 200 400 ) via1_x ;",
        "+ ROUTED m1 ( 200 2000 ) ( 200 400 ) via2_x ;",
    );
    let error = read_with(&def, &lef, CELLS, &three).unwrap_err();
    assert_eq!(
        error,
        Error::Unsupported {
            what: "a via that does not lead on from the layer of its wire",
            at: at.clone(),
        }
    );
    assert_eq!(
        error.to_string(),
        "via `via2_x` of net `in` at (200, 400) is a via that does not lead on from the layer of \
         its wire, outside the subset read"
    );

    // A taper rule the DEF does not define.
    let stackup = stackup();
    let def = with(DEF, "TAPERRULE wide", "TAPERRULE none");
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::UnknownRule {
            rule: "none".to_owned(),
            net: "out3".to_owned(),
            layer: "m1".to_owned(),
        }
    );
    assert_eq!(
        error.to_string(),
        "net `out3` routes on `m1` under nondefault rule `none`, which the DEF does not define"
    );
    // The net's own rule.
    let def = with(
        &with(DEF, "+ NONDEFAULTRULE wide", "+ NONDEFAULTRULE missing"),
        "TAPER ( 5000 1200 )",
        "TAPERRULE missing ( 5000 1200 )",
    );
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::UnknownRule {
            rule: "missing".to_owned(),
            net: "mid".to_owned(),
            layer: "m1".to_owned(),
        }
    );
    // A rule with no entry for the layer of the wire: the layer's default
    // width and extension stand. The rule of the fixture covers m1 alone;
    // made to cover m2 alone, every wire under it on m1 is at the default.
    let def = with(
        DEF,
        "+ LAYER m1 WIDTH 300 WIREEXT 100\n    ;",
        "+ LAYER m2 WIDTH 200 WIREEXT 100\n    ;",
    );
    let read = read_with(&def, LEF, CELLS, &stackup).unwrap();
    assert_eq!(
        rectangles(&read.layout, "mid", "m1"),
        [
            (3500, 1080, 3700, 1280),
            (3530, 1130, 5070, 1270),
            (4930, 1130, 6270, 1270),
            (6000, 450, 6400, 750),
            (6000, 1050, 6400, 1350),
            (6100, 500, 6300, 700),
        ]
    );
    assert_eq!(
        rectangles(&read.layout, "out3", "m1"),
        [
            (7080, 500, 7280, 700),
            (7110, 530, 7670, 670),
            (7530, 530, 8070, 670),
            (7900, 500, 8100, 700),
        ]
    );
}

#[test]
fn a_construct_outside_the_subset_is_refused_by_name() {
    let stackup = stackup();
    // A wire that is neither horizontal nor vertical.
    let def = with(
        DEF,
        "+ ROUTED m1 ( 1180 450 ) ( 2600 450 300 )",
        "+ ROUTED m1 ( 1180 450 ) ( 1500 770 )",
    );
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::Unsupported {
            what: "a wire that is not horizontal or vertical",
            at: Place::Wire {
                net: "out".to_owned(),
                layer: "m1".to_owned(),
                at: (1180, 450),
            },
        }
    );
    assert_eq!(
        error.to_string(),
        "the wire of net `out` on `m1` at (1180, 450) is a wire that is not horizontal or \
         vertical, outside the subset read"
    );
    // A special wire without its width.
    let def = with(
        DEF,
        "+ ROUTED m1 300 ( 200 850 ) ( 2600 850 ) vgen",
        "+ ROUTED m1 ( 200 850 ) ( 2600 850 ) vgen",
    );
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::Unsupported {
            what: "a special wire that states no width",
            at: Place::Wire {
                net: "vdd".to_owned(),
                layer: "m1".to_owned(),
                at: (2600, 850),
            },
        }
    );
    // A wire of one point with extensions of its own.
    let def = with(
        DEF,
        "+ ROUTED m2 ( 200 2000 ) ( 200 400 ) via1_x ;",
        "+ ROUTED m2 ( 200 2000 ) ( 200 2000 300 ) ;",
    );
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::Unsupported {
            what: "a wire of one point with extensions of its own",
            at: Place::Wire {
                net: "in".to_owned(),
                layer: "m2".to_owned(),
                at: (200, 2000),
            },
        }
    );
    // A wire on a masterslice layer, which has no width.
    let lef = with(
        LEF,
        "LAYER via1\n",
        "LAYER ms1\n  TYPE MASTERSLICE ;\n  END ms1\nLAYER via1\n",
    );
    let def = with(
        DEF,
        "+ ROUTED m1 ( 1180 450 ) ( 2600 450 300 )",
        "+ ROUTED ms1 ( 1180 450 ) ( 2600 450 )",
    );
    let error = read_with(&def, &lef, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::Unsupported {
            what: "a wire on a layer that is not a routing layer",
            at: Place::Wire {
                net: "out".to_owned(),
                layer: "ms1".to_owned(),
                at: (2600, 450),
            },
        }
    );
    // A polygon cut of a LEF via.
    let lef = with(
        LEF,
        "  LAYER via1 ;\n    RECT -0.1 -0.1 0.1 0.1 ;\n  LAYER m2 ;",
        "  LAYER via1 ;\n    POLYGON -0.1 -0.1 0.1 -0.1 0.1 0.1 -0.1 0.1 ;\n  LAYER m2 ;",
    );
    let error = read_with(DEF, &lef, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::Unsupported {
            what: "a polygon cut",
            at: Place::Via {
                net: "in".to_owned(),
                via: "via1_x".to_owned(),
                at: (200, 400),
            },
        }
    );
    assert_eq!(
        error.to_string(),
        "via `via1_x` of net `in` at (200, 400) is a polygon cut, outside the subset read"
    );
    // A polygon cut of a DEF via.
    let def = with(
        DEF,
        "+ RECT via1 ( -100 -100 ) ( 100 100 )\n    + RECT m2",
        "+ POLYGON via1 ( -100 -100 ) ( 100 -100 ) ( 100 100 ) ( -100 100 )\n    + RECT m2",
    );
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::Unsupported {
            what: "a polygon cut",
            at: Place::Via {
                net: "mid".to_owned(),
                via: "via1_y".to_owned(),
                at: (6200, 1200),
            },
        }
    );
    // A cut pattern, an empty or vast cut array, a cut of no size, and an
    // array with no centre on the grid, in a generated via.
    let at = Place::Via {
        net: "vdd".to_owned(),
        via: "vgen".to_owned(),
        at: (2600, 850),
    };
    for (from, to, what) in [
        (
            "+ ROWCOL 1 2\n    ;",
            "+ ROWCOL 1 2\n    + PATTERN 2_F_1_D\n    ;",
            "a via with a cut pattern",
        ),
        (
            "+ ROWCOL 1 2\n    ;",
            "+ ROWCOL 65 65\n    ;",
            "a via with a cut array beyond 4096 cuts",
        ),
        (
            "+ CUTSIZE 200 200",
            "+ CUTSIZE 0 200",
            "a via with a cut of no size",
        ),
        (
            "+ CUTSPACING 300 300",
            "+ CUTSPACING 301 300",
            "a via whose cut array has no centre on the database grid",
        ),
    ] {
        let def = with(DEF, from, to);
        let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
        assert_eq!(
            error,
            Error::Unsupported {
                what,
                at: at.clone(),
            },
            "{to}"
        );
    }
    // A port of a pin that states no placement.
    let def = with(
        DEF,
        "+ LAYER m1 ( -100 -100 ) ( 100 100 )\n    + PLACED ( 8000 600 ) N ;",
        "+ LAYER m1 ( -100 -100 ) ( 100 100 ) ;",
    );
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::Unsupported {
            what: "a port of a pin that states no placement",
            at: Place::Port {
                pin: "out3".to_owned(),
                layer: "m1".to_owned(),
            },
        }
    );
}

#[test]
fn an_unresolved_pin_is_refused_by_name() {
    let stackup = stackup();
    let unknown = |component: &str, pin: &str, net: &str, why: &'static str| Error::UnknownPin {
        component: component.to_owned(),
        pin: pin.to_owned(),
        net: net.to_owned(),
        why,
    };
    // A component the design does not have.
    let def = with(DEF, "- in ( PIN in ) ( U1 A )", "- in ( PIN in ) ( U9 A )");
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        unknown("U9", "A", "in", "the design has no such component")
    );
    assert_eq!(
        error.to_string(),
        "net `in` connects pin `A` of component `U9`, but the design has no such component"
    );
    // A pin the cell does not have.
    let def = with(DEF, "- in ( PIN in ) ( U1 A )", "- in ( PIN in ) ( U1 Q )");
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        unknown("U1", "Q", "in", "its cell has no pin of that name")
    );
    // A component that is not placed.
    let def = with(
        DEF,
        "- U1 BUF + PLACED ( 0 0 ) N ;",
        "- U1 BUF + UNPLACED ;",
    );
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        unknown("U1", "A", "in", "the component is not placed")
    );
    // A cell that declares no size.
    let cells = with(CELLS, "  SIZE 1.38 BY 1.0 ;\n", "");
    let error = read_with(DEF, LEF, &cells, &stackup).unwrap_err();
    assert_eq!(error, unknown("U1", "A", "in", "its cell declares no SIZE"));
    // A pin with no rectangle for its terminal.
    let cells = with(
        CELLS,
        "LAYER m1 ;\n        RECT 0.1 0.3 0.3 0.5 ;\n      END\n  END A",
        "LAYER m1 ;\n        POLYGON 0.1 0.3 0.3 0.3 0.3 0.5 0.1 0.5 ;\n      END\n  END A",
    );
    let error = read_with(DEF, LEF, &cells, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::PinWithoutRectangle {
            pin: "U1:A".to_owned()
        }
    );
    assert_eq!(
        error.to_string(),
        "pin `U1:A` has no rectangle for its terminal: a polygon is metal alone"
    );
    let def = with(
        DEF,
        "+ LAYER m1 ( -100 -100 ) ( 100 100 )\n    + PLACED ( 8000 600 ) N ;",
        "+ POLYGON m1 ( -100 -100 ) ( 100 -100 ) ( 100 100 ) ( -100 100 )\n    + PLACED ( 8000 600 ) N ;",
    );
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::PinWithoutRectangle {
            pin: "out3".to_owned()
        }
    );
}

#[test]
fn routed_wire_endpoints_obey_the_coordinate_limit() {
    let stackup = stackup();
    let wire = |(x0, y0): (i64, i64), (x1, y1): (i64, i64)| {
        format!(
            "VERSION 5.8 ;\nDESIGN bounds ;\nUNITS DISTANCE MICRONS 1000 ;\n\
             NETS 1 ;\n  - a + ROUTED m1 ( {x0} {y0} 0 ) ( {x1} {y1} 0 ) ;\nEND NETS\nEND DESIGN\n"
        )
    };
    let limit = 1_i64 << 40;
    let read = read_with(&wire((-limit, 0), (limit, 0)), LEF, CELLS, &stackup).unwrap();
    assert_eq!(
        rectangles(&read.layout, "a", "m1"),
        [(-limit, -70, limit, 70)]
    );

    let left = (i64::MIN, 0);
    let top = (0, i64::MAX);
    let outside = (limit + 1, 0);
    for (from, to, at, value) in [
        (left, (1, 0), left, -i128::from(i64::MIN)),
        ((0, -1), top, top, i128::from(i64::MAX)),
        ((0, 0), outside, outside, i128::from(limit + 1)),
    ] {
        assert_eq!(
            read_with(&wire(from, to), LEF, CELLS, &stackup).unwrap_err(),
            Error::Coordinate {
                value,
                at: Place::Wire {
                    net: "a".to_owned(),
                    layer: "m1".to_owned(),
                    at,
                },
            }
        );
    }
}

#[test]
fn geometry_the_grid_cannot_hold_is_refused_by_name() {
    // A width odd in database units: 0.071 µm is 71 units.
    let lef = with(
        LEF,
        "WIDTH 0.14 ;\n  SPACING 0.16 ;\n  RESISTANCE",
        "WIDTH 0.071 ;\n  SPACING 0.16 ;\n  RESISTANCE",
    );
    let error = read_with(DEF, &lef, CELLS, &stackup()).unwrap_err();
    assert_eq!(
        error,
        Error::OddWireWidth {
            net: "out".to_owned(),
            layer: "m1".to_owned(),
            width: 71,
        }
    );
    assert_eq!(
        error.to_string(),
        "net `out` routes on `m1` at a width of 71 database units, odd: half of it is no database \
         point"
    );
    // A special wire of width 0.
    let def = with(
        DEF,
        "+ ROUTED m1 300 ( 200 850 ) ( 2600 850 ) vgen",
        "+ ROUTED m1 0 ( 200 850 ) ( 2600 850 ) vgen",
    );
    let error = read_with(&def, LEF, CELLS, &stackup()).unwrap_err();
    assert_eq!(
        error,
        Error::NonPositiveWireWidth {
            net: "vdd".to_owned(),
            layer: "m1".to_owned(),
            width: 0,
        }
    );
    // A cut of another size than the via layer's.
    let narrow =
        Stackup::from_toml(&with(STACKUP, "cut_width_um = 0.2", "cut_width_um = 0.15")).unwrap();
    let error = read_with(DEF, LEF, CELLS, &narrow).unwrap_err();
    assert_eq!(
        error,
        Error::CutFootprint {
            via: "m1-m2".to_owned(),
            cut_width_um: 0.15,
            found: (200, 200),
            at: Place::Via {
                net: "in".to_owned(),
                via: "via1_x".to_owned(),
                at: (200, 400),
            },
        }
    );
    assert_eq!(
        error.to_string(),
        "via `via1_x` of net `in` at (200, 400) has a cut of 200 by 200 database units, not the \
         square of 0.15 micrometres of via layer `m1-m2`"
    );
    // A rectangular cut.
    let def = with(
        DEF,
        "+ RECT via1 ( -100 -100 ) ( 100 100 )\n    + RECT m2",
        "+ RECT via1 ( -100 -100 ) ( 150 100 )\n    + RECT m2",
    );
    let error = read_with(&def, LEF, CELLS, &stackup()).unwrap_err();
    assert_eq!(
        error,
        Error::CutFootprint {
            via: "m1-m2".to_owned(),
            cut_width_um: 0.2,
            found: (250, 200),
            at: Place::Via {
                net: "mid".to_owned(),
                via: "via1_y".to_owned(),
                at: (6200, 1200),
            },
        }
    );
    // A cut whose centre is no database point: an odd cut width in the
    // stackup, matched by an odd cut in the DEF.
    let odd =
        Stackup::from_toml(&with(STACKUP, "cut_width_um = 0.2", "cut_width_um = 0.199")).unwrap();
    let def = "VERSION 5.8 ;\nDESIGN odd ;\nUNITS DISTANCE MICRONS 1000 ;\n\
               VIAS 1 ;\n  - v + RECT m1 ( -200 -150 ) ( 200 150 ) + RECT via1 ( -100 -100 ) ( 99 99 )\n\
               + RECT m2 ( -150 -200 ) ( 150 200 ) ;\nEND VIAS\n\
               NETS 1 ;\n  - a + ROUTED m2 ( 0 2000 ) ( 0 0 ) v ;\nEND NETS\nEND DESIGN\n";
    let error = read_with(def, LEF, CELLS, &odd).unwrap_err();
    assert_eq!(
        error,
        Error::HalfUnitCut {
            at: Place::Via {
                net: "a".to_owned(),
                via: "v".to_owned(),
                at: (0, 0),
            },
        }
    );
    assert_eq!(
        error.to_string(),
        "via `v` of net `a` at (0, 0) has a cut whose centre is no database point"
    );
    // The same via at an even size is a cut of the fixture's stackup.
    let def = with(def, "( 99 99 )", "( 100 100 )");
    let read = read_with(&def, LEF, CELLS, &stackup()).unwrap();
    assert_eq!(cuts(&read.layout), [(0, 0)]);
    // A coordinate beyond the limit.
    let def = with(
        DEF,
        "+ PLACED ( 8000 600 ) N ;",
        "+ PLACED ( 9000000000000 600 ) N ;",
    );
    let error = read_with(&def, LEF, CELLS, &stackup()).unwrap_err();
    assert_eq!(
        error,
        Error::Coordinate {
            value: 8999999999900,
            at: Place::Port {
                pin: "out3".to_owned(),
                layer: "m1".to_owned(),
            },
        }
    );
    assert_eq!(
        error.to_string(),
        "a shape of pin `out3` on `m1` has a coordinate of magnitude 8999999999900, beyond the 2^40 \
         limit"
    );
    // A file that is not well-formed carries the parser's diagnostic.
    let error = Library::parse("VERSION 5.8 ;\n").unwrap_err();
    assert!(matches!(error, Error::Lef(_)), "{error}");
    assert!(
        error
            .to_string()
            .starts_with("the LEF library cannot be read: expected END LIBRARY at bytes"),
        "{error}"
    );
    let library = library();
    let error = Design::parse(&with(DEF, "U1 BUF", "U1 NOPE"), &library).unwrap_err();
    assert!(matches!(error, Error::Def(_)), "{error}");
    assert!(
        error
            .to_string()
            .starts_with("the DEF design cannot be read: component U1 uses unknown macro NOPE"),
        "{error}"
    );
    let error = Library::parse(LEF).unwrap().load_cells(LEF).unwrap_err();
    assert!(matches!(error, Error::Lef(_)), "{error}");
}

#[test]
fn what_is_left_out_is_listed() {
    // A pin with no shape, and a connection to a pin `PINS` does not
    // define, are warnings; a wildcard connection is every component.
    let def = with(
        DEF,
        "PINS 3 ;",
        "PINS 4 ;\n  - spare + NET vdd + SPECIAL + USE POWER ;",
    );
    let def = with(
        &def,
        "- in ( PIN in ) ( U1 A )",
        "- in ( PIN in ) ( PIN ghost ) ( * A )",
    );
    let read = read_with(&def, LEF, CELLS, &stackup()).unwrap();
    let mut warnings: Vec<String> = read.warnings.iter().map(ToString::to_string).collect();
    warnings.sort();
    assert_eq!(
        warnings,
        [
            "5 LEF statements are not modelled, none of them a shape: `BUSBITCHARS`, `DIVIDERCHAR`, `RESISTANCE`, `CAPACITANCE`; the electrical values come from the stackup",
            "net `in` connects pin `ghost`, which `PINS` does not define",
            "pin `spare` of net `vdd` has no shape: it adds no metal",
        ]
    );
    assert!(read.warnings.contains(&Warning::PortWithoutGeometry {
        pin: "spare".to_owned(),
        net: "vdd".to_owned()
    }));
    assert!(read.warnings.contains(&Warning::NoPort {
        net: "in".to_owned(),
        pin: "ghost".to_owned()
    }));
    // `( * A )` is the pin `A` of every component whose cell has it and
    // no net names outright: U2 and U3 have their `A` under other nets,
    // so U1 alone is read, once.
    assert_eq!(
        rectangles(&read.layout, "in", "m1"),
        [(0, 250, 400, 550), (100, 300, 300, 500)]
    );
    let mut names: Vec<String> = read.layout.pins.iter().map(Pin::node_name).collect();
    names.sort();
    assert_eq!(
        names,
        [
            "U1:A", "U1:VPWR", "U1:Z", "U2:A", "U2:VPWR", "U2:Z", "U3:A", "U3:VPWR", "U3:Z", "in",
            "out3", "vdd"
        ]
    );
    // A wildcard on a net of its own takes every component.
    let def = with(DEF, "NETS 4 ;", "NETS 5 ;\n  - all ( * VGND ) ;");
    let read = read_with(&def, LEF, CELLS, &stackup()).unwrap();
    assert_eq!(
        rectangles(&read.layout, "all", "m1"),
        [
            (500, 800, 900, 900),
            (3100, 500, 3200, 900),
            (6500, 100, 6900, 200)
        ]
    );
    assert_eq!(
        read.layout
            .pins
            .iter()
            .filter(|pin| pin.name == "VGND")
            .map(Pin::node_name)
            .collect::<Vec<_>>(),
        ["U1:VGND", "U2:VGND", "U3:VGND"]
    );
    // A component pin under two nets is a short, which the model reports.
    let def = with(
        DEF,
        "- out ( U1 Z ) ( U2 A )",
        "- out ( U1 Z ) ( U2 A ) ( U1 A )",
    );
    let read = read_with(&def, LEF, CELLS, &stackup()).unwrap();
    assert_eq!(
        read.layout
            .pins
            .iter()
            .filter(|pin| pin.node_name() == "U1:A")
            .count(),
        1
    );
    let error = read.layout.resolve(&stackup()).unwrap_err();
    assert_eq!(
        error,
        pex::layout::Error::Short {
            first: "in".to_owned(),
            second: "out".to_owned()
        }
    );
}

// The network of the fixture.

#[test]
fn the_network_holds_the_invariants_before_and_after_reduction() {
    let stackup = stackup();
    let layout = read().layout;
    let full = extract(&layout, &stackup, &mesh());
    let mut threshold = mesh();
    threshold.threshold_s = 1e-16;
    let reduced = extract(&layout, &stackup, &threshold);
    assert_eq!(full.summary.nets.len(), 5);
    // Every connection of the SPEF file: three ports and nine pins.
    assert_eq!(full.summary.port_count, 12);
    assert_eq!(
        reduced.summary.reduction.nodes_before,
        full.summary.reduction.nodes_before
    );
    assert!(reduced.summary.reduction.nodes_after < full.summary.reduction.nodes_before);
    // Reciprocity, passivity, non-negative branch values and direct-current
    // conservation, before and after reduction.
    for extracted in [&full, &reduced] {
        network::check(&extracted.network);
        for net in &extracted.summary.nets {
            let count = extracted
                .network
                .nodes()
                .iter()
                .filter(|node| {
                    node.name.starts_with(&format!("{}:", net.name))
                        || net.pins.contains(&node.name)
                })
                .count();
            assert_eq!(count, net.nodes, "{}", net.name);
        }
    }
    // Every pin is a kept node in both, and at direct current the pins
    // draw the same before and after: the Schur complements of the
    // twelve pins over every other node agree.
    let pins: Vec<String> = full
        .summary
        .nets
        .iter()
        .flat_map(|net| net.pins.iter().cloned())
        .collect();
    assert_eq!(pins.len(), 12);
    let indexes = |network: &pex::reduce::Network| {
        pins.iter()
            .map(|pin| network::index(network, pin))
            .collect::<Vec<_>>()
    };
    let before = schur(&full.network, &indexes(&full.network));
    let after = schur(&reduced.network, &indexes(&reduced.network));
    let n = pins.len();
    let scale = before.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
    assert!(scale > 0.0);
    let net_of = |pin: &str| {
        full.summary
            .nets
            .iter()
            .find(|net| net.pins.iter().any(|p| p == pin))
            .unwrap_or_else(|| panic!("no net of {pin}"))
            .name
            .clone()
    };
    for r in 0..n {
        // A passive, reciprocal block at the pins: a non-negative
        // diagonal, no positive off-diagonal entry, equal reciprocals.
        assert!(before[r][r] >= 0.0, "{r}: {}", before[r][r]);
        for c in 0..n {
            assert!(close(before[r][c], before[c][r], 1e-12), "({r}, {c})");
            if r != c {
                assert!(before[r][c] <= 1e-12 * scale, "({r}, {c}) {}", before[r][c]);
            }
            assert!(
                close(after[r][c], before[r][c], 1e-9),
                "({r}, {c}): {} against {}",
                after[r][c],
                before[r][c]
            );
            // No direct-current path joins two nets.
            if net_of(&pins[r]) != net_of(&pins[c]) {
                assert!(
                    before[r][c].abs() <= 1e-9 * scale,
                    "({r}, {c}): {} and {}",
                    before[r][c],
                    net_of(&pins[c])
                );
            }
        }
        // Nor reaches ground: the row sums to nothing.
        assert!(
            before[r].iter().sum::<f64>().abs() <= 1e-9 * scale,
            "row {r}"
        );
    }
    // The capacitance matrix of each network sums to the capacitance of
    // the summary, before and after, and to the same total.
    let c_before = capacitance(&full.network);
    let c_after = capacitance(&reduced.network);
    let sum = |m: &[Vec<f64>]| m.iter().flatten().sum::<f64>();
    // The row sums of the Maxwell matrix: the capacitance to ground of
    // the summary, which a SPEF file totals with the couplings.
    let total = |extracted: &Extraction| {
        extracted
            .summary
            .nets
            .iter()
            .map(|net| net.ground_capacitance_f)
            .sum::<f64>()
    };
    assert!(close(sum(&c_before), total(&full), 1e-12));
    assert!(close(sum(&c_after), total(&reduced), 1e-12));
    assert!(close(sum(&c_after), sum(&c_before), 1e-9));
    // The SPEF and the summary are byte for byte the same on a second run.
    let again = extract(&layout, &stackup, &mesh());
    assert_eq!(full.spef().unwrap(), again.spef().unwrap());
    assert_eq!(full.json().unwrap(), again.json().unwrap());
}

// OpenSTA.

/// The Liberty of the fixture's cell: `BUF`, its input `A`, its output
/// `Z` with one arc, and its supply `VPWR`.
fn liberty() -> String {
    let mut text = String::from(
        "library (demo) {\n\
         \x20 technology (cmos);\n\
         \x20 delay_model : table_lookup;\n\
         \x20 time_unit : \"1ns\";\n\
         \x20 capacitive_load_unit (1, fF);\n\
         \x20 voltage_unit : \"1V\";\n\
         \x20 current_unit : \"1mA\";\n\
         \x20 operating_conditions (typical) {\n\
         \x20   process : 1;\n\
         \x20   voltage : 1;\n\
         \x20   temperature : 25;\n\
         \x20 }\n\
         \x20 default_operating_conditions : typical;\n\
         \x20 lu_table_template (timing_1x1) {\n\
         \x20   variable_1 : input_net_transition;\n\
         \x20   index_1 (\"0.0\");\n\
         \x20 }\n\
         \x20 cell (BUF) {\n\
         \x20   area : 1.38;\n\
         \x20   pin (A) {\n\
         \x20     direction : input;\n\
         \x20     capacitance : 0.5;\n\
         \x20   }\n\
         \x20   pin (Z) {\n\
         \x20     direction : output;\n\
         \x20     function : \"A\";\n\
         \x20     timing () {\n\
         \x20       related_pin : \"A\";\n\
         \x20       timing_sense : positive_unate;\n\
         \x20       timing_type : combinational;\n",
    );
    for arc in [
        "cell_rise",
        "cell_fall",
        "rise_transition",
        "fall_transition",
    ] {
        text.push_str(&format!(
            "       {arc} (timing_1x1) {{\n\
             \x20         index_1 (\"0.0\");\n\
             \x20         values (\"0.05\");\n\
             \x20       }}\n"
        ));
    }
    text.push_str(
        "     }\n\
         \x20   }\n\
         \x20   pin (VPWR) {\n\
         \x20     direction : inout;\n\
         \x20     capacitance : 0.0;\n\
         \x20   }\n\
         \x20 }\n\
         }\n",
    );
    text
}

/// The Verilog of the fixture: the three cells, their nets and ports.
const VERILOG: &str = "module top (in, out3, vdd);\n\
                       \x20 input in;\n\
                       \x20 output out3;\n\
                       \x20 inout vdd;\n\
                       \x20 wire out;\n\
                       \x20 wire mid;\n\
                       \x20 BUF U1 (.A(in), .Z(out), .VPWR(vdd));\n\
                       \x20 BUF U2 (.A(out), .Z(mid), .VPWR(vdd));\n\
                       \x20 BUF U3 (.A(mid), .Z(out3), .VPWR(vdd));\n\
                       endmodule\n";

/// The Tcl script: the library and the design, the SPEF file, and every
/// net reported at nine digits.
fn tcl() -> String {
    let mut script = String::from(
        "read_lef routed.lef\n\
         read_lef routed-cells.lef\n\
         read_liberty buf.lib\n\
         read_verilog top.v\n\
         link_design top\n\
         read_spef top.spef\n",
    );
    for name in ["in", "out", "mid", "out3", "vdd"] {
        script.push_str(&format!("report_net -digits 9 {name}\n"));
    }
    script
}

/// Checks the output of an OpenSTA run: a version on the first line, no
/// warning or error, a report for every net with its pins, and the wire
/// capacitance of each within `1e-6` relative of the total of its block.
fn check_capture(capture: &str, summary: &pex::pipeline::Summary) {
    let mut lines = capture.lines();
    let version = lines.next().expect("a version on the first line");
    assert!(!version.is_empty() && !version.contains(' '), "no version");
    for line in lines {
        assert!(
            !(line.contains("[WARNING") || line.contains("[ERROR")),
            "OpenSTA reported:\n{capture}"
        );
    }
    let lines: Vec<&str> = capture.lines().collect();
    assert_eq!(
        lines.iter().filter(|line| line.starts_with("Net ")).count(),
        summary.nets.len(),
        "{capture}"
    );
    for net in &summary.nets {
        let start = lines
            .iter()
            .position(|line| *line == format!("Net {}", net.name))
            .unwrap_or_else(|| panic!("no report for net {} in:\n{capture}", net.name));
        let report = lines[start + 1..]
            .iter()
            .take_while(|line| !line.starts_with("Net "))
            .copied()
            .collect::<Vec<_>>()
            .join("\n");
        assert!(
            report.contains(&format!("Number of pins: {}", net.pins.len())),
            "net {} with {} pins:\n{report}",
            net.name,
            net.pins.len()
        );
        for pin in &net.pins {
            let name = pin.replace(':', "/");
            assert!(report.contains(&name), "net {name}: {pin} in:\n{report}");
        }
        let wire = lines[start + 1..]
            .iter()
            .find_map(|line| line.trim().strip_prefix("Wire capacitance: "))
            .unwrap_or_else(|| panic!("no wire capacitance for {} in:\n{capture}", net.name));
        let actual: f64 = wire.parse().unwrap();
        // The total capacitance as a SPEF file totals a block: to ground,
        // and to each other net at its full value.
        let total = net.ground_capacitance_f + net.coupling_capacitance_f.values().sum::<f64>();
        assert!(
            (actual - total * 1e15).abs() <= 1e-6 * total * 1e15,
            "net {}: OpenSTA reads {actual} for {}",
            net.name,
            total * 1e15
        );
    }
}

#[test]
fn the_committed_opensta_capture_is_clean() {
    let stackup = stackup();
    let extracted = extract(&read().layout, &stackup, &mesh());
    check_capture(
        include_str!("fixtures/opensta-def-spef.txt"),
        &extracted.summary,
    );
}

#[test]
fn opensta_annotates_every_net_of_the_spef_file() {
    let Some(version) = openroad_version() else {
        eprintln!("skipped: openroad is not on PATH");
        return;
    };
    let stackup = stackup();
    let extracted = extract(&read().layout, &stackup, &mesh());
    let spef = extracted.spef().unwrap();
    // OpenSTA links no pin of `USE POWER` to a Verilog netlist, so the
    // supply pin of the cell is `USE SIGNAL` for the check; the SPEF file
    // does not depend on it.
    let cells = with(CELLS, "USE POWER ;", "USE SIGNAL ;");
    let liberty = liberty();
    let output = openroad_output(
        &[
            ("routed.lef", LEF),
            ("routed-cells.lef", &cells),
            ("buf.lib", &liberty),
            ("top.v", VERILOG),
            ("top.spef", &spef),
        ],
        &tcl(),
    );
    let capture = format!("{version}\n{output}");
    check_capture(&capture, &extracted.summary);
    if let Some(path) = std::env::var_os("PEX_DEF_SPEF_CAPTURE") {
        fs::write(path, &capture).unwrap();
    }
    let committed = include_str!("fixtures/opensta-def-spef.txt");
    let committed_version = committed.lines().next().unwrap();
    if version == committed_version {
        assert_eq!(capture, committed);
    } else {
        eprintln!("openroad {version} is not the committed {committed_version}: the live capture is not compared");
    }
}

// The command.

impl Directory {
    /// A directory with the fixture's files and its stackup in TOML and
    /// JSON, a JSON layout and a GDSII stream.
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("pex-def-{tag}-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("routed.lef"), LEF).unwrap();
        fs::write(dir.join("routed-cells.lef"), CELLS).unwrap();
        fs::write(dir.join("routed.def"), DEF).unwrap();
        fs::write(dir.join("stackup.toml"), STACKUP).unwrap();
        fs::write(dir.join("stackup.json"), "{ \"dielectrics\": [], \"conductors\": [\
            { \"name\": \"m1\", \"gds_layer\": 68, \"gds_datatype\": 20, \"z_bottom_um\": 0.2, \"thickness_um\": 0.3, \
              \"sheet_resistance_ohm_per_sq\": 0.1, \"etch_bias_um\": 0.0 }, \
            { \"name\": \"m2\", \"gds_layer\": 69, \"gds_datatype\": 20, \"z_bottom_um\": 1.0, \"thickness_um\": 0.3, \
              \"sheet_resistance_ohm_per_sq\": 0.05, \"etch_bias_um\": 0.0 }], \
            \"vias\": [ { \"lower\": \"m1\", \"upper\": \"m2\", \"resistance_per_cut_ohm\": 2.0, \"cut_width_um\": 0.2 } ] }").unwrap();
        fs::write(
            dir.join("layout.json"),
            "{ \"dbu_um\": 0.001, \"shapes\": [] }",
        )
        .unwrap();
        fs::write(dir.join("wires.gds"), include_bytes!("fixtures/wires.gds")).unwrap();
        fs::write(dir.join("m1-only.json"), "{ \"dielectrics\": [], \"conductors\": [\
            { \"name\": \"m1\", \"gds_layer\": 68, \"gds_datatype\": 20, \"z_bottom_um\": 0.2, \"thickness_um\": 0.3, \
              \"sheet_resistance_ohm_per_sq\": 0.1, \"etch_bias_um\": 0.0 }], \"vias\": [] }").unwrap();
        Self(dir)
    }
}

const MESH: &[&str] = &[
    "--epsilon-r",
    "3.9",
    "--max-edge",
    "0.2",
    "--max-cell",
    "1000",
];

#[test]
fn the_command_reads_a_design_with_its_library() {
    let dir = Directory::new("cli");
    let stackup = stackup();
    let mut options = mesh();
    options.design = "routed".to_owned();
    let expected = bytes(&extract(&read().layout, &stackup, &options));
    let run = |layout: &str, more: &[&str]| {
        let mut args = vec!["--layout", layout, "--stackup", "stackup.toml"];
        args.extend_from_slice(more);
        args.extend_from_slice(MESH);
        dir.pex(&args)
    };
    // The SPEF design is the DEF's, and what is left out is a warning.
    let (ok, stderr) = run(
        "routed.def",
        &[
            "--lef",
            "routed.lef",
            "--lef",
            "routed-cells.lef",
            "--subckt",
            "dut",
            "--spef",
            "out.spef",
            "--spice",
            "out.spice",
            "--json",
            "out.json",
        ],
    );
    assert!(ok, "{stderr}");
    assert!(
        stderr.contains(
            "pex: warning: 5 LEF statements are not modelled, none of them a shape: `BUSBITCHARS`, \
             `DIVIDERCHAR`, `RESISTANCE`, `CAPACITANCE`; the electrical values come from the stackup"
        ),
        "{stderr}"
    );
    assert_eq!(stderr.lines().count(), 1, "{stderr}");
    for (name, text) in ["out.spef", "out.spice", "out.json"].iter().zip(&expected) {
        assert_eq!(&fs::read_to_string(dir.path(name)).unwrap(), text, "{name}");
    }
    assert!(
        expected[0].contains("*DESIGN \"routed\""),
        "{}",
        expected[0]
    );
    // The stackup in JSON gives the same bytes, and a second run the same
    // files again.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "routed.def",
        "--lef",
        "routed.lef",
        "--lef",
        "routed-cells.lef",
        "--stackup",
        "stackup.json",
        "--epsilon-r",
        "3.9",
        "--max-edge",
        "0.2",
        "--max-cell",
        "1000",
        "--subckt",
        "dut",
        "--spef",
        "again.spef",
        "--spice",
        "again.spice",
        "--json",
        "again.json",
    ]);
    assert!(ok, "{stderr}");
    for (name, text) in ["again.spef", "again.spice", "again.json"]
        .iter()
        .zip(&expected)
    {
        assert_eq!(&fs::read_to_string(dir.path(name)).unwrap(), text, "{name}");
    }
    // `--design` names the design in its place.
    let (ok, stderr) = run(
        "routed.def",
        &[
            "--lef",
            "routed.lef",
            "--lef",
            "routed-cells.lef",
            "--design",
            "chip",
            "--spef",
            "d.spef",
        ],
    );
    assert!(ok, "{stderr}");
    let spef = fs::read_to_string(dir.path("d.spef")).unwrap();
    assert!(spef.contains("*DESIGN \"chip\"\n"), "{spef}");
    assert_eq!(
        spef.replace("*DESIGN \"chip\"", "*DESIGN \"routed\""),
        expected[0]
    );
    // Without the library, with the library on a layout of another form,
    // or with an option of a stream, the command line is wrong.
    for (layout, more, message) in [
        (
            "routed.def",
            vec!["--spef", "x.spef"],
            "a DEF layout needs its LEF library: --lef <file>",
        ),
        (
            "layout.json",
            vec!["--lef", "routed.lef", "--spef", "x.spef"],
            "--lef requires a DEF layout",
        ),
        (
            "wires.gds",
            vec!["--lef", "routed.lef", "--spef", "x.spef"],
            "--lef requires a DEF layout",
        ),
        (
            "routed.def",
            vec![
                "--lef",
                "routed.lef",
                "--lef",
                "routed-cells.lef",
                "--cell",
                "TOP",
                "--spef",
                "x.spef",
            ],
            "--cell requires a GDSII or OASIS layout",
        ),
        (
            "routed.def",
            vec![
                "--lef",
                "routed.lef",
                "--lef",
                "routed-cells.lef",
                "--layer-map",
                "stackup.json",
                "--spef",
                "x.spef",
            ],
            "--layer-map requires a GDSII or OASIS layout",
        ),
        (
            "routed.def",
            vec![
                "--lef",
                "routed.lef",
                "--lef",
                "routed-cells.lef",
                "--window",
                "0,0,1,1",
                "--spef",
                "x.spef",
            ],
            "--window requires a GDSII or OASIS layout",
        ),
    ] {
        let (ok, stderr) = run(layout, &more);
        assert!(!ok, "{message}: {stderr}");
        assert!(stderr.contains(&format!("pex: {message}")), "{stderr}");
        assert!(stderr.contains("USAGE:"), "{stderr}");
    }
    assert!(!dir.exists("x.spef"));
    // A library that is not well-formed, the cells file first, a design
    // that does not match its library, and a layer the stackup lacks are
    // refused, and nothing is written.
    fs::write(dir.path("bad.lef"), "VERSION 5.8 ;\n").unwrap();
    fs::write(dir.path("nomacro.def"), with(DEF, "U1 BUF", "U1 NOPE")).unwrap();
    // The cells file alone is a library without its layers: the design
    // is refused against it.
    for (layout, lef, stackup, message) in [
        ("routed.def", vec!["--lef", "bad.lef", "--lef", "routed-cells.lef"], "stackup.toml", "pex: the LEF library cannot be read: expected END LIBRARY at bytes"),
        ("routed.def", vec!["--lef", "routed-cells.lef"], "stackup.toml", "pex: the DEF design cannot be read: via via1_y uses unknown layer m1"),
        ("nomacro.def", vec!["--lef", "routed.lef", "--lef", "routed-cells.lef"], "stackup.toml", "pex: the DEF design cannot be read: component U1 uses unknown macro NOPE"),
        ("routed.def", vec!["--lef", "routed.lef", "--lef", "routed-cells.lef"], "m1-only.json", "pex: the wire of net `in` on `m2` at (200, 2000) is on `m2`, no conductor layer of the stackup"),
    ] {
        let mut args = lef;
        args.extend(["--stackup", stackup, "--spef", "x.spef", "--spice", "x.spice", "--json", "x.json"]);
        let (ok, stderr) = run(layout, &args);
        assert!(!ok, "{message}: {stderr}");
        assert!(stderr.contains(message), "{stderr}");
        assert!(!stderr.contains("USAGE:"), "{stderr}");
        assert!(!dir.exists("x.spef") && !dir.exists("x.spice") && !dir.exists("x.json"), "{stderr}");
    }
    // A missing LEF file.
    let (ok, stderr) = run("routed.def", &["--lef", "missing.lef", "--spef", "x.spef"]);
    assert!(!ok, "{stderr}");
    assert!(stderr.contains("pex: cannot read missing.lef:"), "{stderr}");
}

/// A design of the special nets given, at 1000 units per micron.
fn special(nets: &str) -> String {
    format!(
        "VERSION 5.8 ;\nDESIGN bends ;\nUNITS DISTANCE MICRONS 1000 ;\n\
         SPECIALNETS 1 ;\n  - vdd + ROUTED m1 200 {nets} ;\nEND SPECIALNETS\nEND DESIGN\n"
    )
}

#[test]
fn a_bend_with_an_arm_shorter_than_half_the_width_is_refused() {
    let stackup = stackup();
    let refused = |at: (i64, i64)| Error::Unsupported {
        what: "a bend of a special wire with an arm shorter than half its width",
        at: Place::Wire {
            net: "vdd".to_owned(),
            layer: "m1".to_owned(),
            at,
        },
    };
    // The square at the bend would reach past the far end of the arm.
    for (path, at) in [
        ("( 0 0 ) ( 50 0 ) ( 50 1000 )", (50, 0)),
        ("( 0 0 ) ( 1000 0 ) ( 1000 50 )", (1000, 0)),
        ("( 0 0 ) ( 1000 0 ) ( 950 0 ) ( 950 1000 )", (950, 0)),
    ] {
        let error = read_with(&special(path), LEF, CELLS, &stackup).unwrap_err();
        assert_eq!(error, refused(at), "{path}");
    }
    // Arms of exactly half the width, and arms that are long enough in two
    // strokes, are read.
    for path in [
        "( 0 0 ) ( 100 0 ) ( 100 100 )",
        "( 0 0 ) ( 50 0 ) ( 1000 0 ) ( 1000 1000 )",
        "( 0 0 ) ( 1000 0 ) ( 1000 50 ) ( 1000 1000 )",
    ] {
        read_with(&special(path), LEF, CELLS, &stackup).expect(path);
    }
}

#[test]
fn a_via_reads_the_same_in_any_order_of_its_shapes() {
    let lef = "VERSION 5.8 ;\n\
               UNITS\n  DATABASE MICRONS 1000 ;\nEND UNITS\n\
               LAYER m1\n  TYPE ROUTING ;\n  DIRECTION HORIZONTAL ;\n  PITCH 0.34 ;\n  WIDTH 0.14 ;\nEND m1\n\
               LAYER via1\n  TYPE CUT ;\nEND via1\n\
               LAYER m2\n  TYPE ROUTING ;\n  DIRECTION VERTICAL ;\n  PITCH 0.34 ;\n  WIDTH 0.14 ;\nEND m2\n\
               LAYER via2\n  TYPE CUT ;\nEND via2\n\
               LAYER m3\n  TYPE ROUTING ;\n  DIRECTION HORIZONTAL ;\n  PITCH 0.34 ;\n  WIDTH 0.1 ;\nEND m3\n\
               END LIBRARY\n";
    let stackup = Stackup::from_toml(&format!(
        "{STACKUP}\n[[conductors]]\nname = \"m3\"\ngds_layer = 70\ngds_datatype = 20\n\
         z_bottom_um = 1.8\nthickness_um = 0.3\nsheet_resistance_ohm_per_sq = 0.05\n\
         etch_bias_um = 0.0\n\n[[vias]]\nlower = \"m2\"\nupper = \"m3\"\n\
         resistance_per_cut_ohm = 2.0\ncut_width_um = 0.2\n"
    ))
    .unwrap();
    let mut layers = ["m1", "via1", "m2", "via2", "m3"];
    let mut reads = Vec::new();
    for _ in 0..2 {
        let rects: String = layers
            .iter()
            .map(|layer| format!(" + RECT {layer} ( -100 -100 ) ( 100 100 )"))
            .collect();
        let def = format!(
            "VERSION 5.8 ;\nDESIGN stack ;\nUNITS DISTANCE MICRONS 1000 ;\n\
             VIAS 1 ;\n  - tall{rects} ;\nEND VIAS\n\
             NETS 1 ;\n  - a + ROUTED m1 ( 0 0 ) ( 1000 0 ) tall ( 2000 0 ) ;\nEND NETS\n\
             END DESIGN\n"
        );
        let layout = read_with(&def, lef, "VERSION 5.8 ;\nEND LIBRARY\n", &stackup)
            .unwrap()
            .layout;
        let mut vias: Vec<usize> = layout.cuts.iter().map(|cut| cut.via).collect();
        vias.sort_unstable();
        assert_eq!(vias, [0, 1]);
        // The wire goes on from m1 on m3, 0.1 µm wide.
        assert_eq!(
            rectangles(&layout, "a", "m3"),
            [(900, -100, 1100, 100), (950, -50, 2050, 50)]
        );
        reads.push(cuts(&layout));
        layers.reverse();
    }
    assert_eq!(reads[0], reads[1]);
}

#[test]
fn a_pin_reference_that_cannot_hold_is_refused() {
    let stackup = stackup();
    let def = with(DEF, "NETS 4 ;", "NETS 5 ;\n  - extra ( * NOT_A_PIN ) ;");
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error.to_string(),
        "net `extra` connects pin `NOT_A_PIN` of component `*`, but no component's cell has a \
         pin of that name"
    );
    let def = with(DEF, "NETS 4 ;", "NETS 5 ;\n  - extra ( PIN in ) ;");
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert_eq!(
        error,
        Error::PinNetMismatch {
            pin: "in".to_owned(),
            declared: "in".to_owned(),
            net: "extra".to_owned(),
        }
    );
    assert_eq!(
        error.to_string(),
        "net `extra` connects pin `in`, which `PINS` puts on net `in`"
    );
}

#[test]
fn a_design_is_read_with_the_library_it_was_checked_against() {
    let mut library = library();
    let design = Design::parse(DEF, &library).unwrap();
    // The library changes, or goes, after the design was checked.
    library = Library::parse(&with(LEF, "MICRONS 1000", "MICRONS 2000")).unwrap();
    assert_eq!(library.dbu_per_micron(), 2000);
    drop(library);
    assert_eq!(design.read(&stackup()).unwrap(), read());
}

#[test]
fn the_command_does_not_overwrite_a_lef_input() {
    let dir = Directory::new("lef-output");
    for (output, lef) in [
        ("--spef", "routed.lef"),
        ("--spef", "routed-cells.lef"),
        ("--spice", "routed.lef"),
        ("--json", "./routed-cells.lef"),
    ] {
        let mut args = vec![
            "--layout",
            "routed.def",
            "--stackup",
            "stackup.toml",
            "--lef",
            "routed.lef",
            "--lef",
            "routed-cells.lef",
            output,
            lef,
        ];
        args.extend_from_slice(MESH);
        let (ok, stderr) = dir.pex(&args);
        assert!(!ok, "{output} {lef}");
        assert!(
            stderr.contains(&format!("{output} and --lef name the same file")),
            "{stderr}"
        );
        assert_eq!(fs::read_to_string(dir.path("routed.lef")).unwrap(), LEF);
        assert_eq!(
            fs::read_to_string(dir.path("routed-cells.lef")).unwrap(),
            CELLS
        );
    }
}

#[test]
fn escapes_in_names_are_decoded() {
    let stackup = stackup();
    let dotted = with(DEF, "DIVIDERCHAR \"/\" ;", "DIVIDERCHAR \".\" ;");
    for (name, path, spef_name) in [
        ("block.leaf", &["block", "leaf"][..], "*I block/leaf:A I\n"),
        (r"block\.leaf", &["block.leaf"][..], "*I block.leaf:A I\n"),
    ] {
        let def = with(&dotted, "U1", name);
        let read = read_with(&def, LEF, CELLS, &stackup).unwrap();
        assert!(
            read.layout.pins.iter().any(|pin| pin.name == "A"
                && pin.kind
                    == PinKind::Instance {
                        path: path.iter().map(|&level| level.to_owned()).collect()
                    }),
            "{name}: {:?}",
            read.layout.pins
        );
        let spef = extract(&read.layout, &stackup, &mesh()).spef().unwrap();
        assert!(spef.contains(spef_name), "{name}: {spef}");
    }

    // The port `in` and its net, spelled with escaped bus-bit characters.
    let escaped = r"in\[0\]";
    let def = with(DEF, "- in ", &format!("- {escaped} "));
    let def = with(&def, "PIN in )", &format!("PIN {escaped} )"));
    let def = with(&def, "NET in ", &format!("NET {escaped} "));
    let read = read_with(&def, LEF, CELLS, &stackup).unwrap();
    assert!(read
        .layout
        .pins
        .iter()
        .any(|pin| pin.kind == PinKind::Port && pin.name == "in[0]"));
    assert!(read
        .layout
        .shapes
        .iter()
        .any(|shape| shape.net.as_deref() == Some("in[0]")));

    // Two nets the escapes alone tell apart are not merged.
    let def = with(DEF, "- out (", "- a[0] (");
    let def = with(&def, "- mid (", r"- a\[0\] (");
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert!(matches!(error, Error::AmbiguousName { .. }), "{error}");
}

#[test]
fn a_generated_via_with_a_layer_out_of_role_is_refused() {
    let stackup = stackup();
    for (layers, layer, role) in [
        ("m1 m2 m2", "m2", "cut layer"),
        ("via1 via1 m2", "via1", "bottom conductor"),
        ("m2 via1 m1", "via1", "cut layer"),
        ("m1 via1 m1", "m1", "top conductor"),
    ] {
        let def = with(DEF, "+ LAYERS m1 via1 m2", &format!("+ LAYERS {layers}"));
        let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
        let expected = Error::ViaLayerRole {
            layer: layer.to_owned(),
            role,
            at: Place::Via {
                net: "vdd".to_owned(),
                via: "vgen".to_owned(),
                at: (2600, 850),
            },
        };
        assert_eq!(error, expected, "{layers}");
        assert!(error.to_string().contains("via `vgen`"), "{error}");
    }
}

#[test]
fn a_hierarchical_net_name_is_refused_and_a_literal_one_is_kept() {
    let stackup = stackup();
    let dotted = with(DEF, "DIVIDERCHAR \"/\" ;", "DIVIDERCHAR \".\" ;");
    for (def, name, divider) in [
        (&dotted, "block.mid", '.'),
        (&DEF.to_owned(), "block/mid", '/'),
    ] {
        let def = with(def, "- mid (", &format!("- {name} ("));
        let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
        let expected = Error::HierarchicalName {
            name: name.to_owned(),
            divider,
        };
        assert_eq!(error, expected);
    }

    let def = with(&dotted, "- mid (", r"- block\.mid (");
    let read = read_with(&def, LEF, CELLS, &stackup).unwrap();
    let spef = extract(&read.layout, &stackup, &mesh()).spef().unwrap();
    assert!(spef.contains("*D_NET block.mid "), "{spef}");
}

#[test]
fn bus_delimiters_that_spef_does_not_declare_are_refused() {
    let def = with(DEF, "BUSBITCHARS \"[]\" ;", "BUSBITCHARS \"<>\" ;");
    let error = read_with(&def, LEF, CELLS, &stackup()).unwrap_err();
    let expected = Error::BusBitChars {
        open: '<',
        close: '>',
    };
    assert_eq!(error, expected);
}

#[test]
fn escapes_in_the_pin_of_an_instance_are_decoded() {
    let stackup = stackup();
    let cells = with(
        &with(CELLS, "PIN A\n", "PIN data\\.in\n"),
        "END A\n",
        "END data\\.in\n",
    );
    let def = DEF.replace(" A )", r" data\.in )");
    let read = read_with(&def, LEF, &cells, &stackup).unwrap();
    assert!(read.layout.pins.iter().any(|pin| pin.name == "data.in"));
    let spef = extract(&read.layout, &stackup, &mesh()).spef().unwrap();
    assert!(spef.contains("*I U1:data.in I\n"), "{spef}");
}

#[test]
fn a_via_without_a_cut_between_its_conductors_is_refused() {
    // The fixed via `vfix` of the DEF, or its like, with its cut removed.
    let stackup = stackup();
    let start = DEF.find("+ RECT via1").expect("a fixed via with a cut");
    let end = start + DEF[start + 1..].find(['+', ';']).expect("its end") + 1;
    let def = format!("{}{}", &DEF[..start], &DEF[end..]);
    let error = read_with(&def, LEF, CELLS, &stackup).unwrap_err();
    assert!(
        matches!(&error, Error::ViaWithoutCut { lower, upper, .. }
            if lower == "m1" && upper == "m2"),
        "{error}"
    );
}

#[test]
fn a_cut_cannot_land_on_another_nets_metal() {
    let stackup = stackup();
    let lef = LEF.replace("WIDTH 0.14", "WIDTH 0.4");
    let def = r#"
VERSION 5.8 ;
DESIGN cut_landing ;
UNITS DISTANCE MICRONS 1000 ;
VIAS 1 ;
  - vlocal
    + RECT m1 ( -200 -200 ) ( 200 200 )
    + RECT via1 ( -100 -100 ) ( 100 100 )
    + RECT m2 ( -200 -200 ) ( 200 200 ) ;
END VIAS
NETS 2 ;
  - a + ROUTED m1 ( 0 0 ) via1_x
      NEW m1 ( 0 0 ) ( 1000 0 ) vlocal
      NEW m2 ( 0 0 ) ( 1000 0 ) ;
  - b + ROUTED m1 ( 0 1000 ) via1_x
      NEW m1 ( 0 1000 ) ( 1000 1000 )
      NEW m2 ( 0 1000 ) ( 1000 1000 ) ;
END NETS
END DESIGN
"#;
    let read = read_with(def, &lef, CELLS, &stackup).unwrap();
    let nets = read.layout.resolve(&stackup).unwrap();
    assert_eq!(nets.net("a").unwrap().cuts.len(), 2);
    assert_eq!(nets.net("b").unwrap().cuts.len(), 1);

    // The cut still fits on both layers of b, and a has a second path
    // between its own layers. Global connectivity alone misses the error.
    let displaced = with(
        def,
        "+ RECT via1 ( -100 -100 ) ( 100 100 )",
        "+ RECT via1 ( -100 900 ) ( 100 1100 )",
    );
    assert_eq!(
        read_with(&displaced, &lef, CELLS, &stackup)
            .unwrap_err()
            .to_string(),
        "via `vlocal` of net `a` at (1000, 0) has a cut centred at (1000, 1000) \
         that does not overlap its enclosure on `m1`"
    );

    // The wire on m2 also passes under the original cut. The polygon's
    // bounds reach that cut, but its diagonal edge keeps its metal away.
    let polygon = with(
        def,
        "+ RECT m2 ( -200 -200 ) ( 200 200 )",
        "+ POLYGON m2 ( 500 500 ) ( 500 0 ) ( 0 500 )",
    );
    assert_eq!(
        read_with(&polygon, &lef, CELLS, &stackup).unwrap_err(),
        Error::ViaCutOffEnclosure {
            layer: "m2".to_owned(),
            centre: Point::new(1000, 0),
            at: Place::Via {
                net: "a".to_owned(),
                via: "vlocal".to_owned(),
                at: (1000, 0),
            },
        }
    );
    let polygon = with(&polygon, "( 500 0 ) ( 0 500 )", "( 500 -500 ) ( -500 500 )");
    let read = read_with(&polygon, &lef, CELLS, &stackup).unwrap();
    assert_eq!(
        read.layout
            .resolve(&stackup)
            .unwrap()
            .net("a")
            .unwrap()
            .cuts
            .len(),
        2
    );
}

#[test]
fn escaped_instance_pin_references_reserve_the_same_pin_from_a_wildcard() {
    let stackup = stackup();
    let cells = with(
        &with(CELLS, "PIN A\n", "PIN data.in\n"),
        "END A\n",
        "END data.in\n",
    );
    for (component, explicit) in [("U2", "data.in"), ("U2", r"data\.in"), (r"U\2", "data.in")] {
        for wildcard in ["data.in", r"data\.in"] {
            let def = format!(
                "VERSION 5.8 ;\nDESIGN pin_escapes ;\nDIVIDERCHAR \"/\" ;\n\
                 UNITS DISTANCE MICRONS 1000 ;\n\
                 COMPONENTS 2 ;\n  - U1 BUF + PLACED ( 0 0 ) N ;\n\
                 - U2 BUF + PLACED ( 3000 0 ) N ;\nEND COMPONENTS\n\
                 NETS 1 ;\n  - sig ( {component} {explicit} ) ;\nEND NETS\n\
                 SPECIALNETS 1 ;\n  - vdd ( * {wildcard} ) + USE POWER ;\n\
                 END SPECIALNETS\nEND DESIGN\n"
            );
            let read = read_with(&def, LEF, &cells, &stackup).unwrap();
            let nets = read.layout.resolve(&stackup).unwrap();
            for (net, pin) in [("sig", "U2:data.in"), ("vdd", "U1:data.in")] {
                assert_eq!(
                    nets.net(net)
                        .unwrap()
                        .pins()
                        .map(|pin| pin.node_name())
                        .collect::<Vec<_>>(),
                    [pin],
                    "{component} {explicit} / {wildcard}"
                );
            }
        }
    }
}

#[test]
fn escaped_port_references_use_the_declared_net() {
    let stackup = stackup();
    for (declared, declared_net) in [("data.in", "in"), (r"data\.in", r"i\n")] {
        for reference in ["data.in", r"data\.in"] {
            let def = with(
                DEF,
                "- in + NET in",
                &format!("- {declared} + NET {declared_net}"),
            );
            let def = with(&def, "( PIN in )", &format!("( PIN {reference} )"));
            let read = read_with(&def, LEF, CELLS, &stackup).unwrap();
            assert!(!read
                .warnings
                .iter()
                .any(|warning| matches!(warning, Warning::NoPort { .. })));
            let nets = read.layout.resolve(&stackup).unwrap();
            assert!(nets
                .net("in")
                .unwrap()
                .pins()
                .any(|pin| pin.node_name() == "data.in"));

            let wrong_net = with(
                &def,
                "- out ( U1 Z )",
                &format!("- out ( PIN {reference} ) ( U1 Z )"),
            );
            assert_eq!(
                read_with(&wrong_net, LEF, CELLS, &stackup).unwrap_err(),
                Error::PinNetMismatch {
                    pin: reference.to_owned(),
                    declared: declared_net.to_owned(),
                    net: "out".to_owned(),
                }
            );
        }
    }
}
