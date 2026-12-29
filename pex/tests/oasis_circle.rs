//! OASIS CIRCLE (record 27), from hand-written bytes to extraction.
use std::f64::consts::PI;

use miniz_oxide::deflate::compress_to_vec;
use pex::capacitance::{
    mesh, solve, Boundary, Medium, MeshControl, SolveControl, SurfaceConvention,
};
use pex::gds::{self, LayerMap, Read};
use pex::layout::Cut;
use pex::oasis::{Error, Library};
use pex::resistance::{self, Point, Solver};
use pex::stackup::Stackup;

const LIMIT: i64 = 1 << 40;

fn uint(mut n: u64) -> Vec<u8> {
    let mut bytes = Vec::new();
    while n >= 128 {
        bytes.push((n as u8 & 127) | 128);
        n >>= 7;
    }
    bytes.push(n as u8);
    bytes
}

fn sint(n: i64) -> Vec<u8> {
    uint((n.unsigned_abs() << 1) | u64::from(n < 0))
}

/// START, the records and END, with the name table offsets in START.
fn stream(records: &[u8]) -> Vec<u8> {
    stream_with_units(records, 1000)
}

fn stream_with_units(records: &[u8], units_per_um: u64) -> Vec<u8> {
    let mut bytes = b"%SEMI-OASIS\r\n\x01\x031.0\x00".to_vec();
    bytes.extend(uint(units_per_um));
    bytes.push(0);
    bytes.extend([0; 12]);
    bytes.extend(records);
    let mut end = vec![2];
    end.resize(254, 128);
    end.extend([0, 0]);
    bytes.extend(end);
    bytes
}

/// The offset of the first record of a stream.
fn first_record() -> usize {
    stream(&[]).len() - 256
}

fn cell(name: &str, records: &[u8]) -> Vec<u8> {
    [&[14, name.len() as u8], name.as_bytes(), records].concat()
}

fn block(records: &[u8]) -> Vec<u8> {
    let data = compress_to_vec(records, 6);
    [
        vec![34, 0],
        uint(records.len() as u64),
        uint(data.len() as u64),
        data,
    ]
    .concat()
}

/// A CIRCLE with every field but the repetition.
fn circle(layer: u8, datatype: u8, radius: u64, x: i64, y: i64) -> Vec<u8> {
    [
        vec![27, 0x3b, layer, datatype],
        uint(radius),
        sint(x),
        sint(y),
    ]
    .concat()
}

fn stackup() -> Stackup {
    Stackup::from_toml(include_str!("fixtures/wires-stackup.toml")).unwrap()
}

fn read_with(records: &[u8], map: &LayerMap) -> Result<Read, gds::Error> {
    Library::from_bytes(&stream(records))
        .unwrap()
        .read(&stackup(), map)
}

fn read(records: &[u8]) -> Read {
    read_with(records, &LayerMap::default()).unwrap()
}

fn points(outline: &[Point]) -> Vec<(i64, i64)> {
    let mut points: Vec<_> = outline.iter().map(|p| (p.x, p.y)).collect();
    points.sort_unstable();
    points
}

/// The sorted octagon of side half length `a` about `(x, y)`.
fn octagon(x: i64, y: i64, r: i64, a: i64) -> Vec<(i64, i64)> {
    let mut points = Vec::new();
    for (dx, dy) in [(r, a), (a, r)] {
        for (sx, sy) in [(1, 1), (-1, 1), (-1, -1), (1, -1)] {
            points.push((x + sx * dx, y + sy * dy));
        }
    }
    points.sort_unstable();
    points.dedup();
    points
}

/// Twice the signed area.
fn doubled_area(outline: &[Point]) -> i128 {
    outline
        .iter()
        .zip(outline.iter().cycle().skip(1))
        .map(|(a, b)| i128::from(a.x) * i128::from(b.y) - i128::from(b.x) * i128::from(a.y))
        .sum()
}

#[test]
fn explicit_and_modal_fields_place_every_circle() {
    let mut records = circle(68, 20, 100, 1000, 0);
    // PROPERTY with an inline name and no values, then PROPERTY_REPEAT.
    records.extend([28, 0x04, 1, b'P', 29]);
    // XYRELATIVE; radius, layer and datatype inherited.
    records.extend([16, 27, 0x10]);
    records.extend(sint(500));
    // Three columns 400 apart, then the same repetition reused.
    records.extend([27, 0x1c]);
    records.extend(sint(2000));
    records.extend(sint(1000));
    records.extend([2, 1]);
    records.extend(uint(400));
    records.extend([27, 0x0c]);
    records.extend(sint(1000));
    records.extend([0]);
    // XYABSOLUTE with a new radius and layer, before a CBLOCK.
    records.push(15);
    records.extend(circle(69, 20, 200, -1000, -2000));
    // The CBLOCK inherits radius, layer, datatype and y.
    records.extend(block(&[27, 0x10, 0x00]));
    let read = read(&cell("TOP", &records));
    let expected: [(&str, i64, i64, i64, i64); 10] = [
        ("M1", 1000, 0, 100, 34),
        ("M1", 1500, 0, 100, 34),
        ("M1", 3500, 1000, 100, 34),
        ("M1", 3900, 1000, 100, 34),
        ("M1", 4300, 1000, 100, 34),
        ("M1", 3500, 2000, 100, 34),
        ("M1", 3900, 2000, 100, 34),
        ("M1", 4300, 2000, 100, 34),
        ("M2", -1000, -2000, 200, 69),
        ("M2", 0, -2000, 200, 69),
    ];
    assert_eq!(read.layout.shapes.len(), expected.len());
    for (shape, (layer, x, y, r, a)) in read.layout.shapes.iter().zip(expected) {
        assert_eq!(shape.layer, layer);
        assert_eq!(points(&shape.outline), octagon(x, y, r, a));
    }
}

#[test]
fn a_new_cell_must_give_its_first_radius() {
    let mut records = cell("A", &circle(68, 20, 100, 0, 0));
    records.extend(cell("B", &[27, 0x1b, 68, 20, 0, 0]));
    assert!(matches!(
        Library::from_bytes(&stream(&records)),
        Err(Error::Invalid {
            what: "use of undefined modal",
            ..
        })
    ));
}

#[test]
fn outlines_are_simple_symmetric_and_of_positive_area() {
    for r in (1..=300).chain([1_000, 1_000_000, LIMIT]) {
        let read = read(&cell("TOP", &circle(68, 20, r as u64, 0, 0)));
        // The reader has validated the ring as simple.
        let outline = &read.layout.shapes[0].outline;
        assert!(doubled_area(outline) > 0, "radius {r}");
        let set = points(outline);
        for turn in [|x: i64, y: i64| (-y, x), |x: i64, y: i64| (x, -y)] {
            let mut image: Vec<(i64, i64)> = set.iter().map(|&(x, y)| turn(x, y)).collect();
            image.sort_unstable();
            assert_eq!(image, set, "radius {r}");
        }
        assert_eq!(set.iter().map(|p| p.0).max(), Some(r));
        if r >= 100 {
            let area = doubled_area(outline) as f64 / 2.0;
            let disk = PI * (r as f64).powi(2);
            assert!((area / disk - 1.0).abs() < 0.01, "radius {r}");
        }
    }
    let one = read(&cell("TOP", &circle(68, 20, 1, 7, 9)));
    assert_eq!(
        points(&one.layout.shapes[0].outline),
        [(6, 9), (7, 8), (7, 10), (8, 9)]
    );
}

#[test]
fn octagon_uses_the_documented_equal_area_construction() {
    // The specified half-side ratio rounds to 74 DBU at this radius.
    let read = read(&cell("TOP", &circle(68, 20, 216, 0, 0)));
    assert_eq!(
        points(&read.layout.shapes[0].outline),
        octagon(0, 0, 216, 74)
    );
}

#[test]
fn placed_circles_follow_the_hierarchy_window_and_layer_map() {
    let mut records = cell("C", &circle(68, 20, 100, 1000, 200));
    records.extend(cell("TOP", &[]));
    for angle in 0..4u8 {
        for flip in 0..2u8 {
            records.extend([17, 0xb0 | angle << 1 | flip, 1, b'C']);
            records.extend(sint(10_000));
            records.extend(sint(20_000));
        }
    }
    let all = read(&records);
    let centers = [
        (1000, 200),
        (1000, -200),
        (-200, 1000),
        (200, 1000),
        (-1000, -200),
        (-1000, 200),
        (200, -1000),
        (-200, -1000),
    ];
    assert_eq!(all.layout.shapes.len(), 8);
    for (shape, (x, y)) in all.layout.shapes.iter().zip(centers) {
        assert_eq!(
            points(&shape.outline),
            octagon(10_000 + x, 20_000 + y, 100, 34)
        );
    }

    // The window meets the extent of the first two circles only.
    let map = LayerMap::from_json(r#"{"window_um":[11.1,19.0,11.2,21.0]}"#).unwrap();
    assert_eq!(read_with(&records, &map).unwrap().layout.shapes.len(), 2);

    let map = LayerMap::from_json(r#"{"fill":[{"layer":"M1","gds_layer":68,"gds_datatype":1}]}"#)
        .unwrap();
    let mixed = [circle(68, 20, 100, 0, 0), circle(68, 1, 100, 1000, 0)].concat();
    let shapes = read_with(&cell("TOP", &mixed), &map).unwrap().layout.shapes;
    assert_eq!(
        shapes.iter().map(|s| s.floating).collect::<Vec<_>>(),
        [false, true]
    );
}

#[test]
fn a_circle_on_metal_is_one_conductor_that_takes_an_etch_bias() {
    // A wire leaves a pad off its axes, and crosses a slanted side.
    let mut records = circle(68, 20, 500, 0, 0);
    records.extend([20, 0x7b, 68, 20]);
    records.extend(uint(2000));
    records.extend(uint(201));
    records.extend(sint(0));
    records.extend(sint(233));
    let layout = read(&cell("TOP", &records)).layout;
    let stack = stackup();
    for bias in [-0.003, 0.003] {
        let mut biased = stack.clone();
        biased.conductors[0].etch_bias_um = bias;
        let nets = layout.resolve(&biased).unwrap();
        assert_eq!(nets.nets().len(), 1);
        assert_eq!(nets.nets()[0].regions.len(), 1);
        let panels = mesh(
            &nets.geometry(SurfaceConvention::ThinSheet),
            &MeshControl {
                max_edge_um: 0.25,
                edge_grading: 0,
            },
        )
        .unwrap();
        assert!(!panels.panels.is_empty());
        let sheets = nets.conductors(0, true).unwrap();
        assert_ne!(
            sheets.layers[0].1.outline,
            nets.nets()[0].regions[0].region.outline
        );
    }
}

#[test]
fn zero_radius_and_out_of_range_circles_name_their_record() {
    let far = LIMIT as u64 + 1;
    let invalid = [circle(68, 20, 0, 0, 0)];
    let mut outline_repeated = [vec![27, 0x3f, 68, 20], uint(100), sint(0), sint(0)].concat();
    outline_repeated.extend([2, 0]);
    outline_repeated.extend(uint(LIMIT as u64 - 50));
    let mut spacing = [vec![27, 0x3f, 68, 20], uint(100), sint(0), sint(0)].concat();
    spacing.extend([2, 0]);
    spacing.extend(uint(far));
    let limits = [
        circle(68, 20, far, 0, 0),
        circle(68, 20, 100, LIMIT + 1, 0),
        circle(68, 20, 100, 0, -LIMIT - 1),
        circle(68, 20, 100, LIMIT - 99, 0),
        circle(68, 20, LIMIT as u64, 0, 1),
        outline_repeated,
        spacing,
    ];
    // A legal circle precedes, so the offset is that of the bad record.
    let good = circle(68, 20, 5, 0, 0);
    let offset = first_record() + cell("TOP", &good).len();
    for (records, is_limit) in invalid
        .iter()
        .map(|r| (r, false))
        .chain(limits.iter().map(|r| (r, true)))
    {
        let plain = stream(&cell("TOP", &[good.clone(), records.clone()].concat()));
        // The whole cell in a CBLOCK: the offset is that of the block.
        let packed = stream(&block(&cell(
            "TOP",
            &[good.clone(), records.clone()].concat(),
        )));
        for (bytes, expected) in [(plain, offset), (packed, first_record())] {
            let error = Library::from_bytes(&bytes).unwrap_err();
            let matched = match error {
                Error::Limit { offset, .. } => is_limit && offset == expected,
                Error::Invalid { offset, .. } => !is_limit && offset == expected,
                _ => false,
            };
            assert!(matched, "{error} at {expected} for {records:?}");
        }
    }
}

#[test]
fn repeated_circles_and_their_points_count_toward_the_limits() {
    let repeated = |count: u64| {
        let mut records = [vec![27, 0x3f, 68, 20], uint(100), sint(0), sint(0)].concat();
        records.push(2);
        records.extend(uint(count - 2));
        records.extend(uint(1));
        records
    };
    let elements = [repeated(1 << 19), repeated((1 << 19) + 1)].concat();
    // A polygon of 4098 points 4093 times leaves room for 4102 more,
    // under 456 circles of 9 points each.
    let mut polygon = [vec![21, 0x27, 68, 20, 3], uint(4096), vec![8; 4096]].concat();
    polygon.push(2);
    polygon.extend(uint(4091));
    polygon.extend(uint(2));
    let under = [polygon.clone(), repeated(455)].concat();
    Library::from_bytes(&stream(&cell("TOP", &under))).unwrap();
    for (records, label) in [
        (elements, "elements after repetitions"),
        ([polygon, repeated(456)].concat(), "materialized points"),
    ] {
        assert!(matches!(
            Library::from_bytes(&stream(&cell("TOP", &records))),
            Err(Error::Limit { what, .. }) if what == label
        ));
    }
}

#[test]
fn a_circle_of_the_cut_width_is_one_via_cut() {
    let map = LayerMap::from_json(
        r#"{"vias":[{"via":0,"gds_layer":70,"gds_datatype":44}],
            "pins":[
              {"name":"a","kind":"port","direction":"input","layer":"M1",
               "min":[0,0],"max":[1000,1000]},
              {"name":"b","kind":"port","direction":"output","layer":"M2",
               "min":[0,0],"max":[1000,1000]}]}"#,
    )
    .unwrap();
    // Metal pads on both layers, and the cut in a turned instance.
    let pads = [
        vec![20, 0x7b, 68, 20],
        uint(1000),
        uint(1000),
        sint(0),
        sint(0),
        vec![20, 0x01, 69],
    ]
    .concat();
    let design = |cut: Vec<u8>| {
        let mut records = cell("V", &cut);
        records.extend(cell("TOP", &pads));
        records.extend([17, 0xb2, 1, b'V']); // turned by 90 degrees
        records.extend(sint(800));
        records.extend(sint(100));
        records
    };
    // (300, 400) turns to (-400, 300).
    let layout = read_with(&design(circle(70, 44, 100, 300, 400)), &map)
        .unwrap()
        .layout;
    assert_eq!(
        layout.cuts,
        [Cut {
            via: 0,
            centre: Point::new(400, 400)
        }]
    );
    let stack = stackup();
    let nets = layout.resolve(&stack).unwrap();
    assert_eq!(nets.nets().len(), 1);
    let sheets = nets.conductors(0, false).unwrap();
    assert_eq!(sheets.cuts.len(), 1);
    let layers: Vec<_> = sheets.layers.iter().map(|(n, c)| (n.as_str(), c)).collect();
    let network = resistance::extract_multilayer(
        &layers,
        &sheets.cuts,
        nets.dbu_um(),
        &resistance::MeshControl::default(),
        &Solver::default(),
    )
    .unwrap();
    // The terminals cover the pads: only the 2 ohm cut remains.
    let r = network.effective_resistance_at(0, 1);
    assert!((r - 2.0).abs() < 1e-6, "{r}");

    // Another diameter, or the same octagon drawn as a polygon.
    // Point list of seven g-deltas, from the vertex at (100, 34).
    let mut polygon = vec![21, 0x3b, 70, 44, 4, 7];
    for (x, y) in [
        (-66i64, 66),
        (-68, 0),
        (-66, -66),
        (0, -68),
        (66, -66),
        (68, 0),
        (66, 66),
    ] {
        polygon.extend(uint((x.unsigned_abs() << 2) | (u64::from(x < 0) << 1) | 1));
        polygon.extend(sint(y));
    }
    polygon.extend(sint(400));
    polygon.extend(sint(434));
    for cut in [
        circle(70, 44, 99, 300, 400),
        circle(70, 44, 101, 300, 400),
        polygon,
    ] {
        assert!(matches!(
            read_with(&design(cut), &map),
            Err(gds::Error::CutFootprint { .. })
        ));
    }
}

#[test]
fn fine_grid_via_width_must_match_the_circle_diameter() {
    let units_per_um = 1u64 << 32;
    let diameter = 1u64 << 30;
    let records = cell("TOP", &circle(70, 44, diameter / 2, 0, 0));
    let library = Library::from_bytes(&stream_with_units(&records, units_per_um)).unwrap();
    let dbu_um = 1.0 / units_per_um as f64;
    assert_eq!(library.dbu_um(), dbu_um);
    let map =
        LayerMap::from_json(r#"{"vias":[{"via":0,"gds_layer":70,"gds_datatype":44}]}"#).unwrap();
    let mut stack = stackup();
    stack.vias[0].cut_width_um = diameter as f64 * dbu_um;
    assert_eq!(
        library.read(&stack, &map).unwrap().layout.cuts,
        [Cut {
            via: 0,
            centre: Point::new(0, 0),
        }]
    );
    // The adjacent widths are exactly representable and differ by one DBU.
    for width in [diameter - 1, diameter + 1] {
        stack.vias[0].cut_width_um = width as f64 * dbu_um;
        assert!(
            matches!(
                library.read(&stack, &map),
                Err(gds::Error::CutFootprint { .. })
            ),
            "accepted via width {width} DBU"
        );
    }
}

#[test]
fn an_isolated_disk_has_the_capacitance_of_its_closed_form() {
    // Radius 1000 DBU of 1 nm: a 1 µm thin sheet on M1, epsilon_r 3.9,
    // open boundary, zero etch bias, panels of 0.2 and 0.1 µm with two
    // levels of edge grading. C = 8 ε0 εr r.
    let nets_layout = read(&cell("TOP", &circle(68, 20, 1000, 0, 0))).layout;
    let stack = stackup();
    let nets = nets_layout.resolve(&stack).unwrap();
    let medium = Medium {
        epsilon_r: 3.9,
        boundary: Boundary::Open,
    };
    let expected = 8.0 * 8.854_187_818_8e-12 * medium.epsilon_r * 1e-6;
    let mut finest = None;
    for max_edge_um in [0.2, 0.1] {
        let panels = mesh(
            &nets.geometry(SurfaceConvention::ThinSheet),
            &MeshControl {
                max_edge_um,
                edge_grading: 2,
            },
        )
        .unwrap();
        let c = solve(&panels, &medium, &SolveControl::default())
            .unwrap()
            .matrix[0][0];
        eprintln!(
            "disk, {max_edge_um} µm, {} panels: {c:e} F, {:+.4} of 8 ε0 εr r",
            panels.panels.len(),
            c / expected - 1.0
        );
        finest = Some(c);
    }
    assert!((finest.unwrap() / expected - 1.0).abs() < 0.05);
}
