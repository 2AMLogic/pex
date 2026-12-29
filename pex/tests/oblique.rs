//! Oblique and round-ended `PATH` elements of GDSII and OASIS, stroked
//! into polygons. The expected vertices are worked by hand for a width of
//! 200 database units of 1 nm, whose 45 degree offset is
//! `100 / sqrt(2) = 70.71`, rounded to 71.

use pex::capacitance::{Boundary, Medium};
use pex::gds::{self, Error, LayerMap};
use pex::layout::{Direction, Layout, Pin, PinKind};
use pex::oasis;
use pex::pipeline::{self, Dielectric, Extraction, Options};
use pex::resistance::{MeshControl, Point, RegionError};
use pex::stackup::Stackup;

#[allow(dead_code)] // Only `check` is called here.
#[path = "common/network.rs"]
mod network;

type Xy = (i64, i64);

fn stackup() -> Stackup {
    Stackup::from_toml(include_str!("fixtures/wires-stackup.toml")).unwrap()
}

/// A path to draw: its type, its width, its extensions and its points.
#[derive(Clone)]
struct Path {
    pathtype: i64,
    width: i64,
    extensions: (i64, i64),
    points: Vec<Xy>,
}

fn path(pathtype: i64, points: &[Xy]) -> Path {
    Path {
        pathtype,
        width: 200,
        extensions: if pathtype == 4 { (300, 50) } else { (0, 0) },
        points: points.to_vec(),
    }
}

// GDSII.

fn record(kind: u8, data_type: u8, body: &[u8]) -> Vec<u8> {
    let length = u16::try_from(body.len() + 4).unwrap();
    [&length.to_be_bytes()[..], &[kind, data_type], body].concat()
}

fn int2(kind: u8, values: &[u16]) -> Vec<u8> {
    let body: Vec<u8> = values.iter().flat_map(|v| v.to_be_bytes()).collect();
    record(kind, 2, &body)
}

fn int4(kind: u8, values: &[i64]) -> Vec<u8> {
    let body: Vec<u8> = values
        .iter()
        .flat_map(|&v| i32::try_from(v).unwrap().to_be_bytes())
        .collect();
    record(kind, 3, &body)
}

fn xy(points: &[Xy]) -> Vec<u8> {
    int4(
        0x10,
        &points.iter().flat_map(|p| [p.0, p.1]).collect::<Vec<_>>(),
    )
}

fn gds_path(p: &Path) -> Vec<u8> {
    [
        record(0x09, 0, &[]),
        int2(0x0D, &[68]),
        int2(0x0E, &[20]),
        int2(0x21, &[p.pathtype as u16]),
        int4(0x0F, &[p.width]),
        int4(0x30, &[p.extensions.0]),
        int4(0x31, &[p.extensions.1]),
        xy(&p.points),
        record(0x11, 0, &[]),
    ]
    .concat()
}

fn gds_boundary(outline: &[Xy]) -> Vec<u8> {
    let mut closed = outline.to_vec();
    closed.push(outline[0]);
    [
        record(0x08, 0, &[]),
        int2(0x0D, &[68]),
        int2(0x0E, &[20]),
        xy(&closed),
        record(0x11, 0, &[]),
    ]
    .concat()
}

/// A reference to `LEAF` at `at`, reflected and then turned by `angle`
/// degrees, which is 0, 90, 180 or 270.
fn gds_sref(at: Xy, reflect: bool, angle: u16) -> Vec<u8> {
    // The GDSII eight-byte reals of 0, 90, 180 and 270.
    let real: u64 = match angle {
        0 => 0,
        90 => 0x425A_0000_0000_0000,
        180 => 0x42B4_0000_0000_0000,
        _ => 0x4310_E000_0000_0000,
    };
    [
        record(0x0A, 0, &[]),
        record(0x12, 6, b"LEAF"),
        record(0x1A, 1, &[if reflect { 0x80 } else { 0 }, 0]),
        record(0x1C, 5, &real.to_be_bytes()),
        xy(&[at]),
        record(0x11, 0, &[]),
    ]
    .concat()
}

fn gds_library(cells: &[(&str, Vec<Vec<u8>>)]) -> Vec<u8> {
    // A user unit of 1e-3 and a database unit of 1e-9 m.
    let units = [0x3E41_8937_4BC6_A7F0_u64, 0x3944_B82F_A09B_5A54]
        .iter()
        .flat_map(|v| v.to_be_bytes())
        .collect::<Vec<_>>();
    let mut out = [
        int2(0x00, &[600]),
        int2(0x01, &[0; 12]),
        record(0x02, 6, b"LIB\0"),
        record(0x03, 5, &units),
    ]
    .concat();
    for (name, elements) in cells {
        let mut padded = name.as_bytes().to_vec();
        padded.resize(name.len().next_multiple_of(2), 0);
        out.extend(int2(0x05, &[0; 12]));
        out.extend(record(0x06, 6, &padded));
        out.extend(elements.concat());
        out.extend(record(0x07, 0, &[]));
    }
    out.extend(record(0x04, 0, &[]));
    out
}

// OASIS.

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

/// A PATH record with every field explicit and an any-angle point list.
fn oasis_path(p: &Path) -> Vec<u8> {
    let half = p.width / 2;
    let mut out = vec![22, 0xFB, 68, 20];
    out.extend(uint(half as u64));
    match p.pathtype {
        0 => out.push(0b0101),
        2 => out.push(0b1010),
        4 => {
            out.push(0b1111);
            out.extend(sint(p.extensions.0));
            out.extend(sint(p.extensions.1));
        }
        other => panic!("OASIS has no path type {other}"),
    }
    out.push(4);
    out.extend(uint(p.points.len() as u64 - 1));
    for pair in p.points.windows(2) {
        let (dx, dy) = (pair[1].0 - pair[0].0, pair[1].1 - pair[0].1);
        out.extend(uint(
            (dx.unsigned_abs() << 2) | (u64::from(dx < 0) << 1) | 1,
        ));
        out.extend(sint(dy));
    }
    out.extend(sint(p.points[0].0));
    out.extend(sint(p.points[0].1));
    out
}

fn oasis_stream(records: &[u8]) -> Vec<u8> {
    let mut out = b"%SEMI-OASIS\r\n\x01\x031.0\x00\xe8\x07\x00".to_vec();
    out.extend([0; 12]);
    out.extend(b"\x0e\x03TOP");
    out.extend(records);
    let mut end = vec![2];
    end.resize(254, 128);
    end.extend([0, 0]);
    out.extend(end);
    out
}

// Reading.

fn read_gds(stream: &[u8], map: &LayerMap) -> Result<Layout, Error> {
    gds::Library::from_bytes(stream)
        .unwrap()
        .read(&stackup(), map)
        .map(|read| read.layout)
}

fn outlines(layout: &Layout) -> Vec<Vec<Xy>> {
    layout
        .shapes
        .iter()
        .map(|s| s.outline.iter().map(|p| (p.x, p.y)).collect())
        .collect()
}

fn stroked(p: &Path) -> Vec<Xy> {
    let stream = gds_library(&[("TOP", vec![gds_path(p)])]);
    let layout = read_gds(&stream, &LayerMap::default()).unwrap();
    // A simple polygon that the model resolves to one net.
    let stackup = stackup();
    let nets = layout.resolve(&stackup).unwrap();
    assert_eq!(nets.nets().len(), 1);
    outlines(&layout).remove(0)
}

const DIAGONAL: &[Xy] = &[(0, 0), (1000, 1000)];
const JOG: &[Xy] = &[(0, 0), (1000, 0), (2000, 1000)];
const SLOPE: &[Xy] = &[(0, 0), (600, 800)];
const BENT: &[Xy] = &[(0, 0), (1000, 0), (1500, 500), (1500, 1500)];

#[rustfmt::skip]
fn expected() -> Vec<(&'static [Xy], i64, Vec<Xy>)> {
    vec![
        (DIAGONAL, 0, vec![(-71, 71), (71, -71), (1071, 929), (929, 1071)]),
        (DIAGONAL, 2, vec![(-142, 0), (0, -142), (1142, 1000), (1000, 1142)]),
        // 300 and 50 along the diagonal: 212 and 35 in each component.
        (DIAGONAL, 4, vec![(-283, -141), (-141, -283), (1106, 964), (964, 1106)]),
        // The octagon about each end: 100 (sqrt 2 - 1) = 41.
        (DIAGONAL, 1, vec![
            (-100, -42), (-42, -100), (42, -100), (1100, 958), (1100, 1042), (1042, 1100),
            (958, 1100), (-100, 42),
        ]),
        (JOG, 0, vec![(0, -100), (1042, -100), (2071, 929), (1929, 1071), (958, 100), (0, 100)]),
        (JOG, 2, vec![
            (-100, -100), (1042, -100), (2142, 1000), (2000, 1142), (958, 100), (-100, 100),
        ]),
        (JOG, 4, vec![
            (-300, -100), (1042, -100), (2106, 964), (1964, 1106), (958, 100), (-300, 100),
        ]),
        (JOG, 1, vec![
            (-100, -41), (-41, -100), (1042, -100), (2100, 958), (2100, 1042), (2042, 1100),
            (1958, 1100), (958, 100), (-41, 100), (-100, 41),
        ]),
        // 3:4, the offset (-80, 60) exactly.
        (SLOPE, 0, vec![(-80, 60), (80, -60), (680, 740), (520, 860)]),
        (SLOPE, 2, vec![(-140, -20), (20, -140), (740, 820), (580, 940)]),
        (SLOPE, 4, vec![(-260, -180), (-100, -300), (710, 780), (550, 900)]),
        (SLOPE, 1, vec![
            (-105, 27), (-93, -55), (-27, -105), (55, -93), (705, 773), (693, 855), (627, 905),
            (545, 893),
        ]),
        (BENT, 0, vec![
            (0, -100), (1042, -100), (1600, 458), (1600, 1500), (1400, 1500), (1400, 542),
            (958, 100), (0, 100),
        ]),
        (BENT, 2, vec![
            (-100, -100), (1042, -100), (1600, 458), (1600, 1600), (1400, 1600), (1400, 542),
            (958, 100), (-100, 100),
        ]),
        (BENT, 4, vec![
            (-300, -100), (1042, -100), (1600, 458), (1600, 1550), (1400, 1550), (1400, 542),
            (958, 100), (-300, 100),
        ]),
        (BENT, 1, vec![
            (-100, -41), (-41, -100), (1042, -100), (1600, 458), (1600, 1541), (1541, 1600),
            (1459, 1600), (1400, 1541), (1400, 542), (958, 100), (-41, 100), (-100, 41),
        ]),
    ]
}

#[test]
fn oblique_and_round_ended_paths_stroke_to_these_vertices() {
    for (points, pathtype, outline) in expected() {
        assert_eq!(
            stroked(&path(pathtype, points)),
            outline,
            "type {pathtype} of {points:?}"
        );
    }
}

#[test]
fn oasis_paths_give_the_vertices_of_the_gds_paths() {
    let mut cases = 0;
    for (points, pathtype, outline) in expected() {
        if pathtype == 1 {
            continue;
        }
        let stream = oasis_stream(&oasis_path(&path(pathtype, points)));
        let read = oasis::Library::from_bytes(&stream)
            .unwrap()
            .read(&stackup(), &LayerMap::default())
            .unwrap();
        assert_eq!(
            outlines(&read.layout),
            [outline],
            "type {pathtype} of {points:?}"
        );
        cases += 1;
    }
    assert_eq!(cases, 12);
}

#[test]
fn an_outline_follows_reversal_and_placement() {
    // Slopes with no short form, an acute turn and near-straight joints.
    let more: [&[Xy]; 4] = [
        &[(0, 0), (700, 300), (900, 1700), (2500, 1801)],
        &[(0, 0), (1000, 7), (100, 600)],
        &[(0, 0), (100_000, 13), (200_000, 27), (300_000, 300_027)],
        &[(13, 5), (1013, 1005), (1513, 2505)],
    ];
    let map = LayerMap {
        cell: Some("TOP".to_owned()),
        ..LayerMap::default()
    };
    for points in [DIAGONAL, JOG, SLOPE, BENT].into_iter().chain(more) {
        for (pathtype, width) in [(0, 200), (1, 202), (2, 14), (4, 198)] {
            let drawn = Path {
                width,
                ..path(pathtype, points)
            };
            let outline = stroked(&drawn);
            let mut reversed = drawn.clone();
            reversed.points.reverse();
            reversed.extensions = (drawn.extensions.1, drawn.extensions.0);
            assert_eq!(stroked(&reversed), outline, "{pathtype} {points:?}");
            for reflect in [false, true] {
                for angle in [0, 90, 180, 270] {
                    let stream = gds_library(&[
                        ("LEAF", vec![gds_path(&drawn)]),
                        ("TOP", vec![gds_sref((17, -31), reflect, angle)]),
                    ]);
                    let mut placed = outlines(&read_gds(&stream, &map).unwrap()).remove(0);
                    let mut moved: Vec<Xy> = outline
                        .iter()
                        .map(|&(x, y)| {
                            let y = if reflect { -y } else { y };
                            let (x, y) = match angle {
                                90 => (-y, x),
                                180 => (-x, -y),
                                270 => (y, -x),
                                _ => (x, y),
                            };
                            (x + 17, y - 31)
                        })
                        .collect();
                    placed.sort_unstable();
                    moved.sort_unstable();
                    assert_eq!(placed, moved, "{pathtype} {points:?} {reflect} {angle}");
                }
            }
        }
    }
}

#[test]
fn a_45_degree_path_crosses_manhattan_pads_on_the_grid() {
    let stream = gds_library(&[(
        "TOP",
        vec![
            gds_path(&path(0, DIAGONAL)),
            gds_boundary(&[(-200, -200), (101, -200), (101, 203), (-200, 203)]),
            gds_boundary(&[(897, 901), (1200, 901), (1200, 1200), (897, 1200)]),
        ],
    )]);
    let layout = read_gds(&stream, &LayerMap::default()).unwrap();
    let stackup = stackup();
    let nets = layout.resolve(&stackup).unwrap();
    assert_eq!(nets.nets().len(), 1);
    assert_eq!(nets.nets()[0].regions.len(), 1);
}

#[test]
fn a_narrow_bend_connects_to_a_pad_on_the_outgoing_leg() {
    let bend = Path {
        width: 8,
        ..path(0, &[(0, 0), (100, 0), (101, 100)])
    };
    let pad = [(97, 9), (98, 9), (98, 11), (97, 11)];
    let gds = gds_library(&[("TOP", vec![gds_path(&bend), gds_boundary(&pad)])]);
    let mut records = oasis_path(&bend);
    records.extend([20, 0x7b, 68, 20, 1, 2]); // M1 rectangle of width 1 and height 2.
    records.extend(sint(97));
    records.extend(sint(9));

    let stackup = stackup();
    let map = LayerMap::default();
    let from_gds = read_gds(&gds, &map).unwrap();
    let from_oasis = oasis::Library::from_bytes(&oasis_stream(&records))
        .unwrap()
        .read(&stackup, &map)
        .unwrap()
        .layout;
    for layout in [from_gds, from_oasis] {
        let nets = layout.resolve(&stackup).unwrap();
        assert_eq!(nets.nets().len(), 1);
        // The outgoing rails meet the horizontal rails at their rounded mitres.
        assert_eq!(
            outlines(&layout),
            [
                vec![(0, -4), (104, -4), (105, 100), (97, 100), (96, 4), (0, 4)],
                pad.to_vec()
            ]
        );
    }
}

#[test]
fn a_shallow_bend_onto_a_45_degree_rail_takes_its_geometric_mitre() {
    // A turn of 3.8 degrees. The offset lines cross (-1.37, 1.46) and
    // (1.37, -1.46) from the bend; the rounded ones 9 units beyond it.
    let bend = Path {
        width: 4,
        ..path(0, &[(0, 0), (16, 14), (22, 20)])
    };
    let outline = vec![(-1, 2), (1, -2), (17, 13), (23, 19), (21, 21), (15, 15)];
    assert_eq!(stroked(&bend), outline);
    let read = oasis::Library::from_bytes(&oasis_stream(&oasis_path(&bend)))
        .unwrap()
        .read(&stackup(), &LayerMap::default())
        .unwrap();
    assert_eq!(outlines(&read.layout), [outline]);
    assert_eq!(read.layout.resolve(&stackup()).unwrap().nets().len(), 1);
}

#[test]
fn a_short_flush_leg_is_unaffected_by_a_distant_oblique_segment() {
    let mixed = path(0, &[(0, 0), (50, 0), (50, 1000), (1050, 2000)]);
    let outline = vec![
        (-50, 100),
        (0, 100),
        (0, -100),
        (150, -100),
        (150, 958),
        (1121, 1929),
        (979, 2071),
        (-50, 1042),
    ];
    assert_eq!(stroked(&mixed), outline);
    let mut reversed = mixed.clone();
    reversed.points.reverse();
    assert_eq!(stroked(&reversed), outline);
    let read = oasis::Library::from_bytes(&oasis_stream(&oasis_path(&mixed)))
        .unwrap()
        .read(&stackup(), &LayerMap::default())
        .unwrap();
    assert_eq!(outlines(&read.layout), [outline]);
}

#[test]
fn a_turn_beyond_120_degrees_is_bevelled() {
    assert_eq!(
        stroked(&path(0, &[(0, 0), (1000, 0), (0, 600)])),
        [
            (-51, 514),
            (639, 100),
            (0, 100),
            (0, -100),
            (1000, -100),
            (1051, 86),
            (51, 686),
        ]
        .into_iter()
        .cycle()
        // The ring starts at its leftmost vertex.
        .take(7)
        .collect::<Vec<_>>()
    );
    // The cosine of the turn is -0.495, mitred, then -0.502, bevelled.
    assert_eq!(
        stroked(&path(0, &[(0, 0), (1000, 0), (430, 1000)])).len(),
        6
    );
    assert_eq!(
        stroked(&path(0, &[(0, 0), (1000, 0), (420, 1000)])).len(),
        7
    );
}

#[test]
fn a_near_straight_joint_takes_one_vertex_at_the_offset() {
    assert_eq!(
        stroked(&path(0, &[(0, 0), (100_000, 0), (200_000, 1)])),
        [
            (0, -100),
            (100_000, -100),
            (200_000, -99),
            (200_000, 101),
            (100_000, 100),
            (0, 100),
        ]
    );
    // A one-unit change in the rounded normal would put the intersection
    // of the rails 501 units behind the joint on one side.
    assert_eq!(
        stroked(&path(0, &[(0, 0), (100_000, 500), (200_000, 1001)])),
        [
            (0, -100),
            (100_001, 400),
            (200_001, 901),
            (199_999, 1101),
            (99_999, 600),
            (0, 100),
        ]
    );
}

#[test]
fn outlines_that_fold_are_refused_by_cell_and_element() {
    let place = gds::Place {
        cell: "TOP".to_owned(),
        element: 1,
    };
    let refuse = |points: &[Xy]| {
        let stream = gds_library(&[(
            "TOP",
            vec![gds_path(&path(0, DIAGONAL)), gds_path(&path(0, points))],
        )]);
        read_gds(&stream, &LayerMap::default()).unwrap_err()
    };
    assert_eq!(
        refuse(&[(0, 0), (100, 100), (50, 50)]),
        Error::ReversedPath {
            place: place.clone()
        }
    );
    // A wide hairpin: the inner mitre lies beyond the start of its legs.
    let collapsed = Error::CollapsedPath {
        place: place.clone(),
    };
    assert_eq!(refuse(&[(0, 0), (1000, 0), (0, 100)]), collapsed);
    assert_eq!(
        collapsed.to_string(),
        "element 1 of cell `TOP` is a path with a segment too short for the joints at its ends"
    );
    // A loop whose last leg crosses its first.
    assert!(matches!(
        refuse(&[(0, 0), (2000, 0), (2000, 1000), (1000, -1000)]),
        Error::InvalidPolygon {
            place: found,
            source: RegionError::SelfIntersecting { .. },
        } if found == place
    ));
}

// Extraction.

fn pin(name: &str, min: Xy, max: Xy) -> Pin {
    Pin {
        name: name.to_owned(),
        kind: PinKind::Port,
        direction: Direction::InOut,
        layer: "M1".to_owned(),
        min: Point::new(min.0, min.1),
        max: Point::new(max.0, max.1),
    }
}

/// Ports over the whole of each end of a path from `from` to `to`.
fn ports(from: Xy, to: Xy) -> LayerMap {
    let patch = |name, (x, y): Xy| pin(name, (x - 100, y - 100), (x + 100, y + 100));
    LayerMap {
        pins: vec![patch("A", from), patch("B", to)],
        ..LayerMap::default()
    }
}

fn extract(layout: &Layout, max_cell: f64) -> Extraction {
    let dielectric = Dielectric::Homogeneous(Medium {
        epsilon_r: 3.9,
        boundary: Boundary::GroundPlane { z_um: 0.0 },
    });
    let options = Options {
        sheets: MeshControl {
            max_cell,
            regions: Vec::new(),
        },
        ..Options::default()
    };
    pipeline::extract(layout, &stackup(), &dielectric, &options).unwrap()
}

fn bytes(extraction: &Extraction) -> [String; 3] {
    [
        extraction.spef().unwrap(),
        extraction.spice("dut").unwrap(),
        extraction.json().unwrap(),
    ]
}

#[test]
fn oblique_paths_extract_as_the_boundaries_of_their_vertices() {
    let fixtures: [&[Xy]; 2] = [
        &[(0, 0), (3000, 3000)],
        &[(0, 0), (2000, 0), (3000, 1000), (5000, 1000)],
    ];
    for points in fixtures {
        let drawn = path(0, points);
        let map = ports(points[0], points[points.len() - 1]);
        let read = |element| read_gds(&gds_library(&[("TOP", vec![element])]), &map).unwrap();
        let from_path = read(gds_path(&drawn));
        let from_boundary = read(gds_boundary(&outlines(&from_path)[0]));
        let from_oasis = oasis::Library::from_bytes(&oasis_stream(&oasis_path(&drawn)))
            .unwrap()
            .read(&stackup(), &map)
            .unwrap()
            .layout;
        let reference = extract(&from_boundary, 100.0);
        for layout in [&from_path, &from_oasis] {
            let extraction = extract(layout, 100.0);
            assert_eq!(bytes(&extraction), bytes(&reference));
            network::check(&extraction.network);
        }
        let net = &reference.summary.nets[0];
        assert!(net.resistance_ohm[0].ohm > 0.0);
        assert!(net.ground_capacitance_f > 0.0);
    }
}

/// A 45 degree bar of 0.1 ohm per square, its offset (-354, 354) nm for a
/// width of 1.0 um, so `W = 354 * 2 * sqrt 2 = 1001.3 nm`. The difference
/// of two lengths between the same end ports cancels what the ports add,
/// and leaves `R_sq * dL / W = 1.41243 ohm` for the `dL = 10 sqrt 2 um`
/// between them. Measured on meshes of 125 and 62.5 nm: 1.35236 and
/// 1.38372 ohm, -4.3 % and -2.0 %, converging at first order; their
/// extrapolation is 1.41508 ohm, +0.19 %.
///
/// Reproduce: `cargo test -p pex --test oblique a_45_degree_bar -- --nocapture`.
#[test]
fn a_45_degree_bar_has_the_resistance_of_its_squares() {
    let bar = |end: i64, max_cell: f64| {
        let drawn = Path {
            width: 1000,
            ..path(0, &[(0, 0), (end, end)])
        };
        let patch = |name, (x, y): Xy| pin(name, (x - 500, y - 500), (x + 500, y + 500));
        let map = LayerMap {
            pins: vec![patch("A", (0, 0)), patch("B", (end, end))],
            ..LayerMap::default()
        };
        let stream = gds_library(&[("TOP", vec![gds_path(&drawn)])]);
        let layout = read_gds(&stream, &map).unwrap();
        extract(&layout, max_cell).summary.nets[0].resistance_ohm[0].ohm
    };
    let width = 354.0 * 2.0 * std::f64::consts::SQRT_2;
    let analytic = 0.1 * 10_000.0 * std::f64::consts::SQRT_2 / width;
    let [coarse, fine] = [125.0, 62.5].map(|max_cell| {
        let measured = bar(20_000, max_cell) - bar(10_000, max_cell);
        let error = measured / analytic - 1.0;
        eprintln!("mesh {max_cell} nm: {measured} ohm, {analytic} ohm, {error:e}");
        measured
    });
    // First order from below, as `pex::resistance` documents near oblique
    // edges.
    assert!(coarse < fine && fine < analytic);
    assert!(1.0 - fine / analytic < 0.025);
    assert!((2.0 * fine - coarse) / analytic - 1.0 < 0.003);
    assert!(1.0 - (2.0 * fine - coarse) / analytic < 0.003);
}
