//! Small streams exercise P39 record encodings directly. The separately
//! converted fixture and extraction comparisons live in the GDSII suite.
use miniz_oxide::deflate::compress_to_vec;
use pex::gds::{self, LayerMap};
use pex::layout::Layout;
use pex::oasis::{self, Error, Library};
use pex::stackup::Stackup;

type Point = (i64, i64);

fn uint(mut n: u64) -> Vec<u8> {
    let mut bytes = Vec::new();
    while n >= 128 {
        bytes.push((n as u8 & 127) | 128);
        n >>= 7;
    }
    bytes.push(n as u8);
    bytes
}

fn string(bytes: &[u8]) -> Vec<u8> {
    [uint(bytes.len() as u64), bytes.to_vec()].concat()
}

fn start(offsets_in_end: bool) -> Vec<u8> {
    let mut b = b"%SEMI-OASIS\r\n\x01\x031.0\x00\xe8\x07".to_vec();
    b.push(u8::from(offsets_in_end));
    if !offsets_in_end {
        b.extend([0; 12]);
    }
    b
}

fn end(offsets_in_end: bool) -> Vec<u8> {
    let mut b = vec![2];
    if offsets_in_end {
        b.extend([0; 12]);
    }
    // A zero-length padding string with a non-minimal length encoding.
    b.resize(254, 128);
    b.extend([0, 0]);
    b
}

fn stream(records: &[u8]) -> Vec<u8> {
    [start(false), records.to_vec(), end(false)].concat()
}

fn cell(records: &[u8]) -> Vec<u8> {
    [b"\x0e\x03TOP".as_slice(), records].concat()
}

fn stackup() -> Stackup {
    Stackup::from_toml(include_str!("fixtures/wires-stackup.toml")).unwrap()
}

fn layout(records: &[u8]) -> Layout {
    Library::from_bytes(&stream(&cell(records)))
        .unwrap()
        .read(&stackup(), &LayerMap::default())
        .unwrap()
        .layout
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

fn outline(layout: &Layout, shape: usize) -> Vec<Point> {
    let mut pts: Vec<_> = layout.shapes[shape]
        .outline
        .iter()
        .map(|p| (p.x, p.y))
        .collect();
    pts.sort_unstable();
    pts
}

fn sorted(points: &[Point]) -> Vec<Point> {
    let mut p = points.to_owned();
    p.sort_unstable();
    p
}

fn assert_invalid_at(bytes: &[u8], expected: usize) {
    let error = Library::from_bytes(bytes).unwrap_err();
    assert!(
        matches!(error, Error::Invalid { offset, .. } if offset == expected),
        "expected an invalid field at byte {expected}, got {error}"
    );
}

#[test]
fn cell_names_are_checked_at_the_inline_or_table_string() {
    let rect = [20, 0x63, 68, 20, 12, 8];
    let mut by_id = vec![13, 7];
    by_id.extend(rect);
    by_id.push(4); // explicit forward CELLNAME
    for (name, valid) in [
        (b"TOP".as_slice(), true),
        (b"!~", true),
        (b"", false),
        (b"A B", false),
        (b"A\x7f", false),
        ("µ".as_bytes(), false),
    ] {
        let encoded = string(name);
        let inline = [&[14], encoded.as_slice(), &rect].concat();
        let table = [by_id.as_slice(), &encoded, &[7]].concat();
        for (records, field) in [(inline, 1), (table, by_id.len())] {
            let bytes = stream(&records);
            if valid {
                let library = Library::from_bytes(&bytes).unwrap();
                assert_eq!(library.cells().next().unwrap().as_bytes(), name);
                let read = library.read(&stackup(), &LayerMap::default()).unwrap();
                assert_eq!(
                    outline(&read.layout, 0),
                    sorted(&[(0, 0), (12, 0), (12, 8), (0, 8)])
                );
            } else {
                assert_invalid_at(&bytes, start(false).len() + field);
            }
        }
    }
    assert_invalid_at(&stream(&block(&[14, 0])), start(false).len());
}

#[test]
fn placement_property_and_layer_names_use_the_name_string_rules() {
    for (prefix, suffix) in [
        (vec![7], vec![]),                        // PROPNAME
        (vec![11], vec![0, 0]),                   // LAYERNAME
        (cell(&[17, 0x80]), vec![]),              // inline PLACEMENT name
        (cell(&[28, 0x04]), vec![]),              // inline PROPERTY name
        (cell(&[28, 0x14, 1, b'P', 12]), vec![]), // name-valued PROPERTY
    ] {
        let records = [prefix.as_slice(), &[0], &suffix].concat();
        assert_invalid_at(&stream(&records), start(false).len() + prefix.len());
    }

    // TEXTSTRING and inline TEXT can be empty or contain spaces.
    for value in [b"".as_slice(), b"A B"] {
        let encoded = string(value);
        let mut records = vec![5];
        records.extend(&encoded);
        records.extend(cell(&[19, 0x63, 0, 68, 5, 19, 0x40]));
        records.extend(&encoded);
        Library::from_bytes(&stream(&records)).unwrap();
    }
}

#[test]
fn sparse_forward_names_nested_transforms_and_text_port() {
    let mut b = vec![13, 37, 18, 0xf6, 9]; // TOP places MID at (100,200), scaled by 1, rotated 90.
    b.extend([0, 1, 0, 90]);
    b.extend(uint(200));
    b.extend(uint(400));
    b.extend([13, 9, 17, 0xf1]);
    b.extend(uint(501)); // MID reflects LEAF about x.
    b.extend([20, 40]); // at (10,20)
    b.push(13);
    b.extend(uint(501));
    b.extend([20, 0x63, 68, 20, 8, 6]);
    b.extend([19, 0x7b]);
    b.extend(uint(999));
    b.extend([68, 5, 6, 4]); // label at (3,2)
    let long = "L".repeat(150);
    let mut tables = Vec::new();
    for (id, name) in [(501, long.as_str()), (37, "TOP"), (9, "MID")] {
        tables.push(4);
        tables.extend(string(name.as_bytes()));
        tables.extend(uint(id));
    }
    for (id, text) in [(999, "PIN"), (4, "unused")] {
        tables.push(6);
        tables.extend(string(text.as_bytes()));
        tables.extend(uint(id));
    }
    b.extend(block(&tables));
    let bytes = [start(true), b, end(true)].concat();
    let library = Library::from_bytes(&bytes).unwrap();
    assert_eq!(library.cells().collect::<Vec<_>>(), ["TOP", "MID", &long]);
    let mut map = LayerMap::from_json(
        r#"{"labels":[{"gds_layer":68,"gds_datatype":5}],"pin_patch_um":0.002}"#,
    )
    .unwrap();
    let read = library.read(&stackup(), &map).unwrap();
    assert!(read.warnings.is_empty());
    assert_eq!(
        outline(&read.layout, 0),
        sorted(&[(80, 210), (86, 210), (86, 218), (80, 218)])
    );
    let shape = &read.layout.shapes[0];
    assert_eq!((&*shape.layer, shape.net.as_deref()), ("M1", Some("PIN")));
    let pin = &read.layout.pins[0];
    assert_eq!(
        (&*pin.name, pin.min.x, pin.min.y, pin.max.x, pin.max.y),
        ("PIN", 81, 212, 83, 214)
    );
    map.expansion_limit = Some(2);
    assert!(matches!(
        library.read(&stackup(), &map),
        Err(gds::Error::ExpansionLimit { limit: 2 })
    ));
}

#[test]
fn every_repetition_and_modal_reuse_places_members_at_the_encoded_offsets() {
    let cases: &[(&[u8], &[Point])] = &[
        (
            &[1, 0, 1, 7, 5],
            &[(0, 0), (7, 0), (0, 5), (7, 5), (0, 10), (7, 10)],
        ),
        (&[2, 1, 7], &[(0, 0), (7, 0), (14, 0)]),
        (&[3, 1, 7], &[(0, 0), (0, 7), (0, 14)]),
        (&[4, 1, 2, 4], &[(0, 0), (2, 0), (6, 0)]),
        (&[5, 1, 3, 2, 4], &[(0, 0), (6, 0), (18, 0)]),
        (&[6, 1, 2, 4], &[(0, 0), (0, 2), (0, 6)]),
        (&[7, 1, 3, 2, 4], &[(0, 0), (0, 6), (0, 18)]),
        (&[8, 0, 0, 9, 6, 7, 4], &[(0, 0), (2, 3), (-1, 2), (1, 5)]),
        (&[9, 1, 9, 6], &[(0, 0), (2, 3), (4, 6)]),
        (&[10, 1, 9, 6, 7, 4], &[(0, 0), (2, 3), (1, 5)]),
        (&[11, 1, 3, 9, 6, 7, 4], &[(0, 0), (6, 9), (3, 15)]),
    ];
    for &(rep, expected) in cases {
        let mut b = vec![20, 0x67, 68, 20, 1, 1]; // rectangle, repeated
        b.extend(rep);
        b.extend([20, 0x14, 100, 0]); // x=50, reuse repetition (type 0) and dimensions.
        let out = layout(&b);
        let origins: Vec<_> = out
            .shapes
            .iter()
            .map(|s| (s.outline[0].x, s.outline[0].y))
            .collect();
        let second = expected.iter().map(|(x, y)| (50 + x, *y));
        let want: Vec<_> = expected.iter().copied().chain(second).collect();
        assert_eq!(origins, want, "repetition {}", rep[0]);
    }
}

#[test]
fn all_point_list_types_include_the_implicit_polygon_closure() {
    let rect = &[(0, 0), (8, 0), (8, 5), (0, 5)];
    let cases: &[(&[u8], &[Point])] = &[
        (&[0, 2, 16, 10], rect),
        (&[1, 2, 10, 16], rect),
        (&[2, 3, 32, 21, 34], rect),
        (&[3, 2, 36, 39], &[(0, 0), (4, 4), (8, 0)]),
        (&[4, 3, 13, 2, 82, 15, 3], &[(0, 0), (3, 1), (3, 6), (0, 5)]),
        (&[5, 3, 64, 74, 76], &[(0, 0), (4, 0), (4, 4), (0, 4)]),
    ];
    for &(list, expected) in cases {
        let out = layout(&[&[21, 0x23, 69, 20], list].concat());
        assert_eq!(out.shapes[0].layer, "M2");
        assert_eq!(outline(&out, 0), sorted(expected), "point list {}", list[0]);
    }
}

#[test]
fn paths_polygons_and_text_keep_their_own_modal_fields_across_blocks() {
    let mut b = vec![
        22, 0xe3, 68, 20, 2, 11, 6, 0, 1,
        20, // halfwidth 2; extend begin by half, end explicitly by 3
        21, 0x20, 1, 2, 10, 16, // polygon on same layer, separate point list
        19, 0x5b, 1, b'A', 69, 5, 18, 22, // absolute text XY=(9,11), separate text layer
        16, // relative coordinates
    ];
    b.extend(block(&[22, 0x18, 40, 20, 19, 0x18, 2, 2])); // path at (20,10); text at (10,12)
    b.extend([15, 21, 0x10, 10]); // absolute x=5, modal geometry y=10
    let out = layout(&b);
    assert_eq!(out.shapes.len(), 4);
    assert_eq!(
        outline(&out, 0),
        sorted(&[(-2, -2), (13, -2), (13, 2), (-2, 2)])
    );
    assert_eq!(
        outline(&out, 2),
        sorted(&[(18, 8), (33, 8), (33, 12), (18, 12)])
    );
    assert_eq!(
        outline(&out, 3),
        sorted(&[(5, 10), (5, 15), (13, 15), (13, 10)])
    );
    assert!(out.shapes.iter().all(|s| s.layer == "M1"));
}

#[test]
fn square_derives_modal_height_without_consuming_the_next_record() {
    let out = layout(&[
        20, 0xc3, 68, 20, 12, // square, width 12, no height field
        20, 0x10, 40, // rectangle at (20, 0) reuses width and derived height
    ]);
    assert_eq!(out.shapes.len(), 2);
    assert_eq!(
        outline(&out, 0),
        sorted(&[(0, 0), (0, 12), (12, 0), (12, 12)])
    );
    assert_eq!(
        outline(&out, 1),
        sorted(&[(20, 0), (20, 12), (32, 0), (32, 12)])
    );

    let bytes = stream(&cell(&[20, 0xe3, 68, 20, 12, 10]));
    assert_eq!(
        Library::from_bytes(&bytes).unwrap_err(),
        Error::Invalid {
            offset: start(false).len() + cell(&[]).len(),
            what: "RECTANGLE square must omit height",
        }
    );
}

#[test]
fn both_trapezoid_orientations_and_single_slope_forms() {
    let cases: &[(u8, u8, &[u8], &[Point])] = &[
        (23, 0, &[4, 7], &[(0, 0), (12, 0), (9, 10), (2, 10)]),
        (23, 128, &[4, 7], &[(12, 0), (12, 10), (0, 7), (0, 2)]),
        (24, 0, &[5], &[(2, 0), (12, 0), (12, 10), (0, 10)]),
        (25, 0, &[6], &[(0, 0), (9, 0), (12, 10), (0, 10)]),
    ];
    for &(id, orientation, deltas, expected) in cases {
        let bytes = [&[id, 0x63 | orientation, 68, 20, 12, 10], deltas].concat();
        assert_eq!(outline(&layout(&bytes), 0), sorted(expected));
    }
}

#[test]
fn compact_trapezoids_have_the_specified_corners_and_derived_dimensions() {
    // KLayout strm2txt, used as an external reader, gives these corners for
    // 12 x 4 horizontal and 4 x 12 vertical trapezoids, and the triangles.
    let cases: &[&[Point]] = &[
        &[(0, 0), (0, 4), (8, 4), (12, 0)],
        &[(0, 0), (0, 4), (12, 4), (8, 0)],
        &[(0, 0), (4, 4), (12, 4), (12, 0)],
        &[(4, 0), (0, 4), (12, 4), (12, 0)],
        &[(0, 0), (4, 4), (8, 4), (12, 0)],
        &[(4, 0), (0, 4), (12, 4), (8, 0)],
        &[(0, 0), (4, 4), (12, 4), (8, 0)],
        &[(4, 0), (0, 4), (8, 4), (12, 0)],
        &[(0, 0), (0, 12), (4, 8), (4, 0)],
        &[(0, 0), (0, 8), (4, 12), (4, 0)],
        &[(0, 0), (0, 12), (4, 12), (4, 4)],
        &[(4, 0), (0, 4), (0, 12), (4, 12)],
        &[(0, 0), (0, 12), (4, 8), (4, 4)],
        &[(4, 0), (0, 4), (0, 8), (4, 12)],
        &[(0, 0), (0, 8), (4, 12), (4, 4)],
        &[(4, 0), (0, 4), (0, 12), (4, 8)],
        &[(0, 0), (0, 12), (12, 0)],
        &[(0, 0), (0, 12), (12, 12)],
        &[(0, 0), (12, 12), (12, 0)],
        &[(12, 0), (0, 12), (12, 12)],
        &[(0, 0), (4, 4), (8, 0)],
        &[(4, 0), (0, 4), (8, 4)],
        &[(0, 0), (0, 24), (12, 12)],
        &[(12, 0), (0, 12), (12, 24)],
        &[(0, 0), (0, 4), (12, 4), (12, 0)],
        &[(0, 0), (0, 12), (12, 12), (12, 0)],
    ];
    for (kind, &points) in cases.iter().enumerate() {
        let (flags, dimensions): (u8, &[u8]) = match kind {
            0..=7 | 24 => (0x60, &[12, 4]),
            8..=15 => (0x60, &[4, 12]),
            20 | 21 => (0x20, &[4]),
            _ => (0x40, &[12]),
        };
        let mut b = vec![26, 0x83 | flags, 68, 20, kind as u8];
        b.extend(dimensions);
        b.extend([20, 0]); // rectangle uses resulting modal w and h
        let out = layout(&b);
        assert_eq!(outline(&out, 0), sorted(points), "compact type {kind}");
        let w = points.iter().map(|p| p.0).max().unwrap();
        let h = points.iter().map(|p| p.1).max().unwrap();
        assert_eq!(outline(&out, 1), sorted(&[(0, 0), (0, h), (w, 0), (w, h)]));
    }
}

#[test]
fn compact_trapezoids_reject_explicit_dimensions_their_type_implies() {
    for kind in (16..=23).chain([25]) {
        // Both W and H are encoded, even though the type implies one of them.
        let bytes = stream(&cell(&[26, 0xe3, 68, 20, kind, 12, 4]));
        assert_eq!(
            Library::from_bytes(&bytes).unwrap_err(),
            Error::Invalid {
                offset: start(false).len() + cell(&[]).len(),
                what: "CTRAPEZOID must omit its implied dimension",
            },
            "compact type {kind}"
        );
    }
}

#[test]
fn strict_tables_point_to_the_first_record_or_its_compressed_block() {
    let mut fixture = include_bytes!("fixtures/wires.oas").to_vec();
    let declaration = fixture.len() - 256 + 2; // END, strict flag, CELLNAME offset
    assert_eq!(&fixture[declaration..declaration + 2], uint(320));
    assert_eq!(fixture[320], 34);
    Library::from_bytes(&fixture).unwrap();
    fixture[declaration] += 1;
    assert!(matches!(
        Library::from_bytes(&fixture),
        Err(Error::Invalid { offset, .. }) if offset == declaration
    ));

    let mut bytes = start(false);
    let directory = bytes.len() - 12;
    let pad = bytes.len() as u8;
    bytes.extend([0, 3, 1, b'A', 3, 1, b'B', 13, 0]);
    bytes.extend(end(false));
    bytes[directory] = 1;
    for declared in [0, pad, pad + 4] {
        // missing, PAD, second CELLNAME
        bytes[directory + 1] = declared;
        assert!(matches!(
            Library::from_bytes(&bytes),
            Err(Error::Invalid { offset, .. }) if offset == directory + 1
        ));
    }
    bytes[directory + 1] = pad + 1;
    Library::from_bytes(&bytes).unwrap();
    bytes[directory + 2] = 1; // strict, absent TEXTSTRING table
    bytes[directory + 3] = pad + 1;
    assert!(matches!(
        Library::from_bytes(&bytes),
        Err(Error::Invalid { offset, .. }) if offset == directory + 3
    ));
}

#[test]
fn property_reuse_requires_a_definition_in_the_current_scope() {
    let rect = [20, 0x63, 68, 20, 8, 6];
    let property = [28, 0x14, 1, b'P', 8, 42];
    let prefix = cell(&rect);
    for reuse in [&[29][..], &[28, 0], &[28, 0x0c, 1, b'P']] {
        let records = [prefix.as_slice(), reuse].concat();
        assert!(matches!(
            Library::from_bytes(&stream(&records)),
            Err(Error::Invalid { offset, .. }) if offset == start(false).len() + prefix.len()
        ));
    }
    let mut records = prefix;
    records.extend(block(&property));
    records.extend([29, 28, 0, 28, 0x0c, 1, b'Q']);
    records.extend(rect);
    records.push(29);
    Library::from_bytes(&stream(&records)).unwrap();
    for boundary in [&[14, 1, b'B'][..], &[3, 1, b'A'], &[11, 1, b'L', 0, 0]] {
        let bytes = [records.as_slice(), boundary, &[29]].concat();
        assert!(matches!(
            Library::from_bytes(&stream(&bytes)),
            Err(Error::Invalid { offset, .. }) if offset == start(false).len() + bytes.len() - 1
        ));
    }
}

#[test]
fn repeated_property_references_report_the_first_missing_use() {
    let mut records = vec![28, 0x16, 7, 13, 7];
    records.extend(block(&records));
    records.extend([8, 1, b'P', 7]); // only the name is defined
    assert_eq!(
        Library::from_bytes(&stream(&records)).unwrap_err(),
        Error::UnknownName {
            offset: start(false).len(),
            table: "PROPSTRING",
            id: 7,
        }
    );
    records.extend([10, 1, b'V', 7]);
    records.extend(cell(&[]));
    Library::from_bytes(&stream(&records)).unwrap();
}

#[test]
fn property_string_references_obey_the_type_of_each_use() {
    for (value, kind, valid) in [
        (b"!~".as_slice(), 15, true), // n-string
        (b"", 15, false),
        (b"A B", 15, false),
        (b"A B", 13, true), // a-string
        (b"", 13, true),
        (b"\xff", 13, false),
        (b"\x00\xff", 14, true), // b-string
    ] {
        let table = [&[9], string(value).as_slice()].concat();
        // A stricter use between two binary uses still constrains ID 0.
        let property = [28, 0x34, 1, b'P', 14, 0, kind, 0, 14, 0];
        for forward in [false, true] {
            let (records, field) = if forward {
                ([property.as_slice(), &table].concat(), property.len() + 1)
            } else {
                ([table.as_slice(), &property].concat(), table.len())
            };
            let bytes = stream(&records);
            if valid {
                Library::from_bytes(&bytes).unwrap();
            } else {
                assert_invalid_at(&bytes, start(false).len() + field);
            }
        }
    }
}

#[test]
fn metadata_uses_numbered_tables_and_variable_length_values() {
    let mut b = vec![28, 0x36, 91, 8]; // PROPERTY: explicit name ref and three values
    b.extend(uint(123456));
    b.extend([14, 37, 11, 3, 255, 0, 128]); // integer, binary PROPSTRING ref, binary string
    b.extend([8, 4, b'N', b'A', b'M', b'E', 91, 10, 2, 0, 255, 37]);
    b.extend([
        11, 3, b'M', b'/', b'1', 4, 67, 69, 3, 20, 12, 1, b'T', 0, 1, 5,
    ]);
    b.extend(cell(&[20, 0x63, 68, 20, 8, 6]));
    assert_eq!(
        Library::from_bytes(&stream(&b))
            .unwrap()
            .cells()
            .collect::<Vec<_>>(),
        ["TOP"]
    );
    b[2] = 90;
    assert!(matches!(
        Library::from_bytes(&stream(&b)),
        Err(Error::UnknownName {
            table: "PROPNAME",
            id: 90,
            ..
        })
    ));
}

#[test]
fn missing_duplicate_and_mixed_table_ids_are_rejected_at_the_record() {
    let offset = start(false).len();
    assert_eq!(
        Library::from_bytes(&stream(&[13, 127])).unwrap_err(),
        Error::UnknownName {
            offset,
            table: "CELLNAME",
            id: 127
        }
    );
    let bad = cell(&[19, 0x63, 17, 68, 5]);
    assert_eq!(
        Library::from_bytes(&stream(&bad)).unwrap_err(),
        Error::UnknownName {
            offset: offset + 5,
            table: "TEXTSTRING",
            id: 17
        }
    );
    for b in [
        &[4, 1, b'A', 17, 4, 1, b'B', 17][..],
        &[5, 1, b'A', 6, 1, b'B', 3],
        &[14, 1, b'A', 14, 1, b'A'],
    ] {
        assert!(matches!(
            Library::from_bytes(&stream(b)),
            Err(Error::Invalid { .. })
        ));
    }
    let c = block(&[32]);
    assert_eq!(
        Library::from_bytes(&stream(&c)).unwrap_err(),
        Error::Unsupported {
            offset,
            record: 32,
            name: "XELEMENT"
        }
    );
}

#[test]
fn malformed_and_truncated_records_report_file_offsets() {
    let fixture = include_bytes!("fixtures/wires.oas");
    for cut in 0..fixture.len() {
        let error = Library::from_bytes(&fixture[..cut]).unwrap_err();
        assert!(
            error.to_string().contains("byte"),
            "{error} for prefix {cut}"
        );
    }
    let offset = start(false).len() + 5;
    for (id, name) in [
        (32, "XELEMENT"),
        (32, "XELEMENT"),
        (33, "XGEOMETRY"),
        (127, "unknown"),
    ] {
        assert_eq!(
            Library::from_bytes(&stream(&cell(&[id as u8]))).unwrap_err(),
            Error::Unsupported {
                offset,
                record: id,
                name
            }
        );
    }
    let mut bad = stream(&cell(&[]));
    bad.push(0);
    assert!(matches!(
        Library::from_bytes(&bad),
        Err(Error::Invalid { .. })
    ));
    let mut b = start(false);
    b.extend(cell(&[]));
    assert_eq!(
        Library::from_bytes(&b).unwrap_err(),
        Error::Truncated { offset: b.len() }
    );
    let mut invalid = start(false);
    invalid[22] = 2; // first table's strict flag
    assert!(matches!(
        Library::from_bytes(&[invalid, end(false)].concat()),
        Err(Error::Invalid { offset: 22, .. })
    ));
    let mut overflow = vec![13];
    overflow.extend([0xff; 9]);
    overflow.push(2);
    assert!(matches!(
        Library::from_bytes(&stream(&overflow)),
        Err(Error::Invalid { .. })
    ));
}

#[test]
fn end_validation_checks_the_file_through_the_scheme_byte() {
    let records = cell(&[20, 0x63, 68, 20, 12, 10]);
    // Independent signatures from Python's zlib.crc32 and sum over all
    // preceding bytes, including the END record's validation scheme.
    for (scheme, signature, what) in [
        (1, 0xb808_a416u32, "CRC32 validation signature mismatch"),
        (2, 0x0000_8305, "checksum32 validation signature mismatch"),
    ] {
        let mut bytes = stream(&records);
        let signature_offset = bytes.len() - 4;
        bytes.truncate(signature_offset - 2);
        bytes.extend([0, scheme]); // terminate the padding string length
        bytes.extend(signature.to_le_bytes());
        assert_eq!(
            Library::from_bytes(&bytes).unwrap().cells().next(),
            Some("TOP")
        );

        for changed in [start(false).len() + records.len() - 1, signature_offset] {
            let mut damaged = bytes.clone();
            damaged[changed] ^= 1;
            assert_eq!(
                Library::from_bytes(&damaged).unwrap_err(),
                Error::Invalid {
                    offset: signature_offset,
                    what,
                }
            );
        }
    }
}

#[test]
fn declared_sizes_coordinates_and_repetition_counts_are_bounded() {
    let over_block = [vec![34, 0], uint(oasis::CBLOCK_LIMIT as u64 + 1), vec![1]].concat();
    let over_ratio = [
        vec![34, 0],
        uint(oasis::CBLOCK_RATIO as u64 + 1),
        vec![1, 0],
    ]
    .concat();
    let too_many = cell(
        &[
            vec![20, 0x67, 68, 20, 2, 2, 2],
            uint((1 << 20) - 1),
            vec![3],
        ]
        .concat(),
    );
    let grid = cell(
        &[
            vec![20, 0x67, 68, 20, 2, 2, 1],
            uint(1023),
            uint(1023),
            vec![3, 3],
        ]
        .concat(),
    );
    let over_points = cell(&[vec![21, 0x23, 68, 20, 0], uint((1 << 24) + 1)].concat());
    let far = cell(&[vec![20, 0x73, 68, 20, 2, 2], uint(2 * (1 << 40) + 2)].concat());
    for (b, what) in [
        (over_block, "inflated block bytes"),
        (over_ratio, "CBLOCK expansion ratio"),
        (too_many, "repetition members"),
        (grid, "repetition members"),
        (over_points, "points in a list"),
        (far, "coordinate magnitude"),
    ] {
        assert!(
            matches!(Library::from_bytes(&stream(&b)),Err(Error::Limit{what:got,..}) if got==what),
            "{what}"
        );
    }
    let mut short = block(&cell(&[20, 0x63, 68, 20, 8, 6]));
    short[2] -= 1; // real output is larger than the declared limit
    for b in [short, block(&block(&cell(&[]))), vec![34, 0, 1, 1, 255]] {
        assert!(matches!(
            Library::from_bytes(&stream(&b)),
            Err(Error::Invalid { .. })
        ));
    }
}

#[test]
fn element_point_and_name_budgets_include_modal_repetitions() {
    // The second rectangle reuses the offsets of the first.
    let rectangles = [
        vec![20, 0x67, 68, 20, 1, 1, 2],
        uint(1 << 19),
        vec![2, 20, 4, 0],
    ]
    .concat();
    // One modal polygon accounts for every point in each repeated instance.
    let polygon = [
        vec![21, 0x27, 68, 20, 3],
        uint(4096),
        vec![8; 4096],
        vec![2],
        uint(4096),
        vec![2],
    ]
    .concat();
    // The name is resolved and its expanded cost checked before any copies.
    let texts = [
        vec![19, 0x47],
        string(&vec![b'L'; 65536]),
        vec![68, 5, 2],
        uint(1 << 14),
        vec![2],
    ]
    .concat();
    for (b, label) in [
        (rectangles, "elements after repetitions"),
        (polygon, "materialized points"),
        (texts, "materialized name bytes"),
    ] {
        assert!(
            matches!(Library::from_bytes(&stream(&cell(&b))),
                         Err(Error::Limit{what,..}) if what==label),
            "{label}"
        );
    }
}

#[test]
fn decompression_consumes_exactly_one_block_and_continues_the_stream() {
    let mut b = block(&[]);
    b.extend(block(&cell(&[20, 0x63, 68, 20, 4, 8])));
    b.extend([20, 0x10, 20]); // modal rectangle at (10,0), outside its CBLOCK
    let lib = Library::from_bytes(&stream(&b)).unwrap();
    let out = lib.read(&stackup(), &LayerMap::default()).unwrap();
    assert_eq!(
        outline(&out.layout, 1),
        sorted(&[(10, 0), (14, 0), (14, 8), (10, 8)])
    );
    let mut trailing = block(&[0; 3]);
    trailing[3] += 1;
    trailing.push(0);
    assert!(matches!(
        Library::from_bytes(&stream(&trailing)),
        Err(Error::Invalid { .. })
    ));
}

#[test]
fn a_transform_rounded_to_unit_scale_is_still_refused() {
    let mut b = cell(&[18, 0x84, 1, b'L', 4]); // PLACEMENT with inline name and rational magnification.
    b.extend(uint((1 << 54) + 1));
    b.extend(uint(1 << 54));
    b.extend([14, 1, b'L', 20, 0x63, 68, 20, 4, 8]);
    let lib = Library::from_bytes(&stream(&b)).unwrap();
    assert!(matches!(
        lib.read(&stackup(), &LayerMap::default()),
        Err(gds::Error::UnsupportedMagnification { .. })
    ));
}

#[test]
fn deterministic_mutations_of_records_and_fixture_parse_without_panicking() {
    let fixture = include_bytes!("fixtures/wires.oas");
    let mut seed = 0x1829_3a4bu32;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        seed
    };
    for _ in 0..512 {
        let n = next() % 60;
        let records: Vec<_> = (0..n).map(|_| next() as u8).collect();
        let _ = Library::from_bytes(&stream(&cell(&records)));
        let mut changed = fixture.to_vec();
        let i = oasis::SIGNATURE.len() + next() as usize % (fixture.len() - oasis::SIGNATURE.len());
        changed[i] ^= 1 << (next() % 8);
        let _ = Library::from_bytes(&changed);
    }
}
