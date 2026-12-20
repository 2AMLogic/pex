//! Acceptance tests for `pex::resistance`.
//!
//! Every coordinate in this file is a micrometre. The extracted resistances
//! depend only on coordinate ratios, so the unit matters for the geometry a
//! test cites and for the sheet current density, never for the ohms.

use pex::resistance::{
    extract, Conductor, Error, Extraction, MeshControl, Point, RefineRegion, Solver, Terminal,
};

const R_SQ: f64 = 0.03;

fn rect(x0: i64, y0: i64, x1: i64, y1: i64) -> Vec<Point> {
    vec![
        Point::new(x0, y0),
        Point::new(x1, y0),
        Point::new(x1, y1),
        Point::new(x0, y1),
    ]
}

fn edge_terminal(name: &str, start: (i64, i64), end: (i64, i64)) -> Terminal {
    Terminal::edge(name, Point::new(start.0, start.1), Point::new(end.0, end.1))
}

/// The base mesh, every interval cut so that no cell edge exceeds `size`.
fn cells(size: f64) -> MeshControl {
    MeshControl {
        max_cell: size,
        regions: Vec::new(),
    }
}

/// The default mesh: the base cells between consecutive input coordinates.
fn base_mesh() -> MeshControl {
    MeshControl::default()
}

fn conductor(outline: Vec<Point>, terminals: Vec<Terminal>) -> Conductor {
    Conductor {
        sheet_resistance: R_SQ,
        outline,
        holes: Vec::new(),
        terminals,
    }
}

/// A 90-degree bend of leg width 10 µm: a horizontal leg 60 µm long joined to
/// a vertical leg 60 µm long, inner corner at (50, 10), outer corner at
/// (60, 0). Terminal `a` is the full-width left end, terminal `b` the
/// full-width top end.
fn bend() -> Conductor {
    let outline = vec![
        Point::new(0, 0),
        Point::new(60, 0),
        Point::new(60, 60),
        Point::new(50, 60),
        Point::new(50, 10),
        Point::new(0, 10),
    ];
    conductor(
        outline,
        vec![
            edge_terminal("a", (0, 0), (0, 10)),
            edge_terminal("b", (60, 60), (50, 60)),
        ],
    )
}

/// Squares between `a` and `b` of the bend, after removing the two straight
/// legs. Each leg runs from its terminal to the reference plane through the
/// inner corner, 50 µm for both legs, so the legs contribute 10 squares.
fn bend_corner_squares(cell: f64) -> f64 {
    let result = extract(&bend(), &cells(cell), &Solver::default()).unwrap();
    let r_ab = result.effective_resistance_at(0, 1);
    r_ab / R_SQ - 10.0
}

/// A 40 µm by 10 µm strap carrying two 20 µm long, 1 µm wide longitudinal
/// slots at y in [3, 4] and y in [6, 7], from x = 10 to x = 30. They leave
/// three ribs, 3, 2 and 3 µm wide, joined by full-width metal at both ends.
/// The full-width ends are the terminals.
fn slotted_strap() -> Conductor {
    Conductor {
        sheet_resistance: R_SQ,
        outline: rect(0, 0, 40, 10),
        holes: vec![rect(10, 3, 30, 4), rect(10, 6, 30, 7)],
        terminals: vec![
            edge_terminal("a", (0, 0), (0, 10)),
            edge_terminal("b", (40, 10), (40, 0)),
        ],
    }
}

fn plain_strap() -> Conductor {
    conductor(
        rect(0, 0, 40, 10),
        vec![
            edge_terminal("a", (0, 0), (0, 10)),
            edge_terminal("b", (40, 10), (40, 0)),
        ],
    )
}

/// Mesh of one square micrometre cells, with the 4 µm wide columns around
/// both slot ends meshed at `1 / local` micrometres and nothing else refined.
fn slot_end_mesh(local: usize) -> MeshControl {
    MeshControl {
        max_cell: 1.0,
        regions: vec![
            RefineRegion::new(Point::new(8, 0), Point::new(12, 10), 1.0 / local as f64),
            RefineRegion::new(Point::new(28, 0), Point::new(32, 10), 1.0 / local as f64),
        ],
    }
}

/// A 20 µm square plate with a full-width terminal on its left and right
/// sides and a terminal on the middle of its bottom side.
fn three_terminal_plate() -> Conductor {
    conductor(
        rect(0, 0, 20, 20),
        vec![
            edge_terminal("left", (0, 20), (0, 0)),
            edge_terminal("right", (20, 0), (20, 20)),
            edge_terminal("bottom", (6, 0), (14, 0)),
        ],
    )
}

/// A 20 µm square plate carrying two 5 µm by 5 µm contact rectangles in
/// its bottom left corner, abutting along `x = 5` for `y` in [0, 5].
fn abutting_plate() -> Conductor {
    conductor(
        rect(0, 0, 20, 20),
        vec![
            Terminal::rect("a", Point::new(0, 0), Point::new(5, 5)),
            Terminal::rect("b", Point::new(5, 0), Point::new(10, 5)),
        ],
    )
}

/// Panics unless extracting `conductor` on `mesh` reports
/// `Error::OverlappingTerminals(expected)`.
fn assert_overlap(conductor: &Conductor, mesh: &MeshControl, expected: (usize, usize)) {
    match extract(conductor, mesh, &Solver::default()) {
        Err(Error::OverlappingTerminals(a, b)) => assert_eq!((a, b), expected),
        other => panic!("expected OverlappingTerminals{expected:?}, got {other:?}"),
    }
}

#[test]
fn straight_bar_full_end_contacts_matches_rsq_l_over_w() {
    // 100 µm by 5 µm bar: 20 squares, expected 0.6 ohm at 0.03 ohm per
    // square, on the base mesh and on two refined ones.
    let bar = conductor(
        rect(0, 0, 100, 5),
        vec![
            edge_terminal("a", (0, 0), (0, 5)),
            edge_terminal("b", (100, 5), (100, 0)),
        ],
    );
    for divisions in [1usize, 4, 13] {
        let result = extract(&bar, &cells(5.0 / divisions as f64), &Solver::default()).unwrap();
        let r = result.effective_resistance_at(0, 1);
        assert!(
            (r - 0.6).abs() <= 0.001 * 0.6,
            "divisions {divisions}: R_ab = {r}, expected 0.6 within 0.1%"
        );
        let y = result.conductance_at(0, 0);
        assert!((y - 1.0 / 0.6).abs() <= 0.001 / 0.6, "G_aa = {y}");
    }
}

#[test]
fn straight_bar_is_exact_on_elongated_cells() {
    // Ten 10 µm by 5 µm cells in series: 2 squares each, 20 squares in all.
    // A largest cell of 10 µm cuts the base interval 100 by 5 into ten
    // columns and leaves the single row.
    let bar = conductor(
        rect(0, 0, 100, 5),
        vec![
            edge_terminal("a", (0, 0), (0, 5)),
            edge_terminal("b", (100, 5), (100, 0)),
        ],
    );
    let result = extract(&bar, &cells(10.0), &Solver::default()).unwrap();
    assert_eq!(result.diagnostics.cells, 10);
    let r = result.effective_resistance_at(0, 1);
    assert!((r - 0.6).abs() <= 1e-9 * 0.6, "R_ab = {r}");
}

#[test]
fn rectangle_terminal_is_an_equipotential_region() {
    // The 100 µm bar carries two 10 µm deep full-width contact rectangles at
    // its ends. Only the 80 µm between them conducts: 16 squares.
    let bar = Conductor {
        sheet_resistance: R_SQ,
        outline: rect(0, 0, 100, 5),
        holes: Vec::new(),
        terminals: vec![
            Terminal::rect("a", Point::new(0, 0), Point::new(10, 5)),
            Terminal::rect("b", Point::new(90, 0), Point::new(100, 5)),
        ],
    };
    let result = extract(&bar, &cells(1.0), &Solver::default()).unwrap();
    let r = result.effective_resistance_at(0, 1);
    let expected = 16.0 * R_SQ;
    assert!(
        (r - expected).abs() <= 1e-9 * expected,
        "R_ab = {r}, expected {expected}"
    );
}

#[test]
fn bend_corner_term_converges_to_conformal_mapping_value() {
    // Reference: the conformal-mapping corner term for an equal-width 90
    // degree bend. The classical published treatment of bends in thin-film
    // resistors is P. M. Hall, "Resistance calculations for thin film
    // patterns", Thin Solid Films 1(4) (1968) 277-295,
    // doi:10.1016/0040-6090(68)90046-1; the benchmark value is 0.559 squares
    // with a 0.015 square band.
    //
    // Geometry and terminals: see `bend`. Straight-leg accounting: each leg
    // is measured from its terminal edge to the reference plane through the
    // inner corner, which leaves the corner square unassigned; the corner
    // term is what that square contributes, so
    //
    //     R_ab / R_sq = (50 + 50) / 10 + corner.
    //
    // The finite-volume value approaches the corner term from above (0.5749,
    // 0.5651 and 0.5612 squares at 1, 0.5 and 0.25 µm cells on this mesh).
    // The band is checked on the two finest meshes and the sequence is
    // required to keep decreasing.
    let corners = [1.0, 0.5, 0.25].map(bend_corner_squares);
    eprintln!("bend corner squares: {corners:?}");
    assert!(
        corners[0] > corners[1] && corners[1] > corners[2],
        "not decreasing: {corners:?}"
    );
    for (cell, corner) in [0.5, 0.25].iter().zip(&corners[1..]) {
        assert!(
            (corner - 0.559).abs() <= 0.015,
            "cell {cell} um: corner term {corner} outside 0.559 +/- 0.015"
        );
    }
}

fn slotted_resistance(mesh: &MeshControl) -> f64 {
    let result = extract(&slotted_strap(), mesh, &Solver::default()).unwrap();
    result.effective_resistance_at(0, 1)
}

/// Lower bound on the ratio of the peak sheet current density at the slot
/// tips to the largest density anywhere else in the strap (measured 1.23 and
/// 1.49 at `1 / 4` and `1 / 8` µm cells around the tips).
const CROWDING_RATIO_FLOOR: f64 = 1.2;

#[test]
fn slotted_strap_is_bracketed_and_converges_under_local_refinement() {
    // With full-width equipotential ends the slot-free strap is 4 squares and
    // a strap whose slots run its whole length is 40 / (10 - 2) = 5 squares of
    // parallel ribs. Growing a conductor with fixed terminals can only lower
    // its resistance, so the finite slots must land strictly between the two:
    //
    //     R_plain < R_slotted < R_sq * 5.
    let r_plain = {
        let result = extract(&plain_strap(), &cells(1.0), &Solver::default()).unwrap();
        result.effective_resistance_at(0, 1)
    };
    assert!(
        (r_plain - 4.0 * R_SQ).abs() <= 1e-9 * r_plain,
        "R_plain = {r_plain}"
    );

    let resistances = [1usize, 2, 4, 8].map(|local| {
        let r = slotted_resistance(&slot_end_mesh(local));
        assert!(r_plain < r && r < 5.0 * R_SQ, "local {local}: R = {r}");
        r
    });
    eprintln!("slotted strap resistances: {resistances:?}");

    // Refining only the slot ends: every halving of the tip cell changes
    // the resistance less than the previous one did, and the last change is
    // below a tenth of a percent.
    let steps: Vec<f64> = resistances
        .windows(2)
        .map(|w| ((w[1] - w[0]) / w[1]).abs())
        .collect();
    eprintln!("successive relative changes: {steps:?}");
    assert!(
        steps[0] > steps[1] && steps[1] > steps[2],
        "changes not shrinking: {steps:?}"
    );
    assert!(
        steps[2] <= 1e-3,
        "last relative change {} too large",
        steps[2]
    );
}

#[test]
fn slotted_strap_current_crowds_at_slot_ends() {
    // Drive 1 V across the strap and look at the sheet current density in
    // each cell. The current enters the full width, has to squeeze past the
    // slot tips into the middle rib, and the density peaks in the cells
    // touching a tip, above the largest density anywhere else in the strap.
    // The corner of a slot tip is a 270 degree angle, where the gradient of
    // the potential diverges as r^(-1/3), so the peak keeps growing as the
    // tip cells shrink (measured 1.23 at 1/4 µm and 1.49 at 1/8 µm).
    let ratios = [4usize, 8].map(|local| {
        let result = extract(&slotted_strap(), &slot_end_mesh(local), &Solver::default()).unwrap();
        let field = result.field(&[1.0, 0.0]).unwrap();
        let (peak, j_peak) = field.peak_current_density();
        let (x, y) = result.cell_centre(peak);
        let mut elsewhere = 0.0f64;
        for (k, j) in field.current_density.iter().enumerate() {
            let (cx, _) = result.cell_centre(k);
            if !(8.0..=12.0).contains(&cx) && !(28.0..=32.0).contains(&cx) {
                elsewhere = elsewhere.max((j[0] * j[0] + j[1] * j[1]).sqrt());
            }
        }
        eprintln!(
            "tip cells 1/{local} um: peak {j_peak} A/um at ({x}, {y}), elsewhere {elsewhere} A/um"
        );
        let tips = [
            (10.0, 3.0),
            (10.0, 4.0),
            (10.0, 6.0),
            (10.0, 7.0),
            (30.0, 3.0),
            (30.0, 4.0),
            (30.0, 6.0),
            (30.0, 7.0),
        ];
        assert!(
            tips.iter()
                .any(|&(tx, ty)| ((x - tx).powi(2) + (y - ty).powi(2)).sqrt() <= 1.0),
            "peak at ({x}, {y}) is not within 1 um of a slot tip"
        );
        let ratio = j_peak / elsewhere;
        assert!(
            ratio >= CROWDING_RATIO_FLOOR,
            "peak {j_peak} vs elsewhere {elsewhere}"
        );
        ratio
    });
    assert!(
        ratios[0] < ratios[1],
        "peak ratio not growing under refinement: {ratios:?}"
    );
}

#[test]
fn hole_is_preserved_and_insulated() {
    // A 10 µm by 5 µm hole in a 45 µm by 15 µm bar. Under refinement the
    // hole keeps its outline and its cells stay out of the mesh, and the
    // current has to go around it. The base mesh is 3 by 3 cells of 15 µm,
    // 10 µm, 20 µm by 5 µm, the middle one the hole; cells of `5 / d` µm
    // leave `9 d` columns and `3 d` rows, less `2 d^2` hole cells, so
    // `25 d^2` conducting cells, every one an unknown.
    let bar = Conductor {
        sheet_resistance: R_SQ,
        outline: rect(0, 0, 45, 15),
        holes: vec![rect(15, 5, 25, 10)],
        terminals: vec![
            edge_terminal("a", (0, 0), (0, 15)),
            edge_terminal("b", (45, 15), (45, 0)),
        ],
    };
    for d in [1usize, 2, 4] {
        let result = extract(&bar, &cells(5.0 / d as f64), &Solver::default()).unwrap();
        assert_eq!(result.diagnostics.cells, 25 * d * d);
        assert_eq!(result.diagnostics.unknowns, 25 * d * d);
        let r = result.effective_resistance_at(0, 1);
        assert!(r > 3.0 * R_SQ, "d {d}: R = {r} not above the plain bar");
    }
}

#[test]
fn three_terminal_bar_matches_its_series_network() {
    // The 100 µm bar with full-width end contacts 5 µm deep and a third
    // terminal that shorts the whole cross-section at x in [35, 40]. The
    // reduction is two resistors in series: 30 µm (6 squares) between `a` and
    // `c`, 55 µm (11 squares) between `c` and `b`, no direct `a` to `b`
    // coupling, so no `a`-`b` SPICE edge.
    let bar = Conductor {
        sheet_resistance: R_SQ,
        outline: rect(0, 0, 100, 5),
        holes: Vec::new(),
        terminals: vec![
            Terminal::rect("a", Point::new(0, 0), Point::new(5, 5)),
            Terminal::rect("b", Point::new(95, 0), Point::new(100, 5)),
            Terminal::rect("c", Point::new(35, 0), Point::new(40, 5)),
        ],
    };
    let result = extract(&bar, &cells(1.0), &Solver::default()).unwrap();
    let g1 = 1.0 / (6.0 * R_SQ);
    let g2 = 1.0 / (11.0 * R_SQ);
    let expected = [[g1, 0.0, -g1], [0.0, g2, -g2], [-g1, -g2, g1 + g2]];
    let scale = g1;
    for (i, row) in expected.iter().enumerate() {
        for (j, want) in row.iter().enumerate() {
            let got = result.conductance_at(i, j);
            assert!(
                (got - want).abs() <= 1e-9 * scale,
                "G[{i}][{j}] = {got}, expected {want}"
            );
        }
    }
    let cases = [(0, 1, 17.0 * R_SQ), (0, 2, 6.0 * R_SQ), (1, 2, 11.0 * R_SQ)];
    for (i, j, want) in cases {
        let got = result.effective_resistance_at(i, j);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "R[{i}][{j}] = {got}, expected {want}"
        );
    }
    assert_eq!(
        result.edges.len(),
        2,
        "a-c and c-b only: {:?}",
        result.edges
    );
}

#[test]
fn three_terminal_plate_is_reciprocal_passive_and_conserving() {
    // Tolerances, relative to the largest diagonal of the nodal conductance
    // matrix: reciprocity and zero row sums to 1e-9, branch conductances
    // non-negative after the solver-tolerance enforcement.
    let result = extract(&three_terminal_plate(), &cells(1.0), &Solver::default()).unwrap();
    let n = result.terminal_count();
    let scale = (0..n)
        .map(|i| result.conductance_at(i, i))
        .fold(0.0, f64::max);
    assert!(scale > 0.0);
    eprintln!("plate diagnostics: {:?}", result.diagnostics);

    for i in 0..n {
        for j in 0..n {
            let y_ij = result.conductance_at(i, j);
            let y_ji = result.conductance_at(j, i);
            assert!(
                (y_ij - y_ji).abs() <= 1e-9 * scale,
                "G[{i}][{j}] = {y_ij}, G[{j}][{i}] = {y_ji}"
            );
            if i != j {
                assert!(
                    y_ij <= 0.0,
                    "G[{i}][{j}] = {y_ij} is a negative branch conductance"
                );
            } else {
                assert!(y_ij >= 0.0, "G[{i}][{i}] = {y_ij}");
            }
        }
        let row_sum: f64 = (0..n).map(|j| result.conductance_at(i, j)).sum();
        assert!(row_sum.abs() <= 1e-9 * scale, "row {i} sums to {row_sum}");
    }
    assert!(result.diagnostics.symmetry_error <= 1e-9 * scale);
    assert!(result.diagnostics.passivity_correction <= 1e-9 * scale);

    // A unit current into `left` and out of `right` leaves `bottom` floating.
    let i = 0;
    let j = 1;
    let r_ij = result.effective_resistance_at(i, j);
    assert!(r_ij > 0.0);
    for k in 0..n {
        if k != i && k != j {
            // Effective resistances are a metric on the terminals.
            let r_ik = result.effective_resistance_at(i, k);
            let r_jk = result.effective_resistance_at(j, k);
            assert!(
                r_ik <= r_ij + r_jk + 1e-9 * r_ij,
                "{r_ik} > {r_ij} + {r_jk}"
            );
            assert!(r_ik > 0.0 && r_jk > 0.0);
        }
        assert_eq!(result.effective_resistance_at(k, k), 0.0);
    }
    // The floating potential pattern that defines R_ij reproduces the
    // excitation when the nodal matrix is applied to it: the reduction holds
    // to solver tolerance.
    let mut v = vec![0.0; n];
    for (k, v_k) in v.iter_mut().enumerate() {
        *v_k = (result.effective_resistance_at(j, k) - result.effective_resistance_at(i, k)) / 2.0;
    }
    assert!((v[i] - v[j] - r_ij).abs() <= 1e-9 * r_ij);
    for row in 0..n {
        let current: f64 = (0..n)
            .map(|col| result.conductance_at(row, col) * v[col])
            .sum();
        let want = if row == i {
            1.0
        } else if row == j {
            -1.0
        } else {
            0.0
        };
        assert!(
            (current - want).abs() <= 1e-9,
            "terminal {row} draws {current}"
        );
    }
}

#[test]
fn spice_edges_are_the_negated_off_diagonals() {
    let result = extract(&three_terminal_plate(), &cells(1.0), &Solver::default()).unwrap();
    assert_eq!(result.terminals, ["left", "right", "bottom"]);
    assert_eq!(result.edges.len(), 3);
    for edge in &result.edges {
        assert!(edge.a < edge.b, "edge endpoints must be ordered");
        assert!(edge.conductance > 0.0, "{edge:?}");
        assert!((edge.conductance - -result.conductance_at(edge.a, edge.b)).abs() <= 1e-12);
        assert!((edge.resistance - 1.0 / edge.conductance).abs() <= 1e-9 * edge.resistance);
    }
}

#[test]
fn rejects_non_positive_sheet_resistance() {
    let mut bar = plain_strap();
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        bar.sheet_resistance = bad;
        assert!(matches!(
            extract(&bar, &base_mesh(), &Solver::default()),
            Err(Error::SheetResistance(_))
        ));
    }
}

#[test]
fn rejects_self_intersecting_and_degenerate_outlines() {
    let ends = vec![
        edge_terminal("a", (0, 20), (0, 0)),
        edge_terminal("b", (20, 20), (20, 12)),
    ];
    // A "C" whose inner slot cuts through its spine: edge 2 crosses edge 7.
    let crossing = conductor(
        vec![
            Point::new(0, 0),
            Point::new(20, 0),
            Point::new(20, 8),
            Point::new(-2, 8),
            Point::new(-2, 12),
            Point::new(20, 12),
            Point::new(20, 20),
            Point::new(0, 20),
        ],
        ends.clone(),
    );
    assert!(matches!(
        extract(&crossing, &base_mesh(), &Solver::default()),
        Err(Error::SelfIntersecting {
            first: 2,
            second: 7
        })
    ));

    // A vertex of the notch touches the opposite side: the outline is not a
    // simple polygon.
    let pinched = conductor(
        vec![
            Point::new(0, 0),
            Point::new(20, 0),
            Point::new(20, 20),
            Point::new(12, 20),
            Point::new(12, 10),
            Point::new(8, 10),
            Point::new(8, 20),
            Point::new(0, 20),
        ],
        ends.clone(),
    );
    assert!(extract(&pinched, &base_mesh(), &Solver::default()).is_ok());
    let pinched = conductor(
        vec![
            Point::new(0, 0),
            Point::new(20, 0),
            Point::new(20, 20),
            Point::new(12, 20),
            Point::new(12, 0),
            Point::new(8, 0),
            Point::new(8, 20),
            Point::new(0, 20),
        ],
        ends.clone(),
    );
    assert!(matches!(
        extract(&pinched, &base_mesh(), &Solver::default()),
        Err(Error::SelfIntersecting {
            first: 0,
            second: 3
        })
    ));

    // A bow tie whose crossing edges have slope -1/2 and 1/2: they meet at
    // (5, 2.5), inside both.
    let bow_tie = conductor(
        vec![
            Point::new(0, 0),
            Point::new(10, 0),
            Point::new(0, 5),
            Point::new(10, 5),
        ],
        ends.clone(),
    );
    assert!(matches!(
        extract(&bow_tie, &base_mesh(), &Solver::default()),
        Err(Error::SelfIntersecting {
            first: 1,
            second: 3
        })
    ));

    // A zero-length edge.
    let repeated = conductor(
        vec![
            Point::new(0, 0),
            Point::new(10, 0),
            Point::new(10, 0),
            Point::new(4, 6),
        ],
        ends.clone(),
    );
    assert!(matches!(
        extract(&repeated, &base_mesh(), &Solver::default()),
        Err(Error::DegeneratePolygon {
            hole: None,
            index: 1
        })
    ));

    // An edge of slope 1/2 folding back onto its predecessor.
    let folded = conductor(
        vec![
            Point::new(0, 0),
            Point::new(10, 5),
            Point::new(0, 0),
            Point::new(10, 0),
        ],
        ends,
    );
    assert!(matches!(
        extract(&folded, &base_mesh(), &Solver::default()),
        Err(Error::DegeneratePolygon {
            hole: None,
            index: 1
        })
    ));
}

#[test]
fn rejects_bad_terminal_sets() {
    let base = plain_strap();
    let one = conductor(
        rect(0, 0, 40, 10),
        vec![edge_terminal("a", (0, 0), (0, 10))],
    );
    assert!(matches!(
        extract(&one, &base_mesh(), &Solver::default()),
        Err(Error::TooFewTerminals(1))
    ));

    let mut duplicate = base.clone();
    duplicate.terminals[1].name = "a".to_string();
    assert!(matches!(
        extract(&duplicate, &base_mesh(), &Solver::default()),
        Err(Error::DuplicateTerminal { index: 1, .. })
    ));

    let mut blank = base.clone();
    blank.terminals[0].name = String::new();
    assert!(matches!(
        extract(&blank, &base_mesh(), &Solver::default()),
        Err(Error::BlankTerminalName(0))
    ));

    let mut zero_length = base.clone();
    zero_length.terminals[0] = edge_terminal("a", (0, 5), (0, 5));
    assert!(matches!(
        extract(&zero_length, &base_mesh(), &Solver::default()),
        Err(Error::DegenerateTerminal(0))
    ));

    // An edge terminal of any slope must lie on the boundary: this one
    // leaves the corner at slope 2, into the strap.
    let mut diagonal_edge = base.clone();
    diagonal_edge.terminals[0] = edge_terminal("a", (0, 0), (1, 2));
    assert!(matches!(
        extract(&diagonal_edge, &base_mesh(), &Solver::default()),
        Err(Error::TerminalOffBoundary(0))
    ));

    // A terminal edge in the strap's interior carries no boundary cells.
    let mut interior = base.clone();
    interior.terminals[0] = edge_terminal("a", (20, 0), (20, 10));
    assert!(matches!(
        extract(&interior, &base_mesh(), &Solver::default()),
        Err(Error::TerminalOffBoundary(0))
    ));

    // A terminal edge outside the conductor.
    let mut outside = base.clone();
    outside.terminals[0] = edge_terminal("a", (0, 0), (0, -5));
    assert!(matches!(
        extract(&outside, &base_mesh(), &Solver::default()),
        Err(Error::TerminalOffBoundary(0))
    ));

    // Both terminals on the same end edge.
    let mut overlap = base.clone();
    overlap.terminals[1] = edge_terminal("b", (0, 0), (0, 5));
    assert!(matches!(
        extract(&overlap, &base_mesh(), &Solver::default()),
        Err(Error::OverlappingTerminals(0, 1))
    ));

    // A contact rectangle that misses the conductor.
    let mut missing = base.clone();
    missing.terminals[0] = Terminal::rect("a", Point::new(0, 12), Point::new(5, 15));
    assert!(matches!(
        extract(&missing, &base_mesh(), &Solver::default()),
        Err(Error::TerminalOutsideConductor(0))
    ));
}

#[test]
fn rejects_geometry_and_mesh_faults() {
    // A hole reaching the outline splits the bar, which a hole may not do.
    let mut touching = plain_strap();
    touching.holes = vec![rect(10, 0, 20, 5)];
    assert!(matches!(
        extract(&touching, &base_mesh(), &Solver::default()),
        Err(Error::HoleTouchesBoundary { hole: 0 })
    ));

    // A hole overlapping another hole.
    let mut nested = slotted_strap();
    nested.holes[1] = rect(12, 2, 20, 7);
    assert!(matches!(
        extract(&nested, &base_mesh(), &Solver::default()),
        Err(Error::HoleTouchesBoundary { hole: 1 })
    ));

    let mut outer_first = plain_strap();
    outer_first.holes = vec![rect(10, 1, 30, 9), rect(15, 3, 20, 7)];
    assert!(matches!(
        extract(&outer_first, &base_mesh(), &Solver::default()),
        Err(Error::HoleTouchesBoundary { hole: 1 })
    ));

    let mut inner_first = plain_strap();
    inner_first.holes = vec![rect(15, 3, 20, 7), rect(10, 1, 30, 9)];
    assert!(matches!(
        extract(&inner_first, &base_mesh(), &Solver::default()),
        Err(Error::HoleTouchesBoundary { hole: 1 })
    ));

    // Two holes meeting at the one corner (20, 5), in each of the four
    // arrangements. The extent of each ends where the other begins on both
    // axes, so they touch without overlapping.
    for holes in [
        [rect(10, 1, 20, 5), rect(20, 5, 30, 9)],
        [rect(20, 5, 30, 9), rect(10, 1, 20, 5)],
        [rect(20, 1, 30, 5), rect(10, 5, 20, 9)],
        [rect(10, 5, 20, 9), rect(20, 1, 30, 5)],
    ] {
        let mut corner = plain_strap();
        corner.holes = holes.to_vec();
        assert!(matches!(
            extract(&corner, &base_mesh(), &Solver::default()),
            Err(Error::HoleTouchesBoundary { hole: 1 })
        ));
    }

    let mut exterior = plain_strap();
    exterior.holes = vec![rect(50, 2, 60, 8)];
    assert!(matches!(
        extract(&exterior, &base_mesh(), &Solver::default()),
        Err(Error::HoleTouchesBoundary { hole: 0 })
    ));

    // A hole with a zero-length edge.
    let mut skew = plain_strap();
    skew.holes = vec![vec![
        Point::new(10, 2),
        Point::new(20, 2),
        Point::new(20, 2),
        Point::new(15, 8),
        Point::new(10, 8),
    ]];
    assert!(matches!(
        extract(&skew, &base_mesh(), &Solver::default()),
        Err(Error::DegeneratePolygon {
            hole: Some(0),
            index: 1
        })
    ));

    // A vertex beyond the coordinate limit.
    let far = conductor(
        vec![
            Point::new(0, 0),
            Point::new(i64::MIN, 0),
            Point::new(1 << 50, 10),
            Point::new(0, 10),
        ],
        plain_strap().terminals,
    );
    assert!(matches!(
        extract(&far, &base_mesh(), &Solver::default()),
        Err(Error::CoordinateOutOfRange { index: 1, .. })
    ));

    for bad in [0.0, -1.0, f64::NAN, f64::NEG_INFINITY] {
        assert!(matches!(
            extract(&plain_strap(), &cells(bad), &Solver::default()),
            Err(Error::InvalidMesh)
        ));
    }

    let mut reversed = slot_end_mesh(2);
    reversed.regions[0] = RefineRegion::new(Point::new(12, 2), Point::new(8, 8), 0.5);
    assert!(matches!(
        extract(&slotted_strap(), &reversed, &Solver::default()),
        Err(Error::InvalidMesh)
    ));

    let huge = cells(1e-4);
    assert!(matches!(
        extract(&plain_strap(), &huge, &Solver::default()),
        Err(Error::MeshTooLarge(_))
    ));
}

#[test]
fn disjoint_holes_whose_extents_overlap_extract() {
    // Two triangular holes of 8 µm legs in the 20 µm square plate. Their
    // extents overlap on the square x in [8, 10], y in [8, 10], but the first
    // hole lies below x + y = 12 and the second above x + y = 16, so they are
    // disjoint and neither contains the other. The holes leave the plain
    // plate's one square behind: removing metal can only raise the resistance.
    let mut plate = conductor(
        rect(0, 0, 20, 20),
        vec![
            edge_terminal("left", (0, 20), (0, 0)),
            edge_terminal("right", (20, 0), (20, 20)),
        ],
    );
    plate.holes = vec![
        vec![Point::new(2, 2), Point::new(10, 2), Point::new(2, 10)],
        vec![Point::new(8, 8), Point::new(16, 8), Point::new(16, 16)],
    ];
    let result = extract(&plate, &base_mesh(), &Solver::default()).unwrap();
    let r = result.effective_resistance_at(0, 1);
    assert!(r > R_SQ, "R_ab = {r}, not above the plain plate");
}

#[test]
fn rejects_out_of_range_or_overlapping_terminals() {
    let mut far = plain_strap();
    far.terminals[1] = edge_terminal("b", (1 << 60, 10), (1 << 60, 0));
    assert!(matches!(
        extract(&far, &base_mesh(), &Solver::default()),
        Err(Error::CoordinateOutOfRange { index: 1, .. })
    ));

    // Two contact rectangles covering the 10 µm by 10 µm plate between them
    // abut along x = 4: one node, reported before any solve.
    let covered = Conductor {
        sheet_resistance: R_SQ,
        outline: rect(0, 0, 10, 10),
        holes: Vec::new(),
        terminals: vec![
            Terminal::rect("a", Point::new(0, 0), Point::new(4, 10)),
            Terminal::rect("b", Point::new(4, 0), Point::new(10, 10)),
        ],
    };
    assert!(matches!(
        extract(&covered, &base_mesh(), &Solver::default()),
        Err(Error::OverlappingTerminals(0, 1))
    ));
}

#[test]
fn rejects_abutting_rectangle_terminals() {
    // Two patches of contact metal that touch are one node, so a finite
    // conductance between their cells would model two potentials where
    // there is one. Before this rule the plate extracted R_ab = 0.0254 ohm
    // through the metal above the patches (1 µm cells, default solver). The
    // rule is applied on the base grid, whose lines include every rectangle
    // edge, so refining the mesh never changes the verdict.
    for mesh in [base_mesh(), cells(1.0), cells(0.25)] {
        assert_overlap(&abutting_plate(), &mesh, (0, 1));
    }

    // The indices are in ascending order whatever the terminal order.
    let mut swapped = abutting_plate();
    swapped.terminals.swap(0, 1);
    assert_overlap(&swapped, &base_mesh(), (0, 1));

    // Stacked patches abut along y = 5 instead of x = 5.
    let stacked = conductor(
        rect(0, 0, 20, 20),
        vec![
            Terminal::rect("a", Point::new(0, 0), Point::new(5, 5)),
            Terminal::rect("b", Point::new(0, 5), Point::new(5, 10)),
        ],
    );
    assert_overlap(&stacked, &base_mesh(), (0, 1));

    // The abutting pair is reported by its own indices, not the first pair.
    let bar = conductor(
        rect(0, 0, 100, 5),
        vec![
            Terminal::rect("a", Point::new(0, 0), Point::new(5, 5)),
            Terminal::rect("c", Point::new(30, 0), Point::new(35, 5)),
            Terminal::rect("b", Point::new(5, 0), Point::new(10, 5)),
        ],
    );
    assert_overlap(&bar, &base_mesh(), (0, 2));
}

#[test]
fn consecutive_edge_terminals_sharing_an_endpoint_extract() {
    // Two edge terminals meeting at the point (5, 0) share no cell face:
    // each contacts its own cells and the plate couples them. With 1 µm
    // cells and the default solver this extracted R_ab = 0.026184391 ohm
    // before the rectangle shared-face rule existed; the rule must leave
    // it unchanged. The value is a regression anchor, not an accuracy
    // reference.
    let plate = conductor(
        rect(0, 0, 20, 20),
        vec![
            edge_terminal("a", (0, 0), (5, 0)),
            edge_terminal("b", (5, 0), (10, 0)),
        ],
    );
    let result = extract(&plate, &cells(1.0), &Solver::default()).unwrap();
    let r = result.effective_resistance_at(0, 1);
    assert!(r.is_finite() && r > 0.0, "R_ab = {r}");
    let measured = 0.026184391;
    assert!(
        (r - measured).abs() <= 1e-6 * measured,
        "R_ab = {r}, expected {measured}"
    );
}

#[test]
fn reports_nonconvergence_as_an_error() {
    let solver = Solver {
        tolerance: 1e-300,
        max_iterations: Some(3),
        passivity_tolerance: 1e-9,
    };
    match extract(&bend(), &cells(1.0), &solver) {
        Err(Error::NoConvergence {
            terminal,
            iterations,
            residual,
        }) => {
            assert_eq!(terminal, "a");
            assert_eq!(iterations, 3);
            assert!(residual > 0.0);
        }
        other => panic!("expected NoConvergence, got {other:?}"),
    }
}

#[test]
fn rotated_strip_converges_to_physical_aspect_ratio() {
    // L = 24 sqrt(2) µm, W = 6 sqrt(2) µm, full-width equipotential ends.
    for sign in [-1, 1] {
        let p = |x, y: i64| Point::new(x, sign * y);
        let bar = conductor(
            vec![p(0, 0), p(24, 24), p(18, 30), p(-6, 6)],
            vec![
                Terminal::edge("a", p(-6, 6), p(0, 0)),
                Terminal::edge("b", p(18, 30), p(24, 24)),
            ],
        );
        let mut previous = f64::INFINITY;
        for h in [3.0, 1.5, 0.75, 0.375] {
            let r = extract(&bar, &cells(h), &Solver::default()).unwrap();
            let error = (r.effective_resistance_at(0, 1) / (4.0 * R_SQ) - 1.0).abs();
            eprintln!("rotated strip slope {sign}, h={h} µm, relative error {error:.6e}");
            assert!(error < previous || error < 1e-10);
            previous = error;
        }
        assert!(previous < 0.015);
    }
}

/// A strip along `(run, rise)`: L = a·|(run, rise)| between its full-width
/// ends and W = b·|(run, rise)|, so `a / b` squares. Its long edges have
/// slope `rise / run` and its ends `-run / rise`.
fn oblique_strip(run: i64, rise: i64, a: i64, b: i64) -> Conductor {
    conductor(
        vec![
            Point::new(0, 0),
            Point::new(a * run, a * rise),
            Point::new(a * run - b * rise, a * rise + b * run),
            Point::new(-b * rise, b * run),
        ],
        vec![
            edge_terminal("a", (-b * rise, b * run), (0, 0)),
            edge_terminal(
                "b",
                (a * run - b * rise, a * rise + b * run),
                (a * run, a * rise),
            ),
        ],
    )
}

/// A trace tapering linearly from 4 µm wide at `x = 0` to 10 µm at `x = 24`,
/// each side at slope 1/8, with full-width end contacts.
fn tapered_trace() -> Conductor {
    conductor(
        vec![
            Point::new(0, -2),
            Point::new(24, -5),
            Point::new(24, 5),
            Point::new(0, 2),
        ],
        vec![
            edge_terminal("a", (0, 2), (0, -2)),
            edge_terminal("b", (24, -5), (24, 5)),
        ],
    )
}

#[test]
fn oblique_strip_converges_to_physical_aspect_ratio() {
    // Slopes 3/4 and 4/3: neither a grid direction nor 45 degrees, L = 20 µm
    // and W = 5 µm. The error is that of the two-point flux (1) in the
    // cells cut by the oblique side walls, where the centroid connections
    // are skew to the openings. That layer carries a share of the current
    // path proportional to the cell edge, so each halving of the mesh takes
    // the error down by at least a quarter (measured: to 0.61, 0.54, 0.52
    // and 0.51 of it).
    for (run, rise) in [(4, 3), (3, 4)] {
        let bar = oblique_strip(run, rise, 4, 1);
        let mut previous = f64::INFINITY;
        for h in [3.0, 1.5, 0.75, 0.375, 0.1875] {
            let r = extract(&bar, &cells(h), &Solver::default()).unwrap();
            let error = (r.effective_resistance_at(0, 1) / (4.0 * R_SQ) - 1.0).abs();
            eprintln!("oblique strip slope {rise}/{run}, h={h} µm, relative error {error:.6e}");
            assert!(
                error < previous || error < 1e-10,
                "h {h}: error {error} not below {previous}"
            );
            assert!(
                error <= 0.75 * previous,
                "h {h}: error {error} is more than three quarters of {previous}"
            );
            previous = error;
        }
        assert!(previous < 0.012, "finest mesh: error {previous}");
    }
}

#[test]
fn strips_of_many_slopes_converge_from_below() {
    // Directions from near axial to steep, either way up, on meshes of
    // W / 2 and W / 4 cells. Halving the mesh takes every error down by at
    // least a quarter, and the coarse error stays within 12 % (measured:
    // 1.3 % to 9.1 %, ratios 0.53 to 0.62).
    let directions = [
        (2, 1),
        (1, 2),
        (3, 1),
        (1, 3),
        (3, 2),
        (2, 3),
        (5, 1),
        (1, 5),
        (5, 2),
        (2, 5),
        (5, 4),
        (4, 5),
        (7, 3),
        (3, 7),
        (11, 2),
        (2, 11),
    ];
    let mut worst = [0.0f64; 2];
    for (run, rise) in directions {
        for sign in [-1, 1] {
            let rise = sign * rise;
            let bar = oblique_strip(run, rise, 4, 1);
            let width = ((run * run + rise * rise) as f64).sqrt();
            let mut errors = [0.0f64; 2];
            for (k, error) in errors.iter_mut().enumerate() {
                let h = width / (2.0 * (k as f64 + 1.0));
                let r = extract(&bar, &cells(h), &Solver::default()).unwrap();
                *error = 1.0 - r.effective_resistance_at(0, 1) / (4.0 * R_SQ);
                assert!(*error > 0.0, "slope {rise}/{run}, h={h}: deficit {error}");
            }
            eprintln!(
                "strip slope {rise}/{run}, W/2 and W/4 cells: relative errors {:.5}, {:.5}",
                errors[0], errors[1]
            );
            assert!(
                errors[1] <= 0.75 * errors[0],
                "slope {rise}/{run}: {errors:?}"
            );
            worst[0] = worst[0].max(errors[0]);
            worst[1] = worst[1].max(errors[1] / errors[0]);
        }
    }
    eprintln!(
        "worst coarse error {:.5}, worst ratio {:.4}",
        worst[0], worst[1]
    );
    assert!(worst[0] < 0.12, "coarse error {}", worst[0]);
}

#[test]
fn tapered_trace_is_bracketed_and_converges_under_refinement() {
    // With straight, full-width contacts, adding metal lowers the resistance.
    // The bars of widths 4 and 10 bound the taper on every mesh.
    let [coarse, second, third, fine] = [2.0, 1.0, 0.5, 0.25].map(|h| {
        let result = extract(&tapered_trace(), &cells(h), &Solver::default()).unwrap();
        let r = result.effective_resistance_at(0, 1) / R_SQ;
        eprintln!("tapered trace h={h} µm: {r:.6} squares");
        assert!(2.4 < r && r < 6.0, "h={h}: {r} squares");
        r
    });
    let changes = [
        (second - coarse).abs(),
        (third - second).abs(),
        (fine - third).abs(),
    ];
    assert!(changes.windows(2).all(|d| d[1] < d[0]), "{changes:?}");
    assert!(changes[2] < 0.001 * fine, "finest change: {changes:?}");
}

/// A triangle whose sides have slopes 1/6, -8/9 and 10/3, each one a
/// full-edge terminal.
fn oblique_triangle() -> Conductor {
    conductor(
        vec![Point::new(0, 0), Point::new(12, 2), Point::new(3, 10)],
        vec![
            edge_terminal("a", (0, 0), (12, 2)),
            edge_terminal("b", (12, 2), (3, 10)),
            edge_terminal("c", (3, 10), (0, 0)),
        ],
    )
}

#[test]
fn three_terminal_oblique_polygon_is_reciprocal_passive_and_conserving() {
    // Tolerances relative to the largest diagonal of the nodal conductance
    // matrix: reciprocity and zero row sums to 1e-9, no positive branch
    // conductance, as for the Manhattan plate.
    for h in [f64::INFINITY, 0.5] {
        let result = extract(&oblique_triangle(), &cells(h), &Solver::default()).unwrap();
        let n = result.terminal_count();
        let scale = (0..n)
            .map(|i| result.conductance_at(i, i))
            .fold(0.0, f64::max);
        assert!(scale > 0.0);
        eprintln!("triangle h={h}: {:?}", result.diagnostics);

        for i in 0..n {
            for j in 0..n {
                let y_ij = result.conductance_at(i, j);
                let y_ji = result.conductance_at(j, i);
                assert!(
                    (y_ij - y_ji).abs() <= 1e-9 * scale,
                    "G[{i}][{j}] = {y_ij}, G[{j}][{i}] = {y_ji}"
                );
                if i != j {
                    assert!(
                        y_ij <= 0.0,
                        "G[{i}][{j}] = {y_ij} is a positive branch conductance"
                    );
                } else {
                    assert!(y_ij >= 0.0, "G[{i}][{i}] = {y_ij}");
                }
            }
            let row_sum: f64 = (0..n).map(|j| result.conductance_at(i, j)).sum();
            assert!(row_sum.abs() <= 1e-9 * scale, "row {i} sums to {row_sum}");
        }
        assert!(result.diagnostics.symmetry_error <= 1e-9 * scale);
        assert!(result.diagnostics.passivity_correction <= 1e-9 * scale);

        // Every pair is joined through the metal, so the SPICE network is
        // the complete triangle on the terminals.
        assert_eq!(result.edges.len(), 3);
        for edge in &result.edges {
            assert!(edge.conductance > 0.0, "{edge:?}");
        }

        // Effective resistances are a metric on the terminals.
        for i in 0..n {
            assert_eq!(result.effective_resistance_at(i, i), 0.0);
            for j in i + 1..n {
                let r_ij = result.effective_resistance_at(i, j);
                assert!(r_ij > 0.0, "R[{i}][{j}] = {r_ij}");
                for k in 0..n {
                    let (r_ik, r_jk) = (
                        result.effective_resistance_at(i, k),
                        result.effective_resistance_at(j, k),
                    );
                    assert!(
                        r_ik <= r_ij + r_jk + 1e-9 * r_ij,
                        "{r_ik} > {r_ij} + {r_jk}"
                    );
                }
            }
        }

        // The matrix is the response of the solved field: with `a` at 1 V
        // and the others at 0 V, the current into each terminal is its
        // row of column `a`, so `b` and `c` draw the same current when
        // `a` is driven as `a` draws when each of them is.
        let driven = |driven: usize| {
            let mut voltages = vec![0.0; n];
            voltages[driven] = 1.0;
            let field = result.field(&voltages).unwrap();
            field.terminal_current.clone()
        };
        let currents = (0..n).map(driven).collect::<Vec<_>>();
        for (i, row) in currents.iter().enumerate() {
            for (j, current) in row.iter().enumerate() {
                let want = result.conductance_at(j, i);
                assert!(
                    (current - want).abs() <= 1e-9 * scale,
                    "driving {i}: terminal {j} draws {current}, G[{j}][{i}] = {want}"
                );
            }
        }
    }
}

#[test]
fn oblique_end_contact_uses_its_physical_length_and_normal_distance() {
    // One triangle with centroid (8/3, 2). The horizontal contact has
    // length/depth = 8/2, the hypotenuse, of slope -3/4, has 10/(8/5); the
    // two meet only through the one node, in series.
    let p = Point::new;
    let mut triangle = conductor(
        vec![p(0, 0), p(8, 0), p(0, 6)],
        vec![
            Terminal::edge("a", p(0, 0), p(8, 0)),
            Terminal::edge("b", p(0, 6), p(8, 0)),
        ],
    );
    let r = extract(&triangle, &base_mesh(), &Solver::default()).unwrap();
    assert_eq!(r.diagnostics.unknowns, 1);
    let (x, y) = r.cell_centre(0);
    assert!(
        (x - 8.0 / 3.0).abs() < 1e-12 && y == 2.0,
        "centre ({x}, {y})"
    );
    let series = 1.0 / (8.0 / 2.0) + 1.0 / (10.0 / (8.0 / 5.0));
    assert!((r.effective_resistance_at(0, 1) / R_SQ - series).abs() < 1e-12);

    // A contact along part of the hypotenuse lies on the boundary.
    triangle.terminals[1] = Terminal::edge("b", p(4, 3), p(8, 0));
    assert!(extract(&triangle, &cells(1.0), &Solver::default()).is_ok());

    // A general-slope contact is still checked against the boundary: this
    // one has slope -1/2 and leaves the hypotenuse.
    triangle.terminals[1] = Terminal::edge("b", p(2, 4), p(4, 3));
    assert!(matches!(
        extract(&triangle, &cells(1.0), &Solver::default()),
        Err(Error::TerminalOffBoundary(1))
    ));
}

#[test]
fn thin_oblique_contacts_give_the_same_response_after_reflection() {
    // The two long edges are separated by 1 / |AB|. In Cartesian coordinates
    // the normal projection of the centroid loses this separation to rounding.
    let responses = [1_i64, -1].map(|sign| {
        let p = |x, y| Point::new(x, sign * y);
        let a = p(0, 0);
        let b = p(60_000_000, 59_999_999);
        let c = p(60_000_001, 60_000_000);
        let d = p(1, 1);
        let mut plate = conductor(
            vec![a, b, c, d],
            vec![Terminal::edge("ab", a, b), Terminal::edge("dc", d, c)],
        );
        plate.sheet_resistance = 1.0;
        let result = extract(&plate, &base_mesh(), &Solver::default()).unwrap();
        let resistance = result.effective_resistance_at(0, 1);
        assert!(resistance.is_finite() && resistance > 0.0, "{resistance}");
        resistance
    });
    let [r, reflected] = responses;
    eprintln!("thin oblique strip: {r:.12e} ohm, reflected {reflected:.12e} ohm");
    assert!((r - reflected).abs() <= 1e-12 * r, "{responses:?}");
}

#[test]
fn oblique_slots_are_insulated() {
    // A slot whose walls have slope 3/4 runs from the left contact to the
    // right one between the rails of a 16 µm plate: (4, 1), (12, 7), (9, 11),
    // (1, 5), its short ends perpendicular to the walls. Inside it
    //
    //     -17 <= 3x - 4y <= 8   and   19 <= 4x + 3y <= 69.
    //
    // Nothing can pass from the top rail to the bottom rail except through
    // the rectangle contacts, so with the top edge driven the bottom edge
    // terminal draws exactly no current.
    let mut plate = conductor(
        rect(0, 0, 16, 16),
        vec![
            edge_terminal("top", (4, 16), (12, 16)),
            edge_terminal("bottom", (4, 0), (12, 0)),
            Terminal::rect("left", Point::new(0, 0), Point::new(4, 16)),
            Terminal::rect("right", Point::new(12, 0), Point::new(16, 16)),
        ],
    );
    plate.holes.push(vec![
        Point::new(4, 1),
        Point::new(12, 7),
        Point::new(9, 11),
        Point::new(1, 5),
    ]);
    let inside = |x: f64, y: f64| {
        let (wall, end) = (3.0 * x - 4.0 * y, 4.0 * x + 3.0 * y);
        wall > -17.0 + 1e-9 && wall < 8.0 - 1e-9 && end > 19.0 + 1e-9 && end < 69.0 - 1e-9
    };
    for h in [f64::INFINITY, 1.7, 0.75] {
        let r = extract(&plate, &cells(h), &Solver::default()).unwrap();
        let scale = (0..4).map(|i| r.conductance_at(i, i)).fold(0.0, f64::max);
        assert!(r.diagnostics.symmetry_error < scale * 1e-9);
        let field = r.field(&[1.0, 0.0, 0.0, 0.0]).unwrap();
        assert_eq!(field.terminal_current[1], 0.0);
        assert!(field.terminal_current[2] < 0.0 && field.terminal_current[3] < 0.0);
        assert!(field.terminal_current.iter().sum::<f64>().abs() < scale * 1e-9);
        // The nodal matrix has no top-to-bottom branch either.
        assert_eq!(r.conductance_at(0, 1), 0.0);
        assert!(r.edges.iter().all(|e| e.a != 0 || e.b != 1));

        // No control volume lies in the slot, and both rails carry cells.
        let (mut below, mut above) = (0usize, 0usize);
        for k in 0..r.diagnostics.unknowns {
            let (x, y) = r.cell_centre(k);
            assert!(
                (4.0..12.0).contains(&x),
                "cell centre ({x}, {y}) in a contact"
            );
            assert!(!inside(x, y), "cell centre ({x}, {y}) inside the slot");
            below += usize::from(3.0 * x - 4.0 * y > 8.0);
            above += usize::from(3.0 * x - 4.0 * y < -17.0);
        }
        eprintln!("separating slot h={h}: {below} cells below the slot, {above} above");
        assert!(
            below > 0 && above > 0,
            "h {h}: {below} below, {above} above"
        );
    }

    // An enclosed slot of general slope keeps its shape and its cells out
    // of the mesh: a 40 µm by 10 µm strap with the slot (10, 2), (20, 2),
    // (15, 8), (10, 8), whose right wall has slope -6/5. Removing metal
    // can only raise the resistance above the plain strap's 4 squares.
    let mut strap = plain_strap();
    strap.holes.push(vec![
        Point::new(10, 2),
        Point::new(20, 2),
        Point::new(15, 8),
        Point::new(10, 8),
    ]);
    for h in [f64::INFINITY, 1.0, 0.5] {
        let r = extract(&strap, &cells(h), &Solver::default()).unwrap();
        let r_ab = r.effective_resistance_at(0, 1);
        eprintln!("enclosed slot h={h}: R_ab = {} squares", r_ab / R_SQ);
        assert!(
            r_ab > 4.0 * R_SQ,
            "h {h}: R_ab = {r_ab}, not above the plain strap"
        );
        for k in 0..r.diagnostics.unknowns {
            let (x, y) = r.cell_centre(k);
            assert!(
                !(x > 10.0 + 1e-9
                    && 6.0 * x + 5.0 * y < 130.0 - 1e-9
                    && y > 2.0 + 1e-9
                    && y < 8.0 - 1e-9),
                "h {h}: cell centre ({x}, {y}) inside the slot"
            );
        }
    }
}

#[test]
fn reports_an_overflow_of_the_exact_geometry_instead_of_rounding() {
    // A strip 4 units long and 2 wide along (16000057, 32000003), whose
    // reduced direction components are both above 1.6e7. Magnified 30 times
    // it extends over 4.8e9 units, where its fractions on cells of 3e6 units
    // exceed the 128-bit exact arithmetic: the extraction is refused, not
    // rounded. On cells of 3e7 units it extracts, as does the strip itself
    // on cells of 1.5e6 units, to 2 squares (measured 1.9965 and 1.9947).
    let p = Point::new;
    let strip = |m: i64| Conductor {
        sheet_resistance: R_SQ,
        outline: vec![
            p(0, 0),
            p(m * 64000228, m * 128000012),
            p(m * 222, m * 160000126),
            p(m * -64000006, m * 32000114),
        ],
        holes: Vec::new(),
        terminals: vec![
            edge_terminal("a", (m * -64000006, m * 32000114), (0, 0)),
            edge_terminal("b", (m * 222, m * 160000126), (m * 64000228, m * 128000012)),
        ],
    };
    assert!(matches!(
        extract(&strip(30), &cells(3e6), &Solver::default()),
        Err(Error::GeometryOverflow)
    ));
    for (m, cell) in [(1, 1.5e6), (30, 3e7)] {
        let r = extract(&strip(m), &cells(cell), &Solver::default()).unwrap();
        let squares = r.effective_resistance_at(0, 1) / R_SQ;
        eprintln!("oblique strip x{m}, cells of {cell} units: R_ab = {squares} squares");
        assert!(
            (squares - 2.0).abs() < 0.005 * 2.0,
            "m {m}: {squares} squares"
        );
    }
}

#[test]
fn diagonal_slot_separates_patches_and_preserves_raw_terminal_response() {
    // Two grounded rectangle contacts cover the bridges around the slot
    // tips. Between them, the top and bottom rails are insulated from one
    // another, even where they occupy the same coarse grid box.
    let mut plate = conductor(
        rect(0, 0, 16, 16),
        vec![
            edge_terminal("top", (4, 16), (12, 16)),
            edge_terminal("bottom", (4, 0), (12, 0)),
            Terminal::rect("left", Point::new(0, 0), Point::new(4, 16)),
            Terminal::rect("right", Point::new(12, 0), Point::new(16, 16)),
        ],
    );
    plate.holes.push(vec![
        Point::new(2, 4),
        Point::new(12, 14),
        Point::new(14, 12),
        Point::new(4, 2),
    ]);
    for h in [f64::INFINITY, 1.7, 0.75] {
        let r = extract(&plate, &cells(h), &Solver::default()).unwrap();
        let scale = (0..4).map(|i| r.conductance_at(i, i)).fold(0.0, f64::max);
        // Both diagnostics use the raw Schur complement, before projection.
        assert!(r.diagnostics.symmetry_error < scale * 1e-9);
        assert!(r.diagnostics.row_sum_error < scale * 1e-9);
        let field = r.field(&[1.0, 0.0, 0.0, 0.0]).unwrap();
        assert_eq!(field.terminal_current[1], 0.0);
        assert!(field.terminal_current[2] < 0.0 && field.terminal_current[3] < 0.0);
        assert!(field.terminal_current.iter().sum::<f64>().abs() < scale * 1e-9);
        for k in 0..r.diagnostics.unknowns {
            let (x, y) = r.cell_centre(k);
            assert!((4.0..12.0).contains(&x) && (x - y).abs() > 2.0);
        }
    }
    // The rectangle [4,6] x [4,6] touches the two slot walls at points only.
    plate
        .terminals
        .push(Terminal::rect("patch", Point::new(4, 4), Point::new(6, 6)));
    assert!(matches!(
        extract(&plate, &cells(0.7), &Solver::default()),
        Err(Error::TerminalOutsideConductor(4))
    ));
}

#[test]
fn rectangle_clipped_by_diagonal_is_equipotential_up_to_its_inner_face() {
    // A rectangle shorts the triangular tip x >= 8. Removing that tip and
    // imposing its voltage on the exposed 4 µm face gives the same network.
    let p = Point::new;
    let triangle = conductor(
        vec![p(0, 0), p(12, 0), p(0, 12)],
        vec![
            Terminal::edge("a", p(0, 0), p(0, 12)),
            Terminal::rect("b", p(8, 0), p(12, 4)),
        ],
    );
    let trimmed = conductor(
        vec![p(0, 0), p(8, 0), p(8, 4), p(0, 12)],
        vec![
            triangle.terminals[0].clone(),
            Terminal::edge("b", p(8, 4), p(8, 0)),
        ],
    );
    for h in [f64::INFINITY, 1.7, 0.75] {
        let with_patch = extract(&triangle, &cells(h), &Solver::default()).unwrap();
        let with_edge = extract(&trimmed, &cells(h), &Solver::default()).unwrap();
        assert!(with_patch.diagnostics.cells > with_edge.diagnostics.cells);
        assert_eq!(
            with_patch.diagnostics.unknowns,
            with_edge.diagnostics.unknowns
        );
        let patch = with_patch.field(&[0.0, 1.0]).unwrap();
        let edge = with_edge.field(&[0.0, 1.0]).unwrap();
        assert!((patch.terminal_current[1] / edge.terminal_current[1] - 1.0).abs() < 1e-10);
        for (a, b) in patch.potential.iter().zip(&edge.potential) {
            assert!((a - b).abs() < 1e-10);
        }
    }
}

#[test]
fn diagonal_end_contact_uses_its_physical_length_and_normal_distance() {
    // One triangle with centroid (2,2). The horizontal contact has
    // length/depth = 6/2, the diagonal has (6 sqrt(2))/sqrt(2).
    let p = Point::new;
    let mut triangle = conductor(
        vec![p(0, 0), p(6, 0), p(0, 6)],
        vec![
            Terminal::edge("a", p(0, 0), p(6, 0)),
            Terminal::edge("b", p(0, 6), p(6, 0)),
        ],
    );
    let r = extract(&triangle, &base_mesh(), &Solver::default()).unwrap();
    assert_eq!(r.diagnostics.unknowns, 1);
    assert_eq!(r.cell_centre(0), (2.0, 2.0));
    assert!((r.effective_resistance_at(0, 1) / R_SQ - 0.5).abs() < 1e-12);
    triangle.terminals[1] = Terminal::edge("b", p(2, 4), p(4, 6));
    assert!(matches!(
        extract(&triangle, &base_mesh(), &Solver::default()),
        Err(Error::TerminalOffBoundary(1))
    ));
}

/// A plate of `slots` full-width rectangular slots stacked in y, with a
/// full-height rectangle port on each half. Every slab of the mesh then holds
/// `slots + 1` bands, so a cell must only visit the bands that reach its row.
/// The ports leave a 1 µm gap at `x = 250..251`, so each of the `slots + 1`
/// bands of height 1 µm is one square and the bands are in parallel:
/// R = R_sq / (slots + 1).
fn slotted_plate(slots: i64) -> Conductor {
    Conductor {
        sheet_resistance: 1.0,
        outline: rect(0, 0, 500, 2 * slots + 1),
        holes: (0..slots)
            .map(|i| rect(1, 2 * i + 1, 499, 2 * i + 2))
            .collect(),
        terminals: vec![
            Terminal::rect("l", Point::new(0, 0), Point::new(250, 2 * slots + 1)),
            Terminal::rect("r", Point::new(251, 0), Point::new(500, 2 * slots + 1)),
        ],
    }
}

#[test]
fn stacked_slots_keep_the_manhattan_resistance() {
    for slots in [30, 300] {
        let result = extract(&slotted_plate(slots), &cells(1.0), &Solver::default()).unwrap();
        let r = result.effective_resistance_at(0, 1);
        let expected = 1.0 / (slots as f64 + 1.0);
        assert!(
            (r - expected).abs() <= 1e-6 * expected,
            "{slots} slots: R = {r}, expected {expected}"
        );
    }
}

/// A 45-degree needle one unit wide between the lines `y = x` and
/// `y = x - 1`, with unit end contacts `a` at the origin and `b` at the far
/// end. The base mesh is two triangles and a parallelogram `k - 1` units
/// long in series; by the centroid distances of the scheme, `1 / 3` at each
/// contact and `(k - 1) / 2 + 1 / 3` at each join, that network is
/// `k + 1 / 3` squares. The value is a regression anchor for the base mesh,
/// not an accuracy reference for the needle.
fn needle(k: i64) -> Conductor {
    let (a, b, c, d) = (
        Point::new(0, 0),
        Point::new(k, k),
        Point::new(k + 1, k),
        Point::new(1, 0),
    );
    Conductor {
        sheet_resistance: 1.0,
        outline: vec![a, b, c, d],
        holes: Vec::new(),
        terminals: vec![Terminal::edge("a", a, d), Terminal::edge("b", b, c)],
    }
}

/// The needle too long for the default solver to resolve, see
/// `needle_beyond_the_solver_resolution_is_an_error_not_an_empty_network`.
const UNRESOLVED_NEEDLE: i64 = 512_000_000_000;

/// Panics unless the two-terminal extraction `result` is one joined network:
/// `R_ab` is finite and positive, `G_ab` is negative, and the one SPICE edge
/// is `a` to `b` with conductance `-G_ab` and resistance `R_ab`.
fn assert_joined_two_terminal_network(result: &Extraction) {
    assert_eq!(result.terminal_count(), 2);
    let r_ab = result.effective_resistance_at(0, 1);
    assert!(r_ab.is_finite() && r_ab > 0.0, "R_ab = {r_ab}");
    let g_ab = result.conductance_at(0, 1);
    assert!(g_ab < 0.0, "G_ab = {g_ab} with R_ab = {r_ab}");
    assert_eq!(result.edges.len(), 1, "edges: {:?}", result.edges);
    let edge = result.edges[0];
    assert_eq!((edge.a, edge.b), (0, 1));
    assert!((edge.conductance + g_ab).abs() <= 1e-12 * edge.conductance);
    assert!(
        (edge.resistance - r_ab).abs() <= 1e-9 * r_ab,
        "edge resistance {} vs R_ab {r_ab}",
        edge.resistance
    );
}

#[test]
fn needle_beyond_the_solver_resolution_is_an_error_not_an_empty_network() {
    // At this length the needle couples its terminals by 1.95e-12 S. The
    // default solver stops conjugate gradient at a relative residual of 1e-12
    // against an excitation of norm 3: on the base mesh that is after two
    // iterations, with the far triangle still at 0.0 V and the whole
    // 1.95e-12 A left in the residual. The raw matrix is then diagonal with
    // equal entries, so its projection is zero and no edge is emitted.
    // Before the network had to join the terminals, that returned Ok with
    // conductance [-0.0, 0.0, 0.0, -0.0], no edge and R_ab = 1.98e28 ohm
    // (rustc 1.100.0); on 1e9-unit cells, 1536 unknowns and 474 iterations,
    // no edge and R_ab = 9.9e27 ohm. On 2.56e11-unit cells the same zero
    // network happened to fail the shift's Cholesky factorisation instead.
    for mesh in [base_mesh(), cells(1e9), cells(2.56e11)] {
        assert!(
            matches!(
                extract(&needle(UNRESOLVED_NEEDLE), &mesh, &Solver::default()),
                Err(Error::UncoupledTerminals)
            ),
            "{mesh:?}: a network that joins no terminal is not an extraction"
        );
    }
}

#[test]
fn needle_resolves_under_a_tighter_solver_tolerance() {
    // The same needle with `tolerance` 1e-13 takes three iterations on the
    // base mesh and couples the terminals by -1.9531249999987287e-12 S
    // through one edge of 5.120000000003334e11 ohm, the `k + 1 / 3` squares
    // of the base mesh to 1.2e-16. A volt on `a` then drives
    // [1.9531043449205754e-12, -1.953124999998729e-12] A into the terminals.
    // On 1e10-unit cells, 156 unknowns and 105 iterations, it gives
    // 5.12000000014588e11 ohm.
    let solver = Solver {
        tolerance: 1e-13,
        ..Solver::default()
    };
    let expected = UNRESOLVED_NEEDLE as f64 + 1.0 / 3.0;
    for mesh in [base_mesh(), cells(1e10)] {
        let result = extract(&needle(UNRESOLVED_NEEDLE), &mesh, &solver).unwrap();
        assert_joined_two_terminal_network(&result);
        let r_ab = result.effective_resistance_at(0, 1);
        assert!(
            (r_ab - expected).abs() <= 1e-9 * expected,
            "{mesh:?}: R_ab = {r_ab}, expected {expected}"
        );
    }
    let result = extract(&needle(UNRESOLVED_NEEDLE), &base_mesh(), &solver).unwrap();
    let field = result.field(&[1.0, 0.0]).unwrap();
    let [i_a, i_b] = [field.terminal_current[0], field.terminal_current[1]];
    assert!(i_a > 0.0 && i_b < 0.0, "terminal currents {i_a}, {i_b}");
    // The current into `a` is `3 (1 - x)` with `x` within 6.6e-13 V of one,
    // so the rounding of `x` alone is a relative 2^-53 / 6.5e-13 = 1.7e-4 of
    // it (measured 1.1e-5).
    assert!(
        (i_a + i_b).abs() <= 1e-3 * i_a,
        "terminal currents {i_a} and {i_b} do not sum to zero"
    );
}

#[test]
fn a_two_terminal_extraction_is_a_joined_network_or_an_error() {
    // Invariant: whenever `extract` returns Ok for a two-terminal conductor,
    // the off-diagonal conductance is nonzero, the SPICE network is nonempty
    // and both agree with the finite `R_ab`. Everything else is an error.
    // The needle extracts its `k + 1 / 3` squares (measured to 4e-16) up to
    // 2e11 units long with the default solver and is an error beyond.
    let straps = [
        (plain_strap(), base_mesh()),
        (bend(), cells(1.0)),
        (slotted_strap(), slot_end_mesh(2)),
    ];
    for (conductor, mesh) in &straps {
        let result = extract(conductor, mesh, &Solver::default()).unwrap();
        assert_joined_two_terminal_network(&result);
    }
    for k in [
        1,
        1_000,
        10_000_000,
        100_000_000,
        10_000_000_000,
        200_000_000_000,
        UNRESOLVED_NEEDLE,
    ] {
        match extract(&needle(k), &base_mesh(), &Solver::default()) {
            Ok(result) => {
                assert_joined_two_terminal_network(&result);
                let r_ab = result.effective_resistance_at(0, 1);
                let expected = k as f64 + 1.0 / 3.0;
                assert!(
                    (r_ab - expected).abs() <= 1e-9 * expected,
                    "k = {k}: R_ab = {r_ab}"
                );
            }
            Err(Error::UncoupledTerminals) => assert_eq!(k, UNRESOLVED_NEEDLE),
            other => panic!("k = {k}: {other:?}"),
        }
    }
}
