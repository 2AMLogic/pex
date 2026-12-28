//! `pex::resistance` against the direct-current field solutions of
//! `geode-fem`: an L bend and a slotted plate on one sheet, and two
//! sheets joined by one via through the multilayer path.
//!
//! The reference is `pex/tests/fixtures/geode-conduction.json`, which
//! `scripts/geode-conduction-reference.py` writes from solves of `geode
//! conduction`, the command-line driver of geode-fem, in linear
//! tetrahedra. Nothing here calls `geode` or a mesher: the test derives
//! the reference and its error from the committed series, solves the
//! same conductors with `pex` on a refinement series of cells, and holds
//! each two-terminal resistance in ohms to the sum of the two errors,
//! `abs(R_pex - R_ref) <= error_pex + error_ref`. Run with `--nocapture`
//! to print the table:
//!
//! ```text
//! cargo test --test geode_conduction -- --nocapture
//! ```
//!
//! # The reference
//!
//! Every sheet is a slab 0.5 µm thick of conductivity `1 / (R_sq t)`, one
//! element through its thickness, with `R_sq` 0.03 ohm per square. Its
//! terminals are Dirichlet over the faces of a full-thickness end contact,
//! every other exterior boundary insulating: the same domain and boundary
//! conditions as the sheet problem of `pex`. A slab with full-thickness
//! terminals has the two-dimensional solution for any thickness, since
//! the sheet solution extended through the thickness satisfies every
//! equation and boundary condition and the solution is unique, so the
//! thickness is a mesh parameter alone. Each hex of a structured grid is
//! six tetrahedra about its long diagonal.
//!
//! The reference method is held to the one closed form it should read
//! without error: a bar of linear elements carries a linear potential, so
//! every mesh of the straight bar reads `R_sq L / W` within
//! [`BAR_TOLERANCE`], relative.
//!
//! # The errors
//!
//! Neither error is read off the difference of the two solvers.
//!
//! * *Reference.* The series of each solved part is extrapolated in the
//!   mesh size at its observed order: the cells halve at each step, so the
//!   fine value is taken along its last change by the ratio of the last
//!   two changes. The reference error is the distance that extrapolation
//!   moved the fine value, plus the change of the extrapolated value
//!   under one more step, so a series whose order is not yet settled pays
//!   for it. Every series converges at an order above one, which it is
//!   held to, and its two last observed orders are held to agree.
//! * *`pex`.* For a series converging as the `p`th power of the cell size,
//!   successive mesh halvings reduce its changes by a factor `r = 2^p`.
//!   The remaining geometric tail is the last change divided by `r - 1`.
//!   We estimate the error as twice the last change only when the resistance
//!   decreases and every observed pair of changes gives `r >= 1.5`.
//!
//! # The via
//!
//! `pex` holds every cell under the square footprint at one potential on
//! each sheet and adds `resistance_per_cut_ohm` between the two landings.
//! That model is exactly three two-terminal Dirichlet problems in series,
//! and the oracle solves each as such: the lower sheet from its terminal
//! to the walls of the footprint, the barrel between its two equipotential
//! end faces, and the upper sheet from the walls of the footprint to its
//! terminal. The footprint is cut out of each oracle sheet, so the lateral
//! spreading of the current into the landing is solved in each sheet and
//! counted once. The cut term is the barrel alone: `H / (sigma_v w^2)`,
//! a square bar of height `H` and conductivity `sigma_v` between
//! equipotential end faces, which the oracle reads to round-off. It is
//! chosen from the barrel's geometry and material, not from the full-path
//! `pex` result. The grid follows the footprint edges, but the stitcher
//! contracts cell centres after assembling full centre-to-centre resistors.
//! At the perimeter this puts the landing voltage half a cell inside the
//! footprint. Refining the stitched path includes this discretization error.
//! To check its allowance independently of the oracle, we solve each sheet
//! again with a rectangular contact at the footprint walls and add the same
//! barrel. The absolute difference between these two finest-mesh paths plus
//! the wall-contact path's own refinement error must fit the stitched path's
//! error estimate.
//!
//! # Negative controls
//!
//! A comparison is worth what it refuses. The slotted plate solved as if
//! it had no slots, the via with a cut of half the width and the via with
//! the barrel at twice its resistance each move the `pex` value by more
//! than its bound, and the test holds the comparison to refuse them.

use std::fmt::Write as _;

use pex::resistance::{
    extract, extract_multilayer, Conductor, MeshControl, Point, RefineRegion, Solver, Terminal,
    ViaCut,
};
use pex::stackup::ViaLayer;
use serde::Deserialize;

/// Sheet resistance of every sheet, in ohms per square.
const R_SQ: f64 = 0.03;

/// The factor the last change of a `pex` refinement series is multiplied
/// by to bound what is left of its convergence.
const PEX_SAFETY: f64 = 2.0;

/// Relative tolerance of the straight-bar check of the reference method.
const BAR_TOLERANCE: f64 = 1e-9;

/// A coordinate unit is a micrometre.
const DBU_UM: f64 = 1.0;

/// The via: a 4 µm square cut of 0.1 ohm at (30, 5).
const CUT_WIDTH_UM: f64 = 4.0;
const CUT_RESISTANCE: f64 = 0.1;
const FOOTPRINT: [i64; 4] = [28, 3, 32, 7];

/// The two successive observed orders of a reference series may differ by
/// this much.
const ORDER_AGREEMENT: f64 = 0.15;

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

fn conductor(outline: Vec<Point>, terminals: Vec<Terminal>) -> Conductor {
    Conductor {
        sheet_resistance: R_SQ,
        outline,
        holes: Vec::new(),
        terminals,
    }
}

/// A 20 µm by 5 µm bar: 4 squares, full-width end contacts.
fn bar() -> Conductor {
    conductor(
        rect(0, 0, 20, 5),
        vec![
            edge_terminal("a", (0, 0), (0, 5)),
            edge_terminal("b", (20, 5), (20, 0)),
        ],
    )
}

/// The 90 degree bend of `pex/tests/resistance.rs`: legs 60 µm long and
/// 10 µm wide, outer corner at (60, 0), inner corner at (50, 10).
fn bend() -> Conductor {
    conductor(
        vec![
            Point::new(0, 0),
            Point::new(60, 0),
            Point::new(60, 60),
            Point::new(50, 60),
            Point::new(50, 10),
            Point::new(0, 10),
        ],
        vec![
            edge_terminal("a", (0, 0), (0, 10)),
            edge_terminal("b", (60, 60), (50, 60)),
        ],
    )
}

/// The slotted strap of `pex/tests/resistance.rs`: 40 µm by 10 µm with
/// two 20 µm by 1 µm slots from x = 10 to x = 30.
fn slotted() -> Conductor {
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

fn via_layer(resistance_per_cut_ohm: f64, cut_width_um: f64) -> ViaLayer {
    ViaLayer {
        lower: "M1".to_owned(),
        upper: "M2".to_owned(),
        resistance_per_cut_ohm,
        cut_width_um,
        tc1_per_k: None,
        tc2_per_k2: None,
    }
}

/// The two sheets of the via case: the lower strip from x = 0 to 40 with
/// terminal `a` at x = 0, the upper from x = 20 to 60 with terminal `b` at
/// x = 60.
fn sheets() -> (Conductor, Conductor) {
    (
        conductor(
            rect(0, 0, 40, 10),
            vec![edge_terminal("a", (0, 0), (0, 10))],
        ),
        conductor(
            rect(20, 0, 60, 10),
            vec![edge_terminal("b", (60, 10), (60, 0))],
        ),
    )
}

/// A mesh of cells no wider than `size` whose grid lines pass through
/// the edges of the footprint, so that the landing is exactly the cells
/// of the footprint on every mesh.
fn via_mesh(size: f64) -> MeshControl {
    MeshControl {
        max_cell: size,
        regions: vec![RefineRegion::new(
            Point::new(FOOTPRINT[0], FOOTPRINT[1]),
            Point::new(FOOTPRINT[2], FOOTPRINT[3]),
            size,
        )],
    }
}

/// What a `pex` series solves: one of the cases, or a negative control.
#[derive(Clone, Copy, PartialEq)]
enum Model {
    Bar,
    Bend,
    Slotted,
    /// The slotted plate with its slots filled in.
    Plain,
    Via,
    /// The via with a cut of half the width.
    ViaNarrow,
    /// The via with the barrel at twice its resistance.
    ViaDouble,
}

impl Model {
    fn name(self) -> &'static str {
        match self {
            Self::Bar => "bar",
            Self::Bend => "bend",
            Self::Slotted => "slotted",
            Self::Plain => "plain",
            Self::Via => "via",
            Self::ViaNarrow => "via-narrow",
            Self::ViaDouble => "via-double",
        }
    }

    fn is_via(self) -> bool {
        matches!(self, Self::Via | Self::ViaNarrow | Self::ViaDouble)
    }
}

/// The `pex` refinement series of a model, coarse to fine: the largest
/// cell edge in micrometres. The bar is exact on any mesh.
fn series(model: Model) -> Vec<MeshControl> {
    let sizes: &[f64] = if model == Model::Bar {
        &[1.0, 0.5, 0.25]
    } else {
        &[1.0, 0.5, 0.25, 0.125]
    };
    if model.is_via() {
        return sizes.iter().map(|&h| via_mesh(h)).collect();
    }
    sizes
        .iter()
        .map(|&h| MeshControl {
            max_cell: h,
            regions: Vec::new(),
        })
        .collect()
}

/// Solves `model` on `mesh` and returns its two-terminal resistance in
/// ohms with the number of conducting cells.
fn solved(model: Model, mesh: &MeshControl) -> (usize, f64) {
    let solver = Solver::default();
    if model.is_via() {
        let (lower, upper) = sheets();
        let (width, resistance) = match model {
            Model::ViaNarrow => (CUT_WIDTH_UM / 2.0, CUT_RESISTANCE),
            Model::ViaDouble => (CUT_WIDTH_UM, 2.0 * CUT_RESISTANCE),
            _ => (CUT_WIDTH_UM, CUT_RESISTANCE),
        };
        let layer = via_layer(resistance, width);
        let cuts = [ViaCut {
            layer: &layer,
            centre: Point::new(30, 5),
        }];
        let net = extract_multilayer(
            &[("M1", &lower), ("M2", &upper)],
            &cuts,
            DBU_UM,
            mesh,
            &solver,
        )
        .unwrap_or_else(|error| panic!("{}: expected a solve, got {error}", model.name()));
        let (a, b) = (
            net.terminals.iter().position(|t| t == "a").unwrap(),
            net.terminals.iter().position(|t| t == "b").unwrap(),
        );
        return (net.diagnostics.cells, net.effective_resistance_at(a, b));
    }
    let conductor = match model {
        Model::Bar => bar(),
        Model::Bend => bend(),
        Model::Slotted => slotted(),
        Model::Plain => conductor(rect(0, 0, 40, 10), slotted().terminals),
        _ => unreachable!(),
    };
    let result = extract(&conductor, mesh, &solver)
        .unwrap_or_else(|error| panic!("{}: expected a solve, got {error}", model.name()));
    (
        result.diagnostics.cells,
        result.effective_resistance_at(0, 1),
    )
}

/// The `pex` series of a model: the cell count and the resistance of each
/// mesh, coarse to fine.
fn pex_series(model: Model) -> Vec<(usize, f64)> {
    series(model)
        .into_iter()
        .map(|mesh| solved(model, &mesh))
        .collect()
}

/// Twice the last change estimates the remaining geometric tail when
/// successive resistance drops shrink by at least 1 + 1 / PEX_SAFETY.
fn pex_error(label: &str, values: &[f64]) -> f64 {
    let drops: Vec<_> = values.windows(2).map(|w| w[0] - w[1]).collect();
    assert!(
        drops.len() >= 2 && drops.iter().all(|&d| d > 0.0),
        "{label}: expected a decreasing refinement series, got {values:?}"
    );
    let min_ratio = 1.0 + PEX_SAFETY.recip();
    assert!(
        drops.windows(2).all(|w| w[0] >= min_ratio * w[1]),
        "{label}: changes {drops:?} shrink too slowly for the PEX error estimate (ratio >= {min_ratio})"
    );
    PEX_SAFETY * drops.last().unwrap()
}

#[test]
#[should_panic(expected = "too slowly for the PEX error estimate")]
fn slowly_shrinking_changes_do_not_justify_twice_the_last_change() {
    pex_error("bend", &[0.3577615, 0.3452615, 0.3352615, 0.3272615]);
}

/// The same two strips and barrel, with the landing potential applied
/// at each footprint wall via half-cell resistors to a rectangle terminal.
fn via_with_wall_contacts(mesh: &MeshControl) -> f64 {
    let (lower, upper) = sheets();
    let [x0, y0, x1, y1] = FOOTPRINT;
    let mut resistance = CUT_RESISTANCE;
    for mut sheet in [lower, upper] {
        sheet.terminals.push(Terminal::rect(
            "landing",
            Point::new(x0, y0),
            Point::new(x1, y1),
        ));
        let net = extract(&sheet, mesh, &Solver::default()).unwrap();
        resistance += net.effective_resistance_at(0, 1);
    }
    resistance
}

#[derive(Deserialize)]
struct Fixture {
    oracle: Oracle,
    cases: Vec<Case>,
}

#[derive(Deserialize)]
struct Oracle {
    program: String,
    version: String,
    git_sha: String,
    commit: String,
}

#[derive(Deserialize)]
struct Case {
    name: String,
    shape: Option<String>,
    /// `[x0, y0, x1, y1]`.
    extent: Option<[f64; 4]>,
    outline: Option<Vec<[f64; 2]>>,
    holes: Option<Vec<[f64; 4]>>,
    /// `[x0, y0, x1, y1]`.
    footprint: Option<[f64; 4]>,
    cut_width_um: Option<f64>,
    cut_height_um: Option<f64>,
    sigma_via_s_m: Option<f64>,
    cut_resistance_ohm: Option<f64>,
    runs: Option<Vec<Run>>,
    parts: Option<Vec<Part>>,
    check: Option<BarCheck>,
}

#[derive(Deserialize)]
struct Part {
    name: String,
    extent: Option<[f64; 4]>,
    holes: Option<Vec<[f64; 4]>>,
    height: Option<f64>,
    sigma_s_m: Option<f64>,
    runs: Vec<Run>,
}

#[derive(Deserialize)]
struct Run {
    mesh: String,
    cells_per_um: f64,
    n_nodes: usize,
    n_dof: usize,
    terminals: Vec<String>,
    g_siemens: Vec<Vec<f64>>,
    resistance_ohm: f64,
    max_rel_asymmetry: f64,
    max_rel_row_sum: f64,
    max_rel_residual: f64,
}

#[derive(Deserialize)]
struct BarCheck {
    expected_ohm: f64,
    relative_errors: Vec<f64>,
    tolerance: f64,
}

fn fixture() -> Fixture {
    serde_json::from_str(include_str!("fixtures/geode-conduction.json")).unwrap()
}

impl Fixture {
    fn case(&self, name: &str) -> &Case {
        self.cases
            .iter()
            .find(|case| case.name == name)
            .unwrap_or_else(|| panic!("no case {name} in the fixture"))
    }
}

/// The value a series of three meshes, whose size halves at each step,
/// converges to at its observed order: the changes of the series fall as
/// `2^-p`, so the fine value is taken along its last change by
/// `1 / (ratio - 1)`, the ratio of the previous change to the last.
/// Returns the order `p`; a last change of zero leaves the fine value,
/// at an infinite order.
fn extrapolated(series: &[f64; 3]) -> (f64, f64) {
    let (first, last) = (series[1] - series[0], series[2] - series[1]);
    if last.abs() <= 1e-12 * series[2].abs() {
        return (series[2], f64::INFINITY);
    }
    assert!(
        first * last > 0.0 && first.abs() >= last.abs(),
        "the changes of {series:?} do not shrink monotonically"
    );
    let ratio = first.abs() / last.abs();
    assert!(ratio > 1.0, "the changes of {series:?} do not shrink");
    (series[2] + last / (ratio - 1.0), ratio.log2())
}

/// The reference of one solved part.
#[derive(Clone, Copy)]
struct Reference {
    /// The extrapolated value of the finest three meshes, in ohms.
    value: f64,
    /// The extrapolation's shift of the fine value plus the change of the
    /// extrapolated value under one more step.
    error: f64,
    /// The observed order of the finest three meshes.
    order: f64,
    /// The observed order of the three meshes before.
    order_before: f64,
    /// Degrees of freedom of the finest mesh.
    degrees_of_freedom: usize,
}

/// Derives the reference of a committed series: at least four meshes,
/// each reported reciprocal to its symmetry and its row sums, increasing
/// under refinement so that the P1 value approaches from below.
fn reference(runs: &[Run]) -> Reference {
    assert!(runs.len() >= 4, "{} meshes, four are needed", runs.len());
    for pair in runs.windows(2) {
        assert_eq!(
            pair[1].cells_per_um,
            2.0 * pair[0].cells_per_um,
            "the cells do not halve: {} to {}",
            pair[0].mesh,
            pair[1].mesh
        );
    }
    for run in runs {
        assert!(run.max_rel_asymmetry <= 1e-9, "{}", run.mesh);
        assert!(run.max_rel_row_sum <= 1e-9, "{}", run.mesh);
        assert!(run.max_rel_residual <= 1e-10, "{}", run.mesh);
        assert_eq!(run.n_dof, run.n_nodes, "{}", run.mesh);
        assert_eq!(run.terminals.len(), 2);
        let g = &run.g_siemens;
        assert!(
            ((g[0][1] + run.resistance_ohm.recip()) / run.resistance_ohm.recip()).abs() <= 1e-9,
            "{}: the coupling is not the reciprocal of the resistance",
            run.mesh
        );
    }
    let values: Vec<f64> = runs.iter().map(|run| run.resistance_ohm).collect();
    assert!(
        values.windows(2).all(|w| w[1] > w[0] - 1e-11 * w[0].abs()),
        "the series does not increase: {values:?}"
    );
    let n = values.len();
    let (value, order) = extrapolated(&[values[n - 3], values[n - 2], values[n - 1]]);
    let (before, order_before) = extrapolated(&[values[n - 4], values[n - 3], values[n - 2]]);
    Reference {
        value,
        error: (value - values[n - 1]).abs() + (value - before).abs(),
        order,
        order_before,
        degrees_of_freedom: runs[n - 1].n_dof,
    }
}

/// The reference of a case, in ohms: the one part of a sheet, or the sum
/// of the three parts of the via.
fn case_reference(case: &Case) -> (Vec<(String, Reference)>, f64, f64) {
    let parts: Vec<(String, &[Run])> = match &case.parts {
        Some(parts) => parts
            .iter()
            .map(|p| (p.name.clone(), &p.runs[..]))
            .collect(),
        None => vec![(case.name.clone(), case.runs.as_ref().unwrap())],
    };
    let references: Vec<(String, Reference)> = parts
        .iter()
        .map(|(name, runs)| (name.clone(), reference(runs)))
        .collect();
    let value: f64 = references.iter().map(|(_, r)| r.value).sum();
    let error: f64 = references.iter().map(|(_, r)| r.error).sum();
    (references, value, error)
}

/// One compared model: the `pex` series, the reference and the two errors.
struct Comparison {
    label: String,
    pex: Vec<(usize, f64)>,
    reference: Vec<(String, Reference)>,
    r_ref: f64,
    error_pex: f64,
    error_ref: f64,
}

impl Comparison {
    fn fine(&self) -> f64 {
        self.pex[self.pex.len() - 1].1
    }

    fn bound(&self) -> f64 {
        self.error_pex + self.error_ref
    }

    fn fails(&self) -> bool {
        (self.fine() - self.r_ref).abs() > self.bound()
    }
}

fn compare(fixture: &Fixture, model: Model) -> Comparison {
    let label = model.name().to_owned();
    let case = match model {
        Model::Plain => fixture.case("slotted"),
        _ if model.is_via() => fixture.case("via"),
        _ => fixture.case(&label),
    };
    let (references, r_ref, error_ref) = case_reference(case);
    let pex = pex_series(model);
    let values: Vec<_> = pex.iter().map(|&(_, r)| r).collect();
    let error_pex = if model == Model::Plain {
        // The control with filled slots is a straight bar, exact to roundoff.
        let expected = R_SQ * 40.0 / 10.0;
        let tolerance = BAR_TOLERANCE * expected;
        assert!(values.iter().all(|r| (r - expected).abs() <= tolerance));
        tolerance
    } else {
        pex_error(&label, &values)
    };
    Comparison {
        label,
        pex,
        reference: references,
        r_ref,
        error_pex,
        error_ref,
    }
}

fn print(comparison: &Comparison) {
    let mut line = String::new();
    let _ = write!(line, "{:>14}: pex", comparison.label);
    for (cells, r) in &comparison.pex {
        let _ = write!(line, " {r:.7} ({cells} cells)");
    }
    let _ = write!(
        line,
        "; reference {:.7} +-{:.7} [",
        comparison.r_ref, comparison.error_ref
    );
    for (name, r) in &comparison.reference {
        let _ = write!(
            line,
            " {} {:.7} (order {:.2}/{:.2}, {} dof)",
            name, r.value, r.order, r.order_before, r.degrees_of_freedom
        );
    }
    let _ = write!(
        line,
        " ]; difference {:+.7}, bound {:.7}",
        comparison.fine() - comparison.r_ref,
        comparison.bound()
    );
    eprintln!("{line}");
}

#[test]
fn the_reference_method_reads_the_straight_bar() {
    // The straight bar of linear elements carries a linear potential, so
    // every mesh of the oracle reads R_sq L / W within BAR_TOLERANCE,
    // relative, as does `pex`.
    let fixture = fixture();
    let case = fixture.case("bar");
    assert_eq!(case.shape.as_deref(), Some("rectangle"));
    let (references, r_ref, error_ref) = case_reference(case);
    let expected = R_SQ * 20.0 / 5.0;
    let check = case.check.as_ref().expect("the bar records its check");
    assert_eq!(check.tolerance, BAR_TOLERANCE);
    assert_eq!(check.expected_ohm, expected);
    for run in case.runs.as_ref().unwrap() {
        let relative = (run.resistance_ohm / expected - 1.0).abs();
        assert!(relative <= BAR_TOLERANCE, "{}: {relative:e}", run.mesh);
    }
    assert_eq!(
        check.relative_errors.len(),
        case.runs.as_ref().unwrap().len()
    );
    assert_eq!(references[0].1.order, f64::INFINITY);
    assert!(
        (r_ref / expected - 1.0).abs() <= BAR_TOLERANCE,
        "R_ref = {r_ref}"
    );
    assert!(error_ref <= BAR_TOLERANCE * expected, "error {error_ref}");
    for (cells, r) in pex_series(Model::Bar) {
        assert!(
            (r / expected - 1.0).abs() <= BAR_TOLERANCE,
            "{cells} cells: R = {r}, expected {expected}"
        );
    }
}

#[test]
fn the_fixture_draws_the_cases_of_this_file() {
    let fixture = fixture();
    assert_eq!(fixture.oracle.program, "geode");
    assert_eq!(fixture.oracle.git_sha, fixture.oracle.commit[..12]);
    assert_eq!(fixture.oracle.version, "0.10.0");
    let names: Vec<&str> = fixture.cases.iter().map(|c| c.name.as_str()).collect();
    assert_eq!(names, ["bar", "bend", "slotted", "via"]);
    assert_eq!(fixture.case("bar").extent, Some([0.0, 0.0, 20.0, 5.0]));
    let bend = fixture.case("bend");
    assert_eq!(
        bend.outline,
        Some(vec![
            [0.0, 0.0],
            [60.0, 0.0],
            [60.0, 60.0],
            [50.0, 60.0],
            [50.0, 10.0],
            [0.0, 10.0]
        ])
    );
    assert_eq!(
        fixture.case("slotted").holes,
        Some(vec![[10.0, 3.0, 30.0, 4.0], [10.0, 6.0, 30.0, 7.0]])
    );
    let via = fixture.case("via");
    let [a, b, c, d] = via.footprint.expect("the via names its footprint");
    assert_eq!([a, b, c, d], [28.0, 3.0, 32.0, 7.0]);
    assert_eq!(
        (c - a, d - b),
        (via.cut_width_um.unwrap(), via.cut_width_um.unwrap())
    );
    assert_eq!(via.cut_width_um, Some(CUT_WIDTH_UM));
    assert_eq!(via.cut_resistance_ohm, Some(CUT_RESISTANCE));
    // The cut term is the barrel alone: H / (sigma_v w^2), between
    // equipotential end faces of the footprint area.
    let ohm = via.cut_height_um.unwrap() * 1e-6
        / (via.sigma_via_s_m.unwrap() * (via.cut_width_um.unwrap() * 1e-6).powi(2));
    assert!((ohm - via.cut_resistance_ohm.unwrap()).abs() <= 1e-12 * ohm);
    let parts: Vec<&str> = via
        .parts
        .as_ref()
        .unwrap()
        .iter()
        .map(|p| p.name.as_str())
        .collect();
    assert_eq!(parts, ["lower", "barrel", "upper"]);
    let barrel = &via.parts.as_ref().unwrap()[1];
    assert_eq!(barrel.height, via.cut_height_um);
    assert_eq!(barrel.sigma_s_m, via.sigma_via_s_m);
    for run in &barrel.runs {
        assert!(
            (run.resistance_ohm - CUT_RESISTANCE).abs() <= 1e-12 * CUT_RESISTANCE,
            "the barrel reads {} on {}, expected {CUT_RESISTANCE}",
            run.resistance_ohm,
            run.mesh
        );
    }
    let lower = &via.parts.as_ref().unwrap()[0];
    let upper = &via.parts.as_ref().unwrap()[2];
    assert_eq!(lower.holes, Some(vec![[28.0, 3.0, 32.0, 7.0]]));
    assert_eq!(upper.holes, Some(vec![[28.0, 3.0, 32.0, 7.0]]));
    assert_eq!(lower.extent, Some([0.0, 0.0, 40.0, 10.0]));
    assert_eq!(upper.extent, Some([20.0, 0.0, 60.0, 10.0]));
}

#[test]
fn two_terminal_resistances_agree_with_geode_conduction() {
    let fixture = fixture();
    for model in [Model::Bend, Model::Slotted, Model::Via] {
        let comparison = compare(&fixture, model);
        print(&comparison);
        if model == Model::Via {
            let walls: Vec<_> = series(model).iter().map(via_with_wall_contacts).collect();
            let landing = (comparison.fine() - walls.last().unwrap()).abs();
            let sheet_error = pex_error("via with wall contacts", &walls);
            eprintln!("via: landing shift {landing:.9}, wall-contact refinement error {sheet_error:.9} ohm");
            assert!(
                landing + sheet_error <= comparison.error_pex,
                "landing shift {landing} + sheet error {sheet_error} exceeds stitched estimate {}",
                comparison.error_pex
            );
        }
        for (name, r) in &comparison.reference {
            if name != "barrel" {
                assert!(
                    r.order >= 1.0,
                    "{} {name}: the reference series converges at order {}",
                    comparison.label,
                    r.order
                );
                assert!(
                    (r.order - r.order_before).abs() <= ORDER_AGREEMENT,
                    "{} {name}: the observed orders {} and {} disagree",
                    comparison.label,
                    r.order,
                    r.order_before
                );
            }
        }
        assert!(
            !comparison.fails(),
            "{}: R_pex = {:.7}, R_ref = {:.7}, difference {:+.7}, bound {:.7}",
            comparison.label,
            comparison.fine(),
            comparison.r_ref,
            comparison.fine() - comparison.r_ref,
            comparison.bound()
        );
    }
}

#[test]
fn the_comparison_refuses_a_wrong_model() {
    let fixture = fixture();
    for model in [Model::Plain, Model::ViaNarrow, Model::ViaDouble] {
        let comparison = compare(&fixture, model);
        print(&comparison);
        assert!(
            comparison.fails(),
            "{}: R_pex = {:.7} passes against {:.7} with bound {:.7}",
            comparison.label,
            comparison.fine(),
            comparison.r_ref,
            comparison.bound()
        );
    }
}
