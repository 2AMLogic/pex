//! `pex::capacitance` against the field solutions of `geode-fem` for
//! conductors of finite thickness: two thick wires side by side over a
//! ground plane, the same pair under a second dielectric, and two thick
//! wires that cross on two layers.
//!
//! The reference is `pex/tests/fixtures/geode-fem.json`, which
//! `scripts/geode-fem-reference.py` writes from solves of `geode`, the
//! command-line driver of geode-fem, on tetrahedral meshes. Every case
//! was solved there on three meshes in two boxes, with the outer walls
//! of each box grounded and then natural. Nothing here calls `geode` or
//! a mesher: the test derives the reference and its error from the
//! committed series, solves the same conductors with `pex` on a
//! refinement series of panels, and holds every entry of the Maxwell
//! matrix to the sum of the two errors. The table of the results is in
//! the documentation of `pex::capacitance`; run with `--nocapture` to
//! print it:
//!
//! ```text
//! cargo test --test geode_fem -- --nocapture
//! ```
//!
//! # How the box makes the two solvers comparable
//!
//! `pex` has an unbounded ground plane and is open above; `geode` closes
//! the dielectric in a box. Grounded walls add capacitance and natural
//! ones, which carry no charge, remove it, so a diagonal entry of the
//! box brackets that of the open problem from below and above: a
//! potential admissible in the open problem restricts to one admissible
//! in the natural box, and one admissible in the grounded box extends by
//! zero to one admissible in the open problem. The reference is the
//! middle of the bracket of the far box, and half its width is the box
//! error. The near box shows the bracket closing: at the finest mesh it
//! contains the bracket of the far box.
//!
//! # The errors
//!
//! Neither error is read off the difference of the two solvers.
//!
//! * *Reference.* Per wall condition the three meshes of the far box
//!   give a Richardson extrapolation: the mesh halves at each step, so
//!   the fine value is taken back along the last change by the observed
//!   order of the series, which must be above one. The mesh error is
//!   that last change, the larger of the two wall conditions. The box
//!   error is half the grounded-natural bracket of the far box at the
//!   finest mesh. The reference error is their sum.
//! * *Panels.* The last change of the `pex` refinement series, times
//!   [`PANEL_SAFETY`]: a series converging as the `p`th power of the
//!   panel size has `1 / (2ᵖ − 1)` of its last change left, and the
//!   factor of two covers every order above 0.585. The diagonal of the
//!   matrix converges from below, which the series is held to.
//!
//! The stratified case solves with an integral tolerance of
//! [`STRATIFIED_TOLERANCE`] instead of the default 1e-9: its wall panels
//! are integrated pair by pair against the spectral remainder, which at
//! the default tolerance takes three minutes for 84 panels. The
//! tolerance moves no entry in its first six digits
//! (`stratified_case_is_independent_of_the_integral_tolerance`, ignored
//! by default for that time). Its panel series is the coarsest of the
//! three and barely moves, 44 to 84 panels, too coarse to show what the
//! graded series shows: its panel error is a floor, and the bound of
//! that case is the mesh error of the reference.
//!
//! # Negative controls
//!
//! A comparison is worth what it refuses. Solving the stratified pair as
//! if one dielectric filled all space, and solving the crossing wires
//! with the heights of their two layers exchanged, each move a self and
//! a coupling entry by more than their bounds, and the tests hold the
//! comparison to refuse both.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use pex::capacitance::{
    mesh, solve, solve_stratified, Backside, Boundary, Geometry, Maxwell, Medium, MeshControl,
    PanelMesh, Shape, SolveControl, StratifiedMedium, SurfaceConvention,
};
use pex::resistance::Point;
use pex::stackup::Stackup;
use serde::Deserialize;

/// Relative permittivity of the oxide that embeds the wires of the first
/// three cases and, in all but the stratified one, fills the half-space
/// over the ground plane.
const OXIDE: f64 = 3.9;

/// Relative permittivity of the open half-space above the top slab of
/// the stratified cases: air over the oxide, air over the polyimide.
const AIR: f64 = 1.0;

/// The factor the last change of a panel refinement series is multiplied
/// by to bound what is left of its convergence.
const PANEL_SAFETY: f64 = 2.0;

/// Integral tolerance of the stratified solve of the two-dielectric case.
const STRATIFIED_TOLERANCE: f64 = 1e-4;

/// Integral tolerance of the stratified solve of the SKY130 cases, whose
/// ten slabs take the spectral quadrature to `k = 48 / 0.175` per micrometre
/// and make each panel pair several times as costly.
const SKY130_TOLERANCE: f64 = 1e-3;

/// Length of a database unit in micrometres.
const DBU_UM: f64 = 0.001;

/// The committed stackup the SKY130 cases are drawn against, relative to
/// the root of the repository, as the fixture names it.
const SKY130_STACKUP: &str = "pex/tests/fixtures/sky130-stackup.toml";

/// The SKY130 cases: the conductor layer of the stackup each wire is drawn
/// on, its terminal and its rectangle `[x0, y0, x1, y1]` in micrometres.
fn sky130(case: &str) -> Option<Vec<(&'static str, &'static str, [f64; 4])>> {
    let wire = |layer, terminal, x0, y0, x1, y1| (layer, terminal, [x0, y0, x1, y1]);
    match case {
        "sky130-parallel-met1" => Some(vec![
            wire("met1", "left", 0.0, 0.0, 3.0, 1.0),
            wire("met1", "right", 0.0, 2.0, 3.0, 3.0),
        ]),
        "sky130-crossing-met1-met2" => Some(vec![
            wire("met1", "along_x", 0.0, 2.0, 3.0, 3.0),
            wire("met2", "along_y", 1.0, 0.0, 2.0, 3.0),
        ]),
        "sky130-neighbours-met1" => Some(vec![
            wire("met1", "left", 0.0, 0.0, 3.0, 1.0),
            wire("met1", "middle", 0.0, 2.0, 3.0, 3.0),
            wire("met1", "right", 0.0, 4.0, 3.0, 5.0),
        ]),
        _ => None,
    }
}

fn sky130_stackup() -> Stackup {
    Stackup::from_toml(include_str!("fixtures/sky130-stackup.toml")).unwrap()
}

/// The wires of a case in micrometres, `(name, [x0, y0, x1, y1, z_bottom,
/// z_top])`, over the ground plane at `z = 0`: the numbers the fixture
/// records, which [`the_fixture_draws_the_cases_of_this_file`] holds. The
/// SKY130 wires take their heights from the conductor layers of the
/// committed stackup.
fn wires(case: &str) -> Vec<(&'static str, [f64; 6])> {
    if let Some(wires) = sky130(case) {
        let stackup = sky130_stackup();
        return wires
            .into_iter()
            .map(|(layer, name, [a, b, c, d])| {
                let conductor = stackup
                    .conductors
                    .iter()
                    .find(|conductor| conductor.name == layer)
                    .unwrap();
                let bottom = conductor.z_bottom_um;
                (
                    name,
                    [
                        a,
                        b,
                        c,
                        d,
                        bottom,
                        bottom + conductor.thickness_um,
                    ],
                )
            })
            .collect();
    }
    match case {
        "parallel" | "parallel-dielectric" => vec![
            ("left", [0.0, 0.0, 10.0, 1.0, 0.5, 1.0]),
            ("right", [0.0, 2.0, 10.0, 3.0, 0.5, 1.0]),
        ],
        "crossing" => vec![
            ("along_x", [0.0, 4.5, 10.0, 5.5, 0.5, 1.0]),
            ("along_y", [4.7, 0.0, 5.3, 10.0, 1.4, 1.8]),
        ],
        _ => panic!("no case {case}"),
    }
}

/// The dielectric slabs of a case above the ground plane, `(z_bottom,
/// z_top, epsilon_r)`, closed at their top; the air of the stratified
/// cases above them is the open half-space. The SKY130 slabs are the
/// dielectrics of the committed stackup, in increasing height.
fn dielectrics(case: &str) -> Vec<(f64, f64, f64)> {
    if sky130(case).is_some() {
        let stackup = sky130_stackup();
        let mut slabs: Vec<_> = stackup
            .dielectrics
            .iter()
            .map(|slab| {
                (
                    slab.z_bottom_um,
                    slab.z_bottom_um + slab.thickness_um,
                    slab.epsilon_r,
                )
            })
            .collect();
        slabs.sort_by(|a, b| a.0.total_cmp(&b.0));
        return slabs;
    }
    match case {
        "parallel" | "crossing" => Vec::new(),
        "parallel-dielectric" => vec![(0.0, 1.0, OXIDE)],
        _ => panic!("no case {case}"),
    }
}

/// How a case is solved in `pex`: one dielectric over the ground plane,
/// or a stratified one.
#[derive(Clone, Copy, PartialEq)]
enum Model {
    Homogeneous,
    Stratified,
}

fn model(case: &str) -> Model {
    if dielectrics(case).is_empty() {
        Model::Homogeneous
    } else {
        Model::Stratified
    }
}

/// The integral tolerance of a case's stratified solve.
fn tolerance(case: &str) -> f64 {
    if sky130(case).is_some() {
        SKY130_TOLERANCE
    } else {
        STRATIFIED_TOLERANCE
    }
}

/// The stackup of the wires of a case, one conductor layer each, and of
/// its dielectric slabs. With `exchange`, the two conductor layers swap
/// their heights, each keeping its thickness. The SKY130 cases take the
/// committed stackup as it is, `exchange` apart.
fn stackup(case: &str, exchange: bool) -> Stackup {
    if sky130(case).is_some() {
        let mut stackup = sky130_stackup();
        if exchange {
            let (first, second) = {
                let mut layers = stackup
                    .conductors
                    .iter()
                    .filter(|conductor| {
                        sky130(case)
                            .unwrap()
                            .iter()
                            .any(|(layer, _, _)| *layer == conductor.name)
                    })
                    .map(|conductor| conductor.z_bottom_um)
                    .collect::<Vec<_>>();
                layers.sort_by(f64::total_cmp);
                (layers[0], layers[layers.len() - 1])
            };
            for conductor in &mut stackup.conductors {
                if (conductor.z_bottom_um - first).abs() < 1e-9 {
                    conductor.z_bottom_um = second;
                } else if (conductor.z_bottom_um - second).abs() < 1e-9 {
                    conductor.z_bottom_um = first;
                }
            }
        }
        return stackup;
    }
    let wires = wires(case);
    // The keys of the root table come before any `[[table]]` of it.
    let mut text = String::from("vias = []\n");
    if dielectrics(case).is_empty() {
        text.push_str("dielectrics = []\n");
    }
    for (z_bottom, z_top, epsilon_r) in dielectrics(case) {
        let _ = write!(
            text,
            "[[dielectrics]]\nz_bottom_um = {z_bottom}\nthickness_um = {}\nepsilon_r = \
             {epsilon_r}\n\n",
            z_top - z_bottom
        );
    }
    for (index, (name, wire)) in wires.iter().enumerate() {
        let height = if exchange {
            wires[1 - index].1[4]
        } else {
            wire[4]
        };
        let _ = write!(
            text,
            "[[conductors]]\nname = \"{name}\"\ngds_layer = {}\ngds_datatype = \
             20\nz_bottom_um = {height}\nthickness_um = {}\nsheet_resistance_ohm_per_sq = \
             0.1\netch_bias_um = 0.0\n\n",
            68 + index,
            wire[5] - wire[4]
        );
    }
    Stackup::from_toml(&text).unwrap()
}

fn dbu(um: f64) -> i64 {
    (um / DBU_UM).round() as i64
}

fn geometry<'a>(stackup: &'a Stackup, case: &str) -> Geometry<'a> {
    let layers: Vec<&str> = sky130(case)
        .map(|wires| wires.iter().map(|(layer, _, _)| *layer).collect())
        .unwrap_or_else(|| wires(case).iter().map(|(name, _)| *name).collect());
    let shapes = wires(case)
        .into_iter()
        .zip(layers)
        .map(|((name, [x0, y0, x1, y1, _, _]), layer)| Shape {
            layer: layer.to_owned(),
            conductor: name.to_owned(),
            outline: vec![
                Point::new(dbu(x0), dbu(y0)),
                Point::new(dbu(x1), dbu(y0)),
                Point::new(dbu(x1), dbu(y1)),
                Point::new(dbu(x0), dbu(y1)),
            ],
            holes: Vec::new(),
        })
        .collect();
    Geometry {
        stackup,
        dbu_um: DBU_UM,
        surface: SurfaceConvention::FiniteThickness,
        floating: Default::default(),
        shapes,
    }
}

/// The panel refinement series of a case, coarse to fine: the largest
/// panel edge in micrometres and the grading of the cells next to every
/// conductor edge. The stratified cases stop early, since their wall
/// panels are integrated pair by pair and take minutes: the pair under
/// air at 84 panels, the SKY130 cases, whose ten slabs make a pair several
/// times as costly, at even cells of 1.5 and 1 µm on wires 3 µm long.
fn series(case: &str) -> Vec<MeshControl> {
    let graded = |max_edge_um, edge_grading| MeshControl {
        max_edge_um,
        edge_grading,
    };
    match case {
        "parallel" | "crossing" => vec![graded(0.5, 1), graded(0.5, 2), graded(0.5, 3)],
        "parallel-dielectric" => vec![graded(2.0, 0), graded(1.0, 0)],
        _ if sky130(case).is_some() => vec![graded(1.5, 0), graded(1.0, 0)],
        _ => panic!("no case {case}"),
    }
}

/// The stratified medium of a case, from its stackup and the air above.
fn stratified(stackup: &Stackup) -> StratifiedMedium {
    StratifiedMedium::new(stackup, AIR, Backside::Ground).unwrap()
}

/// Solves `panels` the way its case is modelled, with the invariants of
/// a Maxwell matrix held: reciprocal, a positive diagonal and no
/// positive coupling.
fn solved(case: &str, panels: &PanelMesh, stackup: &Stackup) -> Maxwell {
    let integral_tolerance = match model(case) {
        Model::Homogeneous => 1e-9,
        Model::Stratified => tolerance(case),
    };
    let control = SolveControl {
        integral_tolerance,
        ..SolveControl::default()
    };
    let maxwell = match model(case) {
        Model::Homogeneous => solve(
            panels,
            &Medium {
                epsilon_r: OXIDE,
                boundary: Boundary::GroundPlane { z_um: 0.0 },
            },
            &control,
        ),
        Model::Stratified => solve_stratified(panels, &stratified(stackup), &control),
    }
    .unwrap_or_else(|error| panic!("expected a solve, got {error}"));
    let c = &maxwell.matrix;
    assert_eq!(maxwell.conductors, panels.conductors);
    for i in 0..c.len() {
        assert!(c[i][i] > 0.0);
        for j in 0..i {
            assert!(
                c[i][j] <= 0.0,
                "C[{i}][{j}] = {:e} is a positive coupling",
                c[i][j]
            );
            assert!((c[i][j] - c[j][i]).abs() <= 1e-12 * (c[i][i] * c[j][j]).sqrt());
        }
    }
    maxwell
}

/// The panel series of a case solved with `pex`: the panel count and the
/// matrix of each mesh, coarse to fine.
fn panel_series(case: &str, exchange: bool) -> Vec<(usize, Maxwell)> {
    let stackup = stackup(case, exchange);
    let geometry = geometry(&stackup, case);
    series(case)
        .into_iter()
        .map(|control| {
            let panels = mesh(&geometry, &control).unwrap();
            let count = panels.panels.len();
            (count, solved(case, &panels, &stackup))
        })
        .collect()
}

/// The panel error of every entry: the last change of the series, times
/// [`PANEL_SAFETY`].
fn panel_errors(runs: &[(usize, Maxwell)]) -> Vec<Vec<f64>> {
    let before = &runs[runs.len() - 2].1.matrix;
    let last = &runs[runs.len() - 1].1.matrix;
    (0..last.len())
        .map(|i| {
            (0..last.len())
                .map(|j| PANEL_SAFETY * (last[i][j] - before[i][j]).abs())
                .collect()
        })
        .collect()
}

/// The panel error of a SKY130 case that its two even meshes do not show.
/// Even cells stay far from the charge crowded at the conductor edges, so
/// two of them can differ by little and both be short of the limit: the
/// outer coupling of the three wires changes by 0.6% between them and is
/// 6% short. A graded series is out of reach on the stack, so it is solved
/// in one dielectric on the same conductors, where it takes seconds: the
/// error of each entry is what the last even mesh lacks of the finest
/// graded one, plus what that one may still lack, [`PANEL_SAFETY`] times
/// its last change, relative to the value on the even mesh.
fn graded_panel_errors(case: &str, pex: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let stackup = stackup(case, false);
    let homogeneous = |control: MeshControl| {
        let panels = mesh(&geometry(&stackup, case), &control).unwrap();
        solve(
            &panels,
            &Medium {
                epsilon_r: OXIDE,
                boundary: Boundary::GroundPlane { z_um: 0.0 },
            },
            &SolveControl::default(),
        )
        .unwrap()
        .matrix
    };
    let graded = |edge_grading| {
        homogeneous(MeshControl {
            max_edge_um: 0.5,
            edge_grading,
        })
    };
    let even = homogeneous(series(case).pop().unwrap());
    let (before, finest) = (graded(2), graded(3));
    (0..pex.len())
        .map(|i| {
            (0..pex.len())
                .map(|j| {
                    let short = (finest[i][j] - even[i][j]).abs()
                        + PANEL_SAFETY * (finest[i][j] - before[i][j]).abs();
                    short / even[i][j].abs() * pex[i][j].abs()
                })
                .collect()
        })
        .collect()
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
    mesher_version: String,
}

#[derive(Deserialize)]
struct Case {
    name: String,
    /// The committed stackup a SKY130 case is drawn against, which fixes
    /// the heights of its wires and its dielectrics; absent otherwise.
    stackup: Option<String>,
    wires: BTreeMap<String, [f64; 6]>,
    /// `[z_bottom, z_top, epsilon_r]`; the top of the slab that reaches
    /// the top of the box is absent.
    dielectrics: Vec<(f64, Option<f64>, f64)>,
    runs: Vec<Run>,
}

#[derive(Deserialize, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
#[serde(rename_all = "lowercase")]
enum Walls {
    Grounded,
    Natural,
}

#[derive(Deserialize)]
struct Run {
    #[serde(rename = "box")]
    box_: String,
    walls: Walls,
    mesh: String,
    terminals: Vec<String>,
    n_dof: usize,
    c_farad: Vec<Vec<f64>>,
}

fn fixture() -> Fixture {
    serde_json::from_str(include_str!("fixtures/geode-fem.json")).unwrap()
}

/// The reference of one entry of the matrix.
#[derive(Clone, Copy)]
struct Entry {
    /// The middle of the bracket of the far box, each side
    /// extrapolated in the mesh size.
    value: f64,
    /// The larger last change of the mesh series over the two wall
    /// conditions.
    mesh_error: f64,
    /// Half the grounded-natural bracket at the finest mesh.
    box_error: f64,
    /// The observed order of convergence of the mesh series, the smaller
    /// of the two wall conditions.
    order: f64,
}

/// The reference of a case.
struct Reference {
    terminals: Vec<String>,
    degrees_of_freedom: usize,
    entries: Vec<Vec<Entry>>,
}

/// The value a series of three meshes, whose size halves at each step,
/// converges to at its observed order: the changes of the series fall as
/// `2^-p`, so the fine value is taken back along the last change by
/// `1 / (2^p - 1)`. Returns the order `p`; a last change of zero leaves
/// the fine value, at an infinite order.
fn extrapolated(series: &[f64; 3]) -> (f64, f64) {
    let (first, last) = (series[0] - series[1], series[1] - series[2]);
    if last == 0.0 {
        return (series[2], f64::INFINITY);
    }
    let ratio = first / last;
    (series[2] - last / (ratio - 1.0), ratio.log2())
}

impl Fixture {
    fn case(&self, name: &str) -> &Case {
        self.cases
            .iter()
            .find(|case| case.name == name)
            .unwrap_or_else(|| panic!("no case {name} in the fixture"))
    }
}

impl Case {
    fn run(&self, box_: &str, walls: Walls, mesh: &str) -> &Run {
        self.runs
            .iter()
            .find(|run| run.box_ == box_ && run.walls == walls && run.mesh == mesh)
            .unwrap_or_else(|| panic!("no run {box_} {walls:?} {mesh} of {}", self.name))
    }
}

/// Derives the reference of a case from its committed series.
fn reference(case: &Case) -> Reference {
    let n = case.runs[0].terminals.len();
    let far = |i: usize, j: usize, walls: Walls| {
        [
            case.run("far", walls, "coarse").c_farad[i][j],
            case.run("far", walls, "medium").c_farad[i][j],
            case.run("far", walls, "fine").c_farad[i][j],
        ]
    };
    let blank = || Entry {
        value: 0.0,
        mesh_error: 0.0,
        box_error: 0.0,
        order: f64::INFINITY,
    };
    let mut entries = vec![vec![blank(); n]; n];
    for (i, row) in entries.iter_mut().enumerate() {
        for (j, entry) in row.iter_mut().enumerate() {
            let grounded = far(i, j, Walls::Grounded);
            let natural = far(i, j, Walls::Natural);
            let (g, order_g) = extrapolated(&grounded);
            let (n_, order_n) = extrapolated(&natural);
            *entry = Entry {
                value: 0.5 * (g + n_),
                mesh_error: (grounded[1] - grounded[2])
                    .abs()
                    .max((natural[1] - natural[2]).abs()),
                box_error: 0.5 * (grounded[2] - natural[2]).abs(),
                order: order_g.min(order_n),
            };
        }
    }
    Reference {
        terminals: case.runs[0].terminals.clone(),
        degrees_of_freedom: case.run("far", Walls::Grounded, "fine").n_dof,
        entries,
    }
}

/// The committed series is regular enough to be extrapolated: every
/// series of the far box converges at an order above one, the bracket of
/// the near box has the grounded walls above the natural ones and closes
/// around the far box, and the bracket of the far box is within the mesh
/// error, so that the box is far enough for the mesh the reference has.
fn check_series(case: &Case, reference: &Reference) {
    let fine = |box_: &str, walls: Walls| case.run(box_, walls, "fine").c_farad.clone();
    let far = [fine("far", Walls::Grounded), fine("far", Walls::Natural)];
    let near = [fine("near", Walls::Grounded), fine("near", Walls::Natural)];
    let n = reference.terminals.len();
    for i in 0..n {
        for j in 0..n {
            let entry = &reference.entries[i][j];
            assert!(
                entry.order >= 1.0,
                "{} C[{i}][{j}]: the mesh series converges at order {}",
                case.name,
                entry.order
            );
            assert!(
                entry.box_error <= entry.mesh_error,
                "{} C[{i}][{j}]: the far box brackets by {:.3}%, more than the mesh error of                  {:.3}%",
                case.name,
                100.0 * entry.box_error / entry.value.abs(),
                100.0 * entry.mesh_error / entry.value.abs()
            );
            assert!(
                near[0][i][j] >= near[1][i][j],
                "{} C[{i}][{j}]: the grounded walls of the near box give the smaller value",
                case.name
            );
        }
        let (g, n_) = (far[0][i][i], far[1][i][i]);
        let (gn, nn) = (near[0][i][i], near[1][i][i]);
        assert!(
            gn >= g && nn <= n_,
            "{} C[{i}][{i}]: the bracket of the near box does not contain that of the far box",
            case.name
        );
        let shift = 0.5 * ((gn + nn) - (g + n_)).abs();
        assert!(
            shift <= 0.5 * (gn - nn),
            "{} C[{i}][{i}]: the middles of the boxes differ by more than the near bracket",
            case.name
        );
    }
}

/// One compared entry: the two values, their difference, and the two
/// errors it is held to.
struct Comparison {
    row: usize,
    column: usize,
    pex: f64,
    reference: f64,
    difference: f64,
    panel_error: f64,
    reference_error: f64,
}

impl Comparison {
    fn bound(&self) -> f64 {
        self.panel_error + self.reference_error
    }

    fn fails(&self) -> bool {
        self.difference.abs() > self.bound()
    }

    fn self_entry(&self) -> bool {
        self.row == self.column
    }
}

/// Compares a `pex` matrix with the reference entry by entry; a self
/// and a coupling entry are each held to their own bound.
fn compare(pex: &[Vec<f64>], panel_error: &[Vec<f64>], reference: &Reference) -> Vec<Comparison> {
    let n = reference.terminals.len();
    let mut rows = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            let entry = &reference.entries[i][j];
            rows.push(Comparison {
                row: i,
                column: j,
                pex: pex[i][j],
                reference: entry.value,
                difference: pex[i][j] - entry.value,
                panel_error: panel_error[i][j],
                reference_error: entry.mesh_error + entry.box_error,
            });
        }
    }
    rows
}

/// What a case gave: its panel series, and every entry compared.
struct Measured {
    panel_error: Vec<Vec<f64>>,
    rows: Vec<Comparison>,
}

/// Solves a case with `pex`, checks the committed series, compares every
/// entry and prints the table.
fn measure(case: &str) -> Measured {
    let committed = fixture();
    let committed = committed.case(case);
    let reference = reference(committed);
    check_series(committed, &reference);
    let runs = panel_series(case, false);
    assert_eq!(runs[0].1.conductors, reference.terminals);
    for pair in runs.windows(2) {
        let (before, last) = (&pair[0].1.matrix, &pair[1].1.matrix);
        for i in 0..before.len() {
            assert!(
                last[i][i] >= before[i][i],
                "{case}: C[{i}][{i}] falls from {:e} to {:e} under refinement",
                before[i][i],
                last[i][i]
            );
        }
    }
    let last = &runs[runs.len() - 1].1.matrix;
    let mut panel_error = panel_errors(&runs);
    if sky130(case).is_some() {
        // The larger of the two estimates, entry by entry.
        for (row, graded) in panel_error
            .iter_mut()
            .zip(graded_panel_errors(case, last))
        {
            for (error, graded) in row.iter_mut().zip(graded) {
                *error = error.max(graded);
            }
        }
    }
    let rows = compare(last, &panel_error, &reference);
    let panels: Vec<String> = runs.iter().map(|(count, _)| count.to_string()).collect();
    eprintln!(
        "\n{case}: {} panels on the pex series, {} degrees of freedom on the finest geode mesh",
        panels.join(", "),
        reference.degrees_of_freedom
    );
    eprintln!(
        "{:>9} {:>9} {:>12} {:>12} {:>8} {:>8} {:>8} {:>8} {:>5}",
        "row", "column", "pex fF", "geode fF", "diff %", "panel %", "mesh %", "box %", "order"
    );
    for row in &rows {
        let percent = |x: f64| 100.0 * x / row.reference.abs();
        let entry = &reference.entries[row.row][row.column];
        eprintln!(
            "{:>9} {:>9} {:>12.6} {:>12.6} {:>8.3} {:>8.3} {:>8.3} {:>8.3} {:>5.2}",
            reference.terminals[row.row],
            reference.terminals[row.column],
            row.pex * 1e15,
            row.reference * 1e15,
            percent(row.difference),
            percent(row.panel_error),
            percent(entry.mesh_error),
            percent(entry.box_error),
            entry.order
        );
    }
    for (index, (count, maxwell)) in runs.iter().enumerate() {
        let c = &maxwell.matrix;
        let cells: Vec<String> = c
            .iter()
            .flat_map(|row| row.iter().map(|value| format!("{:.6}", value * 1e15)))
            .collect();
        eprintln!("  pex mesh {index}, {count} panels: {} fF", cells.join(" "));
    }
    Measured { panel_error, rows }
}

/// Holds every entry of a case within the sum of its two errors.
fn assert_agrees(case: &str, rows: &[Comparison]) {
    let failing: Vec<String> = rows
        .iter()
        .filter(|row| row.fails())
        .map(|row| {
            format!(
                "C[{}][{}]: {:.6} against {:.6} fF, {:+.3}% where the bound is {:.3}%",
                row.row,
                row.column,
                row.pex * 1e15,
                row.reference * 1e15,
                100.0 * row.difference / row.reference.abs(),
                100.0 * row.bound() / row.reference.abs()
            )
        })
        .collect();
    assert!(
        failing.is_empty(),
        "{case} disagrees with geode-fem beyond the combined error: {}",
        failing.join("; ")
    );
}

/// Holds that the comparison refuses a wrong model of a case: a self
/// entry and a coupling entry each move by more than their bounds.
fn assert_refused(case: &str, what: &str, rows: &[Comparison]) {
    let largest = |self_entry: bool| {
        rows.iter()
            .filter(|row| row.self_entry() == self_entry)
            .map(|row| row.difference.abs() / row.bound())
            .fold(0.0, f64::max)
    };
    let (self_over, coupling_over) = (largest(true), largest(false));
    eprintln!(
        "{case}, {what}: the largest change over its bound is {self_over:.1} on a self entry and \
         {coupling_over:.1} on a coupling entry"
    );
    assert!(
        rows.iter().any(|row| row.self_entry() && row.fails()),
        "{case}, {what}: no self entry moves by more than its bound"
    );
    assert!(
        rows.iter().any(|row| !row.self_entry() && row.fails()),
        "{case}, {what}: no coupling entry moves by more than its bound"
    );
}

#[test]
fn the_fixture_draws_the_cases_of_this_file() {
    let fixture = fixture();
    assert_eq!(fixture.oracle.program, "geode");
    assert_eq!(fixture.oracle.version, "0.10.0");
    assert_eq!(fixture.oracle.mesher_version, "5.0.0");
    assert_eq!(fixture.oracle.git_sha.len(), 12);
    assert_eq!(fixture.oracle.commit.len(), 40);
    assert_eq!(fixture.cases.len(), 6);
    for case in &fixture.cases {
        assert_eq!(
            case.stackup.is_some(),
            sky130(&case.name).is_some(),
            "{}",
            case.name
        );
        if let Some(stackup) = &case.stackup {
            assert_eq!(stackup, SKY130_STACKUP, "{}", case.name);
        }
        let wires = wires(&case.name);
        assert_eq!(case.wires.len(), wires.len(), "{}", case.name);
        for (name, wire) in &wires {
            assert_eq!(case.wires[*name], *wire, "{}: wire {name}", case.name);
        }
        let slabs = dielectrics(&case.name);
        assert_eq!(case.dielectrics.len(), slabs.len() + 1, "{}", case.name);
        for ((bottom, top, epsilon_r), (want_bottom, want_top, want_epsilon)) in
            case.dielectrics.iter().zip(slabs)
        {
            assert_eq!(
                (*bottom, *epsilon_r),
                (want_bottom, want_epsilon),
                "{}",
                case.name
            );
            assert_eq!(*top, Some(want_top), "{}", case.name);
        }
        let last = case.dielectrics.last().unwrap();
        assert_eq!(last.1, None, "{}: the last slab is open", case.name);
        assert_eq!(
            last.2,
            match model(&case.name) {
                Model::Homogeneous => OXIDE,
                Model::Stratified => AIR,
            },
            "{}",
            case.name
        );
        for run in &case.runs {
            assert_eq!(run.terminals, reference(case).terminals, "{}", case.name);
            for row in &run.c_farad {
                assert_eq!(row.len(), wires.len(), "{}", case.name);
            }
        }
    }
}

#[test]
fn thick_parallel_wires_over_ground_agree_with_geode_fem() {
    assert_agrees("parallel", &measure("parallel").rows);
}

#[test]
fn thick_parallel_wires_under_a_second_dielectric_agree_with_geode_fem() {
    let case = "parallel-dielectric";
    let measured = measure(case);
    assert_agrees(case, &measured.rows);

    // Negative control: the same wires as if the oxide filled all space.
    let reference = reference(fixture().case(case));
    let stackup = stackup(case, false);
    let panels = mesh(&geometry(&stackup, case), &series(case)[1]).unwrap();
    let uniform = solve(
        &panels,
        &Medium {
            epsilon_r: OXIDE,
            boundary: Boundary::GroundPlane { z_um: 0.0 },
        },
        &SolveControl::default(),
    )
    .unwrap();
    let rows = compare(&uniform.matrix, &measured.panel_error, &reference);
    assert_refused(case, "one uniform dielectric", &rows);
}

#[test]
fn crossing_wires_on_two_layers_agree_with_geode_fem() {
    let case = "crossing";
    let measured = measure(case);
    assert_agrees(case, &measured.rows);

    // Negative control: the heights of the two layers exchanged.
    let reference = reference(fixture().case(case));
    let exchanged = panel_series(case, true).pop().unwrap().1.matrix;
    let rows = compare(&exchanged, &measured.panel_error, &reference);
    assert_refused(case, "the layers' heights exchanged", &rows);
}

/// The stratified case at [`STRATIFIED_TOLERANCE`] against the default
/// tolerance. Ignored by default: the default takes minutes on 84 wall
/// and face panels.
#[test]
#[ignore = "the default integral tolerance takes minutes on wall panels"]
fn stratified_case_is_independent_of_the_integral_tolerance() {
    let case = "parallel-dielectric";
    let stackup = stackup(case, false);
    let panels = mesh(&geometry(&stackup, case), &series(case)[1]).unwrap();
    let medium = stratified(&stackup);
    let loose = solve_stratified(
        &panels,
        &medium,
        &SolveControl {
            integral_tolerance: STRATIFIED_TOLERANCE,
            ..SolveControl::default()
        },
    )
    .unwrap();
    let tight = solve_stratified(&panels, &medium, &SolveControl::default()).unwrap();
    for (loose, tight) in loose
        .matrix
        .iter()
        .flatten()
        .zip(tight.matrix.iter().flatten())
    {
        eprintln!("{loose:e} against {tight:e} F");
        assert!(
            (loose - tight).abs() <= 1e-6 * tight.abs(),
            "{loose:e} against {tight:e} F"
        );
    }
}

/// The committed SKY130 stackup loads and is the stack the cases solve:
/// its conductors from li1 to met5 with the cuts between them, its slabs
/// contiguous from the ground plane to the top of the polyimide, every
/// conductor inside one slab but met5, which crosses one face, and the
/// stratified medium resolves.
#[test]
fn the_sky130_stackup_loads() {
    let stackup = sky130_stackup();
    let names: Vec<&str> = stackup
        .conductors
        .iter()
        .map(|conductor| conductor.name.as_str())
        .collect();
    assert_eq!(names, ["li1", "met1", "met2", "met3", "met4", "met5"]);
    assert_eq!(stackup.vias.len(), 5);
    assert_eq!(stackup.dielectrics.len(), 10);
    for (conductor, gds) in stackup.conductors.iter().zip([
        (67, 20),
        (68, 20),
        (69, 20),
        (70, 20),
        (71, 20),
        (72, 20),
    ]) {
        assert_eq!(
            (conductor.gds_layer, conductor.gds_datatype),
            gds,
            "{}",
            conductor.name
        );
        assert!(conductor.sheet_resistance_ohm_per_sq > 0.0);
    }
    let met1 = stackup
        .conductors
        .iter()
        .find(|conductor| conductor.name == "met1")
        .unwrap();
    assert_eq!(met1.z_bottom_um, 1.3761);
    assert_eq!(met1.thickness_um, 0.36);
    let mut slabs: Vec<_> = stackup.dielectrics.iter().collect();
    slabs.sort_by(|a, b| a.z_bottom_um.total_cmp(&b.z_bottom_um));
    assert_eq!(slabs[0].z_bottom_um, 0.0);
    for pair in slabs.windows(2) {
        let top = pair[0].z_bottom_um + pair[0].thickness_um;
        assert!(
            (top - pair[1].z_bottom_um).abs() < 1e-12,
            "a slab ends at {top} and the next starts at {}",
            pair[1].z_bottom_um
        );
    }
    for conductor in &stackup.conductors {
        let top = conductor.z_bottom_um + conductor.thickness_um;
        let crossed: Vec<f64> = slabs
            .iter()
            .map(|slab| slab.z_bottom_um)
            .filter(|&face| face > conductor.z_bottom_um + 1e-12 && face < top - 1e-12)
            .collect();
        // TOPNIT ends inside the met5 level, as the file states.
        let expected: &[f64] = if conductor.name == "met5" {
            &[5.7488]
        } else {
            &[]
        };
        assert_eq!(crossed, expected, "{}", conductor.name);
    }
    for via in &stackup.vias {
        let lower = stackup
            .conductors
            .iter()
            .find(|conductor| conductor.name == via.lower)
            .unwrap();
        let upper = stackup
            .conductors
            .iter()
            .find(|conductor| conductor.name == via.upper)
            .unwrap();
        assert!(lower.z_bottom_um < upper.z_bottom_um, "{}", via.lower);
    }
    stratified(&stackup);
}

/// The SKY130 stratified solve at [`SKY130_TOLERANCE`] against
/// [`STRATIFIED_TOLERANCE`]. Ignored by default: the tighter tolerance
/// takes about a minute on this stack for 28 panels.
#[test]
#[ignore = "the tighter integral tolerance takes a minute on this stack"]
fn sky130_stratified_solve_is_independent_of_the_integral_tolerance() {
    let case = "sky130-parallel-met1";
    let stackup = stackup(case, false);
    let panels = mesh(&geometry(&stackup, case), &series(case)[1]).unwrap();
    let medium = stratified(&stackup);
    let loose = solve_stratified(
        &panels,
        &medium,
        &SolveControl {
            integral_tolerance: SKY130_TOLERANCE,
            ..SolveControl::default()
        },
    )
    .unwrap();
    let tight = solve_stratified(
        &panels,
        &medium,
        &SolveControl {
            integral_tolerance: STRATIFIED_TOLERANCE,
            ..SolveControl::default()
        },
    )
    .unwrap();
    for (loose, tight) in loose
        .matrix
        .iter()
        .flatten()
        .zip(tight.matrix.iter().flatten())
    {
        eprintln!("{loose:e} against {tight:e} F");
        assert!(
            (loose - tight).abs() <= 1e-4 * tight.abs(),
            "{loose:e} against {tight:e} F"
        );
    }
}

#[test]
fn sky130_met1_wires_side_by_side_agree_with_geode_fem() {
    let case = "sky130-parallel-met1";
    let measured = measure(case);
    assert_agrees(case, &measured.rows);

    // Negative control: the same wires as if one dielectric of 3.9 filled
    // the stack, the value the interlevel oxides are quoted at.
    let reference = reference(fixture().case(case));
    let stackup = stackup(case, false);
    let panels = mesh(&geometry(&stackup, case), &series(case)[1]).unwrap();
    let uniform = solve(
        &panels,
        &Medium {
            epsilon_r: OXIDE,
            boundary: Boundary::GroundPlane { z_um: 0.0 },
        },
        &SolveControl::default(),
    )
    .unwrap();
    let rows = compare(&uniform.matrix, &measured.panel_error, &reference);
    assert_refused(case, "one dielectric of 3.9", &rows);
}

#[test]
fn sky130_met1_wire_between_neighbours_agrees_with_geode_fem() {
    let case = "sky130-neighbours-met1";
    let measured = measure(case);
    assert_agrees(case, &measured.rows);
}

#[test]
fn sky130_met1_met2_crossing_agrees_with_geode_fem() {
    let case = "sky130-crossing-met1-met2";
    let measured = measure(case);
    assert_agrees(case, &measured.rows);

    // Negative control: the heights of the two layers exchanged.
    let reference = reference(fixture().case(case));
    let stackup = stackup(case, true);
    let panels = mesh(&geometry(&stackup, case), &series(case)[1]).unwrap();
    let exchanged = solved(case, &panels, &stackup).matrix;
    let rows = compare(&exchanged, &measured.panel_error, &reference);
    // Only a self entry can tell: the wires keep their distance, and the
    // coupling moves by less than 1% even in one dielectric.
    assert!(
        rows.iter().any(|row| row.self_entry() && row.fails()),
        "{case}, the layers' heights exchanged: no self entry moves by more than its bound"
    );

    // Negative control of the coupling: one dielectric of 3.9.
    let stackup = self::stackup(case, false);
    let panels = mesh(&geometry(&stackup, case), &series(case)[1]).unwrap();
    let uniform = solve(
        &panels,
        &Medium {
            epsilon_r: OXIDE,
            boundary: Boundary::GroundPlane { z_um: 0.0 },
        },
        &SolveControl::default(),
    )
    .unwrap();
    let rows = compare(&uniform.matrix, &measured.panel_error, &reference);
    assert_refused(case, "one dielectric of 3.9", &rows);
}
