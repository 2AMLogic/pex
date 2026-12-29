//! `pex::capacitance::solve_admittance` against the field solutions of
//! `geode-fem` for thick conductors in oxide over conductive silicon: one
//! trace over a grounded backside, and a coupled pair of wires with the
//! backside grounded and open. Each case is solved well below, at and well
//! above the knee of its substrate.
//!
//! The reference is `pex/tests/fixtures/geode-admittance.json`, which
//! `scripts/geode-admittance-reference.py` writes from `geode eqs` solves
//! on tetrahedral meshes. Nothing here calls `geode` or a mesher: the test
//! derives the reference and its error from the committed series, solves
//! the same conductors with `pex` on a refinement series of panels, and
//! holds every self and mutual entry of `G` and of `C_eff`, at every
//! frequency, to `|M_pex - M_ref| <= error_pex + error_ref`. The table of
//! the results is in the documentation of `pex::capacitance`; print it
//! with:
//!
//! ```text
//! cargo test --test geode_admittance -- --nocapture
//! ```
//!
//! # The knee
//!
//! The frequencies are 0.01, 1 and 100 times
//! `f_p = σ / (2π (ε_si + ε_ox d_si / d_ox))`, the pole of equation (5) of
//! `pex::capacitance::admittance` for the 0.5 µm of oxide under the wires
//! over the 4 µm of silicon. It lies below the relaxation `σ / (2π ε_si)`
//! of silicon. `C_eff` falls across `f_p`, and `G` rises monotonically
//! through it to a plateau.
//!
//! # The errors
//!
//! Neither error is read off the difference of the two solvers.
//!
//! * *Reference, mesh.* The three meshes halve every element size of the
//!   whole domain at each step, so the finest value is taken back along
//!   the last change by the observed order of the series, and the mesh
//!   error is that last change. A series whose order is below
//!   [`MIN_ORDER`], or that turns back on itself, is not extrapolated: the
//!   mesh error is then the larger of its two changes.
//! * *Reference, box, grounded backside.* The walls of the box are solved
//!   grounded and natural, and the reference is the middle of the two
//!   extrapolations. The box error is the larger of half their difference
//!   at the finest mesh and the change from the near box to the far one on
//!   the medium mesh.
//! * *Reference, box, open backside.* The sheet of silicon spreads its
//!   charge over millimetres at the lowest frequency, so the boxes grow by
//!   decades from 200 µm to 200 mm, with air below the silicon and every
//!   wall at zero volts. The meshes are refined in the 20 mm box; the
//!   medium mesh gives the step from it to the 200 mm box, which is added
//!   to the value and, in magnitude, is the box error.
//! * *Panels.* The change of `pex` from cells graded once towards every
//!   edge to cells graded twice, times [`PANEL_SAFETY`], as in
//!   `geode_fem.rs`: a series converging as the `p`th power of the panel
//!   size has `1 / (2^p - 1)` of its last change left, and the factor of two
//!   covers every order above 0.585. A third grading takes minutes per case,
//!   so the order is held by the ignored test `the_panel_series_converges`.
//!   Both tests check the panel error against the study's fixed limits.
//!   Otherwise a bad fine solve could increase its own allowance.
//!   Reproduce the study with
//!   `cargo test --release --test geode_admittance the_panel_series_converges -- --ignored --nocapture`.

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::fmt::Write as _;

#[path = "common/admittance.rs"]
mod admittance_checks;
mod common;

use common::{ngspice_on_path, ngspice_raw, parse_raw, Raw};
use pex::capacitance::{
    mesh, solve_admittance, Admittance, Backside, Geometry, MeshControl, PanelMesh, Shape,
    SolveControl, StratifiedMedium, SurfaceConvention, EPSILON_0,
};
use pex::resistance::Point;
use pex::spice::{write_rc_subckt, Error as SpiceError};
use pex::stackup::Stackup;
use serde::Deserialize;

const OXIDE: f64 = 3.9;
const SILICON: f64 = 11.9;
const AIR: f64 = 1.0;
/// Height of the silicon, which fills `0 <= z <= SILICON_UM`.
const SILICON_UM: f64 = 4.0;
/// Bottom and top of the wires, micrometres.
const WIRE_Z: [f64; 2] = [4.5, 5.0];
/// Length of a database unit in micrometres.
const DBU_UM: f64 = 0.001;
const FACTORS: [f64; 3] = [0.01, 1.0, 100.0];
const PANEL_SAFETY: f64 = 2.0;
/// The smallest observed order of a reference mesh series that is
/// extrapolated.
const MIN_ORDER: f64 = 1.0;
/// Integral tolerance of the `pex` solves, which moves no entry in its
/// first five digits from a tolerance of 1e-6.
const INTEGRAL_TOLERANCE: f64 = 1e-4;
/// Relative tolerance of a port current of ngspice against the admittance.
const NGSPICE_RTOL: f64 = 1e-9;

struct Spec {
    name: &'static str,
    open: bool,
    sigma: f64,
    /// `(name, [x0, y0, x1, y1])` in micrometres.
    wires: &'static [(&'static str, [f64; 4])],
    /// Upper limits on the panel error in S and F, in `FACTORS` order.
    /// Each row is [self, mutual], shared by symmetry.
    g_limits: [[f64; 2]; 3],
    c_limits: [[f64; 2]; 3],
}

// From the PEX-only panel series at 9928efc8. For each row take twice the
// largest absolute change from grading 1 to 2 over the diagonal entries,
// and likewise over the off-diagonals. Add 25% headroom and round up to
// two significant digits. The trace has no mutual entry.
const TRACE: Spec = Spec {
    name: "trace",
    open: false,
    sigma: 100.0,
    wires: &[("trace", [0.0, 0.0, 10.0, 1.0])],
    g_limits: [[2.8e-10, 0.0], [2.1e-6, 0.0], [7.2e-6, 0.0]],
    c_limits: [[3.7e-17, 0.0], [3.2e-17, 0.0], [2.0e-17, 0.0]],
};
const PAIR_WIRES: &[(&str, [f64; 4])] = &[
    ("left", [0.0, 0.0, 10.0, 1.0]),
    ("right", [0.0, 2.0, 10.0, 3.0]),
];
const PAIR: Spec = Spec {
    name: "pair",
    open: false,
    sigma: 10.0,
    wires: PAIR_WIRES,
    g_limits: [[2.3e-11, 1.2e-11], [1.6e-7, 6.8e-8], [5.1e-7, 8.5e-8]],
    c_limits: [[4.1e-17, 1.1e-17], [3.7e-17, 1.4e-17], [2.9e-17, 1.6e-17]],
};
const PAIR_OPEN: Spec = Spec {
    name: "pair-open",
    open: true,
    sigma: 10.0,
    wires: PAIR_WIRES,
    g_limits: [[2.0e-10, 1.9e-10], [1.4e-7, 3.9e-8], [3.1e-7, 1.2e-7]],
    c_limits: [[4.1e-17, 1.2e-17], [2.9e-17, 2.2e-17], [2.4e-17, 2.0e-17]],
};

impl Spec {
    fn knee_hz(&self) -> f64 {
        let series = SILICON + OXIDE * SILICON_UM / (WIRE_Z[0] - SILICON_UM);
        self.sigma / (2.0 * PI * EPSILON_0 * series)
    }

    fn panel_limit(&self, part: Part, k: usize, i: usize, j: usize) -> f64 {
        let limits = match part {
            Part::Conductance => self.g_limits[k],
            Part::Capacitance => self.c_limits[k],
        };
        limits[usize::from(i != j)]
    }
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
    backside: String,
    sigma_s_m: f64,
    wires: BTreeMap<String, [f64; 6]>,
    knee_hz: f64,
    runs: Vec<Run>,
}

#[derive(Deserialize)]
struct Run {
    #[serde(rename = "box")]
    box_: String,
    walls: String,
    mesh: String,
    terminals: Vec<String>,
    n_dof: usize,
    admittance: Vec<Sweep>,
}

#[derive(Deserialize)]
struct Sweep {
    frequency_hz: f64,
    g_siemens: Vec<Vec<f64>>,
    c_farad: Vec<Vec<f64>>,
}

fn fixture() -> Fixture {
    serde_json::from_str(include_str!("fixtures/geode-admittance.json")).unwrap()
}

impl Fixture {
    fn case(&self, spec: &Spec) -> &Case {
        self.cases
            .iter()
            .find(|case| case.name == spec.name)
            .unwrap()
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Part {
    Conductance,
    Capacitance,
}

impl Part {
    const BOTH: [Self; 2] = [Self::Conductance, Self::Capacitance];

    fn symbol(self) -> &'static str {
        match self {
            Self::Conductance => "G",
            Self::Capacitance => "C",
        }
    }

    fn of(self, point: &Sweep) -> &Vec<Vec<f64>> {
        match self {
            Self::Conductance => &point.g_siemens,
            Self::Capacitance => &point.c_farad,
        }
    }

    fn solved(self, y: &Admittance) -> &Vec<Vec<f64>> {
        match self {
            Self::Conductance => &y.conductance,
            Self::Capacitance => &y.capacitance,
        }
    }
}

impl Case {
    fn run(&self, box_: &str, walls: &str, mesh: &str) -> &Run {
        self.runs
            .iter()
            .find(|run| run.box_ == box_ && run.walls == walls && run.mesh == mesh)
            .unwrap_or_else(|| panic!("no run {box_} {walls} {mesh} of {}", self.name))
    }
}

/// The value and the mesh error of a series of three meshes, coarse to
/// fine, whose sizes halve at each step. A series that converges at an
/// observed order of at least [`MIN_ORDER`] is taken back from its fine
/// value along the last change, which is the error. Any other series is
/// still pre-asymptotic on its coarse mesh: its fine value is taken as it
/// is, and the error is the larger of its two changes.
///
/// Returns the value, the mesh error and whether the series was taken back.
fn extrapolated(series: [f64; 3]) -> (f64, f64, bool) {
    let (first, last) = (series[0] - series[1], series[1] - series[2]);
    if last == 0.0 {
        return (series[2], 0.0, true);
    }
    let ratio = first / last;
    if ratio.log2() >= MIN_ORDER {
        (series[2] - last / (ratio - 1.0), last.abs(), true)
    } else {
        (series[2], first.abs().max(last.abs()), false)
    }
}

#[derive(Clone, Copy)]
struct Entry {
    value: f64,
    mesh_error: f64,
    box_error: f64,
    /// Whether every mesh series behind the value converged regularly.
    regular: bool,
}

impl Entry {
    fn error(self) -> f64 {
        self.mesh_error + self.box_error
    }
}

/// The reference of entry `(i, j)` of one matrix at frequency `k`, from the
/// committed series of the case.
fn reference(case: &Case, part: Part, k: usize, i: usize, j: usize) -> Entry {
    let at = |box_: &str, walls: &str, mesh: &str| {
        part.of(&case.run(box_, walls, mesh).admittance[k])[i][j]
    };
    let series = |box_: &str, walls: &str| {
        extrapolated(["coarse", "medium", "fine"].map(|mesh| at(box_, walls, mesh)))
    };
    if case.backside == "open" {
        let (value, mesh_error, regular) = series("r20mm", "grounded");
        let step = at("r200mm", "grounded", "medium") - at("r20mm", "grounded", "medium");
        // The boxes have closed on the open problem: the last decade moves
        // the value by less than the mesh is uncertain by.
        assert!(
            step.abs() <= mesh_error,
            "{} {} [{i}][{j}] at frequency {k}: box step {step:e} beyond mesh error {mesh_error:e}",
            case.name,
            part.symbol()
        );
        return Entry {
            value: value + step,
            mesh_error,
            box_error: step.abs(),
            regular,
        };
    }
    let (grounded, grounded_change, grounded_regular) = series("far", "grounded");
    let (natural, natural_change, natural_regular) = series("far", "natural");
    let bracket = 0.5 * (at("far", "grounded", "fine") - at("far", "natural", "fine")).abs();
    let near = ["grounded", "natural"]
        .iter()
        .map(|walls| (at("far", walls, "medium") - at("near", walls, "medium")).abs())
        .fold(0.0, f64::max);
    Entry {
        value: 0.5 * (grounded + natural),
        mesh_error: grounded_change.max(natural_change),
        box_error: bracket.max(near),
        regular: grounded_regular && natural_regular,
    }
}

fn stackup(spec: &Spec) -> Stackup {
    let mut text = format!(
        "vias = []\n[[dielectrics]]\nz_bottom_um = 0\nthickness_um = {SILICON_UM}\nepsilon_r = \
         {SILICON}\nconductivity_s_per_m = {:?}\n\n[[dielectrics]]\nz_bottom_um = \
         {SILICON_UM}\nthickness_um = 2\nepsilon_r = {OXIDE}\n\n",
        spec.sigma
    );
    for (index, (name, _)) in spec.wires.iter().enumerate() {
        let _ = write!(
            text,
            "[[conductors]]\nname = \"{name}\"\ngds_layer = {}\ngds_datatype = 20\nz_bottom_um \
             = {}\nthickness_um = {}\nsheet_resistance_ohm_per_sq = 0.1\netch_bias_um = 0.0\n\n",
            68 + index,
            WIRE_Z[0],
            WIRE_Z[1] - WIRE_Z[0]
        );
    }
    Stackup::from_toml(&text).unwrap()
}

/// The medium of a case: the oxide reaches to infinity above the wires.
fn medium(spec: &Spec, stackup: &Stackup) -> StratifiedMedium {
    let backside = if spec.open {
        Backside::Open { epsilon_r: AIR }
    } else {
        Backside::Ground
    };
    StratifiedMedium::new(stackup, OXIDE, backside).unwrap()
}

/// The panels of a case with the cells next to every conductor edge halved
/// `grading` times.
fn panels(spec: &Spec, stackup: &Stackup, grading: u32) -> PanelMesh {
    let dbu = |um: f64| (um / DBU_UM).round() as i64;
    let shapes = spec
        .wires
        .iter()
        .map(|&(name, [x0, y0, x1, y1])| Shape {
            layer: name.to_owned(),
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
    let geometry = Geometry {
        stackup,
        dbu_um: DBU_UM,
        surface: SurfaceConvention::FiniteThickness,
        floating: Default::default(),
        shapes,
    };
    let control = MeshControl {
        max_edge_um: 2.0,
        edge_grading: grading,
    };
    mesh(&geometry, &control).unwrap()
}

/// Whether the symmetric part of `matrix` is positive definite.
fn positive_definite(matrix: &[Vec<f64>]) -> bool {
    let n = matrix.len();
    let mut lower = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let dot: f64 = (0..j).map(|k| lower[i][k] * lower[j][k]).sum();
            let entry = 0.5 * (matrix[i][j] + matrix[j][i]) - dot;
            if i == j {
                if entry.is_nan() || entry <= 0.0 {
                    return false;
                }
                lower[i][i] = entry.sqrt();
            } else {
                lower[i][j] = entry / lower[j][j];
            }
        }
    }
    true
}

/// Solves one mesh of a case, with reciprocity and passivity held.
fn solved(panels: &PanelMesh, medium: &StratifiedMedium, frequency_hz: f64) -> Admittance {
    let control = SolveControl {
        integral_tolerance: INTEGRAL_TOLERANCE,
        ..SolveControl::default()
    };
    let y = solve_admittance(panels, medium, frequency_hz, &control)
        .unwrap_or_else(|error| panic!("expected a solve, got {error}"));
    assert_eq!(y.conductors, panels.conductors);
    admittance_checks::check_reciprocity(&y, "pex");
    assert!(positive_definite(&y.conductance), "G of {y:?}");
    assert!(positive_definite(&y.capacitance), "C of {y:?}");
    y
}

fn panel_error(coarse: f64, fine: f64) -> f64 {
    PANEL_SAFETY * (fine - coarse).abs()
}

/// One entry of a comparison.
struct Comparison {
    label: String,
    reference: Entry,
    pex: f64,
    panel_error: f64,
    panel_limit: f64,
}

impl Comparison {
    fn bound(&self) -> f64 {
        self.panel_error + self.reference.error()
    }

    fn within_reference_bound(&self) -> bool {
        (self.pex - self.reference.value).abs() <= self.bound()
    }

    fn holds(&self) -> bool {
        self.panel_error <= self.panel_limit && self.within_reference_bound()
    }
}

/// Every entry of `G` and `C_eff` of a `pex` solve against the reference at
/// frequency `k`.
fn compare(
    spec: &Spec,
    case: &Case,
    k: usize,
    y: &Admittance,
    before: &Admittance,
) -> Vec<Comparison> {
    let mut comparisons = Vec::new();
    for part in Part::BOTH {
        for i in 0..y.conductors.len() {
            for j in 0..y.conductors.len() {
                let pex = part.solved(y)[i][j];
                comparisons.push(Comparison {
                    label: format!(
                        "{} {}[{i}][{j}] at {} f_p",
                        case.name,
                        part.symbol(),
                        FACTORS[k]
                    ),
                    reference: reference(case, part, k, i, j),
                    pex,
                    panel_error: panel_error(part.solved(before)[i][j], pex),
                    panel_limit: spec.panel_limit(part, k, i, j),
                });
            }
        }
    }
    comparisons
}

/// The fixture draws the cases of this file and its matrices are
/// reciprocal and passive.
fn check_fixture(case: &Case, spec: &Spec) {
    assert_eq!(case.backside, if spec.open { "open" } else { "ground" });
    assert_eq!(case.sigma_s_m, spec.sigma);
    assert!((case.knee_hz / spec.knee_hz() - 1.0).abs() < 1e-9);
    assert_eq!(case.wires.len(), spec.wires.len());
    for (name, [x0, y0, x1, y1]) in spec.wires {
        assert_eq!(
            case.wires[*name],
            [*x0, *y0, *x1, *y1, WIRE_Z[0], WIRE_Z[1]]
        );
    }
    let names: Vec<&str> = spec.wires.iter().map(|w| w.0).collect();
    for run in &case.runs {
        assert_eq!(run.terminals, names);
        assert!(run.n_dof > 0);
        assert_eq!(run.admittance.len(), FACTORS.len());
        for (point, factor) in run.admittance.iter().zip(FACTORS) {
            assert!((point.frequency_hz / (factor * spec.knee_hz()) - 1.0).abs() < 1e-9);
            for part in Part::BOTH {
                let m = part.of(point);
                assert!(positive_definite(m), "{} {m:?}", part.symbol());
                for i in 0..m.len() {
                    for j in 0..i {
                        assert!((m[i][j] - m[j][i]).abs() <= 1e-9 * (m[i][i] * m[j][j]).sqrt());
                    }
                }
            }
        }
    }
}

/// The current ngspice's AC analysis gives into each port of the subcircuit
/// `text` with port `driven` at 1 V and the others at zero.
fn ngspice_column(text: &str, y: &Admittance, driven: usize) -> Vec<[f64; 2]> {
    let n = y.conductors.len();
    let raw = ngspice_raw(|raw| {
        let nodes: Vec<String> = (0..n).map(|s| format!("drive{s}")).collect();
        let vectors: Vec<String> = (0..n).map(|s| format!("i(vdrive{s})")).collect();
        let mut deck = text.to_string();
        writeln!(deck, "x1 {} net", nodes.join(" ")).unwrap();
        for (s, node) in nodes.iter().enumerate() {
            let level = u8::from(s == driven);
            writeln!(deck, "vdrive{s} {node} 0 DC 0 AC {level} 0").unwrap();
        }
        let f = y.frequency_hz;
        write!(
            deck,
            ".ac lin 2 {f} {f}\n.control\nset filetype=ascii\nrun\nwrite {} {}\n.endc\n.end\n",
            raw.display(),
            vectors.join(" ")
        )
        .unwrap();
        deck
    });
    let Raw { names, points } = parse_raw(&raw);
    assert_eq!(names.len(), n + 1, "{raw}");
    (0..n)
        .map(|p| [-points[0][1 + p][0], -points[0][1 + p][1]])
        .collect()
}

/// At the knee, a matrix that is a passive branch network is played back in
/// ngspice; a matrix that is not is refused by the writer.
fn check_spice(spec: &Spec, y: &Admittance) {
    if spec.wires.len() > 1 {
        // The coupled pair has a positive mutual conductance, which no
        // passive branch between the two ports carries.
        assert!(y.conductance[0][1] > 0.0);
        assert!(matches!(
            write_rc_subckt(y, "net"),
            Err(SpiceError::NegativeBranch {
                field: "conductance",
                first: 0,
                second: Some(1),
                ..
            })
        ));
        return;
    }
    let text = write_rc_subckt(y, "net").unwrap();
    if !ngspice_on_path() {
        eprintln!("skipped: ngspice is not on PATH");
        return;
    }
    let column = ngspice_column(&text, y, 0);
    let expected = y.admittance(0, 0);
    let difference = (column[0][0] - expected[0]).hypot(column[0][1] - expected[1]);
    assert!(
        difference <= NGSPICE_RTOL * expected[0].hypot(expected[1]),
        "ngspice draws {column:?} A against {expected:?} A"
    );
}

/// Holds one case at every frequency, then its two negative controls at the
/// knee: a substrate conductivity and a frequency each three times too high.
fn holds(spec: &Spec) {
    let fixture = fixture();
    let case = fixture.case(spec);
    check_fixture(case, spec);
    let stack = stackup(spec);
    let medium_ = medium(spec, &stack);
    let meshes = [1, 2].map(|g| panels(spec, &stack, g));
    let mut table = String::new();
    let mut failures = Vec::new();
    for (k, factor) in FACTORS.into_iter().enumerate() {
        let frequency_hz = factor * spec.knee_hz();
        let runs: Vec<Admittance> = meshes
            .iter()
            .map(|p| solved(p, &medium_, frequency_hz))
            .collect();
        for c in compare(spec, case, k, &runs[1], &runs[0]) {
            let _ = writeln!(
                table,
                "{}: ref {:.5e} (mesh {:.2e}, box {:.2e}) pex {:.5e} (panels {:.2e}, limit {:.2e}) \
                 difference {:.2e}, {:.2} of the bound{}",
                c.label,
                c.reference.value,
                c.reference.mesh_error,
                c.reference.box_error,
                c.pex,
                c.panel_error,
                c.panel_limit,
                (c.pex - c.reference.value).abs(),
                (c.pex - c.reference.value).abs() / c.bound(),
                if c.reference.regular {
                    ""
                } else {
                    ", not extrapolated"
                }
            );
            if !c.holds() {
                failures.push(c.label);
            }
        }
        if factor == 1.0 {
            check_spice(spec, &runs[1]);
        }
    }
    eprint!("{table}");
    assert!(
        failures.is_empty(),
        "outside the panel limit or reference bound: {failures:?}"
    );

    // The wrong inputs must fail the reference bound itself, even if they
    // also change the panel error beyond the limit for the nominal case.
    let knee = spec.knee_hz();
    let wrong_sigma = Spec {
        sigma: 3.0 * spec.sigma,
        ..*spec
    };
    let wrong_stack = stackup(&wrong_sigma);
    for (what, stack, frequency_hz) in [
        ("conductivity", &wrong_stack, knee),
        ("frequency", &stack, 3.0 * knee),
    ] {
        let wrong_medium = medium(spec, stack);
        let before = solved(&meshes[0], &wrong_medium, frequency_hz);
        let after = solved(&meshes[1], &wrong_medium, frequency_hz);
        let refused: Vec<String> = compare(spec, case, 1, &after, &before)
            .into_iter()
            .filter(|c| !c.within_reference_bound())
            .map(|c| c.label)
            .collect();
        eprintln!("{} with a wrong {what}: refuses {refused:?}", spec.name);
        assert!(
            refused.iter().any(|label| label.contains(" G[0][0]")),
            "a wrong {what} passes G[0][0]"
        );
    }
}

#[test]
fn a_trace_over_a_grounded_backside_meets_the_reference() {
    holds(&TRACE);
}

#[test]
fn a_coupled_pair_over_a_grounded_backside_meets_the_reference() {
    holds(&PAIR);
}

#[test]
fn a_coupled_pair_over_an_open_backside_meets_the_reference() {
    holds(&PAIR_OPEN);
}

#[test]
fn a_fine_mesh_error_cannot_widen_its_own_bound() {
    let fixture = fixture();
    let stack = stackup(&TRACE);
    let medium = medium(&TRACE, &stack);
    let [coarse, mut fine] =
        [1, 2].map(|g| solved(&panels(&TRACE, &stack, g), &medium, TRACE.knee_hz()));
    // A tenfold error on the fine mesh alone inflates the panel error to
    // nearly twice the wrong value, enough to pass the reference bound.
    fine.capacitance[0][0] *= 10.0;
    let rows = compare(&TRACE, fixture.case(&TRACE), 1, &fine, &coarse);
    assert!(rows.iter().all(Comparison::within_reference_bound));
    assert!(rows.iter().any(|row| !row.holds()));
}

/// The panel error rests on the series converging at an order above 0.585:
/// a third grading, whose last change is at most two thirds of the one
/// before it in every entry. This also puts the last change within the
/// panel error of the second grading.
#[test]
#[ignore = "minutes per case: cargo test --release --test geode_admittance -- --ignored"]
fn the_panel_series_converges() {
    for spec in [TRACE, PAIR, PAIR_OPEN] {
        let stack = stackup(&spec);
        let medium_ = medium(&spec, &stack);
        let meshes = [1, 2, 3].map(|g| panels(&spec, &stack, g));
        for (k, factor) in FACTORS.into_iter().enumerate() {
            let runs = meshes
                .each_ref()
                .map(|p| solved(p, &medium_, factor * spec.knee_hz()));
            for part in Part::BOTH {
                for i in 0..spec.wires.len() {
                    for j in 0..spec.wires.len() {
                        let [a, b, c] = runs.each_ref().map(|y| part.solved(y)[i][j]);
                        eprintln!(
                            "{} {}[{i}][{j}] at {factor} f_p: {a:.6e}, {b:.6e}, {c:.6e}",
                            spec.name,
                            part.symbol()
                        );
                        let error = panel_error(a, b);
                        let limit = spec.panel_limit(part, k, i, j);
                        assert!(
                            error <= limit,
                            "{} {}[{i}][{j}] at {factor} f_p: panel error {error:e} exceeds {limit:e}",
                            spec.name,
                            part.symbol()
                        );
                        assert!((c - b).abs() * 1.5 <= (b - a).abs());
                    }
                }
            }
        }
    }
}

#[test]
fn the_fixture_names_its_oracle() {
    let oracle = fixture().oracle;
    assert_eq!(oracle.program, "geode");
    assert_eq!(oracle.version, "0.10.0");
    assert_eq!(oracle.git_sha, "2241f4cb7492");
    assert!(oracle.commit.starts_with(&oracle.git_sha));
    assert!(!oracle.mesher_version.is_empty());
}
