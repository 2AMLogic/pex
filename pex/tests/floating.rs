//! Acceptance tests for floating conductors: metal that no net holds,
//! dummy fill, which the capacitance solve eliminates instead of holding at
//! a potential, from the solve to the files of the pipeline.
//!
//! Every length is a micrometre, drawn in a database unit of 1 nm, and
//! every capacitance a farad. The solves are checked against known
//! answers, against the matrix with every conductor held, of which the
//! result is the Schur complement, against a published value, and against
//! each other: dense against windowed, and the network of the files
//! against the matrix. A layout without floating shapes gives the bytes
//! it gave before, held to the files the `pex` command wrote then,
//! `pex/tests/fixtures/golden/`.
//!
//! `cargo test --test floating -- --nocapture` prints the figures the
//! tolerances below are stated against.

use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::process::Command;

#[path = "common/admittance.rs"]
mod admittance_checks;
#[path = "common/network.rs"]
mod network;

use pex::capacitance::{
    mesh, solve, solve_admittance, solve_stratified, solve_windowed, solve_windowed_stratified,
    Backside, Boundary, Geometry, Maxwell, Medium, MeshControl, Panel, PanelMesh, Shape,
    SolveControl, SolveError, StratifiedMedium, Surface, SurfaceConvention, WindowControl,
    WindowError, Windowed, EPSILON_0,
};
use pex::layout::{Direction, Layout, Pin, PinKind};
use pex::pipeline::{Code, Dielectric, Options, Solve, Warning};
use pex::rc::{extract, extract_windowed, extract_windowed_stratified, Net};
use pex::resistance::{Conductor, MeshControl as SheetControl, Point, Solver, Terminal};
use pex::stackup::{DielectricLayer, Stackup};
use pex::verify;

const DBU_UM: f64 = 0.001;

const STACKUP: &str = r#"
vias = []

[[dielectrics]]
z_bottom_um = 0.0
thickness_um = 0.5
epsilon_r = 3.9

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
"#;

/// Reciprocity of a matrix, against the geometric mean of the two
/// diagonal entries, and the charge a floating conductor is left with,
/// against the largest diagonal entry: the rounding of the substitutions.
const RECIPROCITY_RTOL: f64 = 1e-12;

/// The Schur complement of the matrix with every conductor held, against
/// the largest diagonal entry: the two solves differ in their order of
/// substitution and in the small factorisation that combines them.
const SCHUR_RTOL: f64 = 1e-10;

/// A dense solve and a windowed one whose every window holds the whole
/// mesh, relative to the geometric mean of each pair of diagonal entries.
const WINDOWED_RTOL: f64 = 1e-9;

/// The capacitance of two plates with and without a floating sheet in
/// their mid-plane, relative: the rounding of the two solves.
const SYMMETRY_RTOL: f64 = 1e-10;

/// Three thin layers for the plate tests, `LOW`, `MID` and `HIGH`, their
/// mid-planes at 0.55, 0.65 and 0.80 µm: 0.1 and 0.15 µm apart.
const PLATES_STACKUP: &str = "dielectrics = []\nvias = []\n\n\
     [[conductors]]\nname = \"LOW\"\ngds_layer = 1\ngds_datatype = 0\nz_bottom_um = 0.5\n\
     thickness_um = 0.1\nsheet_resistance_ohm_per_sq = 0.1\netch_bias_um = 0.0\n\n\
     [[conductors]]\nname = \"MID\"\ngds_layer = 2\ngds_datatype = 0\nz_bottom_um = 0.61\n\
     thickness_um = 0.08\nsheet_resistance_ohm_per_sq = 0.1\netch_bias_um = 0.0\n\n\
     [[conductors]]\nname = \"HIGH\"\ngds_layer = 3\ngds_datatype = 0\nz_bottom_um = 0.7\n\
     thickness_um = 0.2\nsheet_resistance_ohm_per_sq = 0.1\netch_bias_um = 0.0\n";

/// The stackup of the plate tests.
fn plates_stackup() -> Stackup {
    Stackup::from_toml(PLATES_STACKUP).unwrap()
}

/// The test stackup, shared by every geometry that needs one.
static STACKUP_ONCE: std::sync::OnceLock<Stackup> = std::sync::OnceLock::new();

fn stackup() -> &'static Stackup {
    STACKUP_ONCE.get_or_init(|| Stackup::from_toml(STACKUP).unwrap())
}

fn dbu(um: f64) -> i64 {
    (um / DBU_UM).round() as i64
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point> {
    [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        .iter()
        .map(|&(x, y)| Point::new(dbu(x), dbu(y)))
        .collect()
}

fn shape(layer: &str, conductor: &str, outline: Vec<Point>) -> Shape {
    Shape {
        layer: layer.to_owned(),
        conductor: conductor.to_owned(),
        outline,
        holes: Vec::new(),
    }
}

fn geometry<'a>(
    stackup: &'a Stackup,
    surface: SurfaceConvention,
    shapes: Vec<Shape>,
    floating: &[&str],
) -> Geometry<'a> {
    Geometry {
        stackup,
        dbu_um: DBU_UM,
        surface,
        shapes,
        floating: floating.iter().map(|&id| id.to_owned()).collect(),
    }
}

fn cells(max_edge_um: f64, grading: u32) -> MeshControl {
    MeshControl {
        max_edge_um,
        edge_grading: grading,
    }
}

fn control() -> SolveControl {
    SolveControl::default()
}

fn ground() -> Medium {
    Medium {
        epsilon_r: 3.9,
        boundary: Boundary::GroundPlane { z_um: 0.0 },
    }
}

fn open() -> Medium {
    Medium {
        epsilon_r: 3.9,
        boundary: Boundary::Open,
    }
}

fn cut(geometry: &Geometry<'_>, control: &MeshControl) -> PanelMesh {
    mesh(geometry, control).unwrap_or_else(|error| panic!("expected a mesh, got {error}"))
}

fn solved(panels: &PanelMesh, medium: &Medium) -> Maxwell {
    solve(panels, medium, &control())
        .unwrap_or_else(|error| panic!("expected a solve, got {error}"))
}

/// Two facing square sheets of `side_um`, `gap_nm` apart, the upper one
/// floating: one panel each.
fn facing_panels(side_um: f64, gap_nm: f64) -> PanelMesh {
    let (s, gap) = (side_um * 1e-6, gap_nm * 1e-9);
    let panel = |conductor, z| Panel {
        conductor,
        surface: Surface::Midplane,
        vertices: vec![[0.0, 0.0, z], [s, 0.0, z], [s, s, z], [0.0, s, z]],
        area: s * s,
        normal: [0.0, 0.0, 1.0],
        centroid: [s / 2.0, s / 2.0, z],
    };
    PanelMesh {
        conductors: vec!["held".to_owned(), "fill".to_owned()],
        panels: vec![panel(0, 0.0), panel(1, gap)],
        floating: BTreeSet::from([1]),
    }
}

/// Eliminating a floating sheet close over a held one subtracts two
/// nearly equal charges. A solve that succeeds holds the panel within the
/// tolerance of its volt all the same, and one that cannot says so.
#[test]
fn the_elimination_meets_the_potential_tolerance_or_says_it_does_not() {
    let medium = open();
    let whole = WindowControl {
        halo_um: f64::INFINITY,
        section_um: f64::INFINITY,
        threads: 1,
    };
    for (side_um, gap_nm, tolerance) in [
        (400.0, 500.0, 1e-14),
        (36_000.0, 1.0, SolveControl::default().potential_tolerance),
    ] {
        let panels = facing_panels(side_um, gap_nm);
        let control = SolveControl {
            potential_tolerance: tolerance,
            ..SolveControl::default()
        };
        // The floating sheet takes no charge on its one panel, so the
        // held one makes its whole potential itself: its volts are its
        // charge over that of the sheet alone at one volt.
        let alone = PanelMesh {
            conductors: vec!["held".to_owned()],
            panels: panels.panels[..1].to_vec(),
            floating: BTreeSet::new(),
        };
        let unit = solve(&alone, &medium, &control).unwrap().matrix[0][0];
        let meets = |charge: f64| {
            let error = (charge / unit - 1.0).abs();
            assert!(
                error <= tolerance,
                "side {side_um} µm, gap {gap_nm} nm: {error:e} V off"
            );
        };
        match solve(&panels, &medium, &control) {
            Ok(maxwell) => meets(maxwell.matrix[0][0]),
            Err(error) => assert!(matches!(error, SolveError::NotConverged { .. }), "{error}"),
        }
        match solve_windowed(&panels, &medium, &whole, &control) {
            Ok(windowed) => meets(windowed.matrix[0][0]),
            Err(error) => assert!(
                matches!(
                    error,
                    WindowError::Solve {
                        error: SolveError::NotConverged { .. },
                        ..
                    }
                ),
                "{error}"
            ),
        }
    }
}

/// Three floating sheets stacked 2 nm apart over a wide held one: each is
/// one panel, so each takes no charge and the held sheet's capacitance is
/// that of the sheet alone. The potentials can be met with charge left on
/// the floating sheets, which a solve that succeeds must not do.
#[test]
fn the_elimination_leaves_no_charge_or_says_it_cannot() {
    let medium = open();
    let control = SolveControl::default();
    let tolerance = control.potential_tolerance;
    let s = 36_000.0 * 1e-6;
    let panels = PanelMesh {
        conductors: ["held", "f1", "f2", "f3"].map(str::to_owned).to_vec(),
        panels: (0..4)
            .map(|i| {
                let z = (i as f64 * 2.0) * 1e-9;
                Panel {
                    conductor: i,
                    surface: Surface::Midplane,
                    vertices: vec![[0.0, 0.0, z], [s, 0.0, z], [s, s, z], [0.0, s, z]],
                    area: s * s,
                    normal: [0.0, 0.0, 1.0],
                    centroid: [s / 2.0, s / 2.0, z],
                }
            })
            .collect(),
        floating: BTreeSet::from([1, 2, 3]),
    };
    let alone = PanelMesh {
        conductors: vec!["held".to_owned()],
        panels: panels.panels[..1].to_vec(),
        floating: BTreeSet::new(),
    };
    let unit = solve(&alone, &medium, &control).unwrap().matrix[0][0];
    let meets = |capacitance: f64| {
        let error = (capacitance / unit - 1.0).abs();
        assert!(error <= 4.0 * tolerance, "{capacitance:e} F, {error:e} off");
    };
    match solve(&panels, &medium, &control) {
        Ok(maxwell) => {
            meets(maxwell.matrix[0][0]);
            for &charge in &maxwell.charges[0][1..] {
                assert!(charge.abs() <= tolerance * unit, "{charge:e} C left");
            }
        }
        Err(error) => assert!(matches!(error, SolveError::NotConverged { .. }), "{error}"),
    }
    let whole = WindowControl {
        halo_um: f64::INFINITY,
        section_um: f64::INFINITY,
        threads: 1,
    };
    match solve_windowed(&panels, &medium, &whole, &control) {
        Ok(windowed) => meets(windowed.matrix[0][0]),
        Err(error) => assert!(
            matches!(
                error,
                WindowError::Solve {
                    error: SolveError::NotConverged { .. },
                    ..
                }
            ),
            "{error}"
        ),
    }
}

/// The same mesh with no conductor floating: every conductor held.
fn held(panels: &PanelMesh) -> PanelMesh {
    PanelMesh {
        conductors: panels.conductors.clone(),
        panels: panels.panels.clone(),
        floating: BTreeSet::new(),
    }
}

fn largest(matrix: &[Vec<f64>]) -> f64 {
    (0..matrix.len()).map(|i| matrix[i][i]).fold(0.0, f64::max)
}

/// Whether the symmetric part of `matrix` is positive definite.
fn positive_definite(matrix: &[Vec<f64>]) -> bool {
    let n = matrix.len();
    let mut lower = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let dot: f64 = (0..j).map(|k| lower[i][k] * lower[j][k]).sum();
            let entry = 0.5 * (matrix[i][j] + matrix[j][i]) - dot;
            if i == j {
                if entry.is_nan() || entry <= 1e-12 * matrix[i][i] {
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

/// The invariants of a solve of `panels`: the conductors that do not
/// float are its rows, in order; the matrix is reciprocal, positive
/// definite and that of a passive network; the charges sum to its
/// entries over the held conductors and to zero over each floating one.
fn check(panels: &PanelMesh, maxwell: &Maxwell, what: &str) {
    let rows = panels.rows();
    let conductors: Vec<&str> = rows
        .iter()
        .zip(&panels.conductors)
        .filter(|(row, _)| row.is_some())
        .map(|(_, id)| id.as_str())
        .collect();
    assert_eq!(maxwell.conductors, conductors, "{what}");
    let c = &maxwell.matrix;
    let n = conductors.len();
    assert_eq!(c.len(), n, "{what}");
    assert_eq!(maxwell.charges.len(), n, "{what}");
    let largest = largest(c);
    for i in 0..n {
        assert_eq!(c[i].len(), n, "{what}");
        for j in 0..i {
            assert!(
                (c[i][j] - c[j][i]).abs() <= RECIPROCITY_RTOL * (c[i][i] * c[j][j]).sqrt(),
                "{what}: C[{i}][{j}] = {:e} against C[{j}][{i}] = {:e}",
                c[i][j],
                c[j][i]
            );
        }
    }
    assert!(positive_definite(c), "{what}: not positive definite");
    verify::capacitance(c, RECIPROCITY_RTOL * largest)
        .unwrap_or_else(|error| panic!("{what}: {error}"));
    for (excited, charges) in maxwell.charges.iter().enumerate() {
        assert_eq!(charges.len(), panels.panels.len(), "{what}");
        let mut sums = vec![0.0; panels.conductors.len()];
        for (panel, charge) in panels.panels.iter().zip(charges) {
            assert!(charge.is_finite(), "{what}");
            sums[panel.conductor] += charge;
        }
        for (conductor, sum) in sums.iter().enumerate() {
            match rows[conductor] {
                Some(row) => assert!(
                    (sum - c[row][excited]).abs() <= 1e-14 * largest,
                    "{what}: the charges of conductor {conductor} sum to {sum:e}, not {:e}",
                    c[row][excited]
                ),
                None => assert!(
                    sum.abs() <= 1e-12 * largest,
                    "{what}: floating conductor {conductor} keeps a charge of {sum:e}"
                ),
            }
        }
    }
}

/// `C_gg − C_gf C_ff⁻¹ C_fg` of `c`, the conductors of `floating` taken
/// as `f` and the rest, in their order, as `g`. `c` is inverted by
/// Gaussian elimination on its symmetric part, the oracle's own code.
fn schur(c: &[Vec<f64>], floating: &[usize]) -> Vec<Vec<f64>> {
    let n = c.len();
    let held: Vec<usize> = (0..n).filter(|i| !floating.contains(i)).collect();
    let (g, f) = (held.len(), floating.len());
    let entry =
        |a: &[usize], i: usize, b: &[usize], j: usize| 0.5 * (c[a[i]][b[j]] + c[b[j]][a[i]]);
    // Invert C_ff: a column at a time, by the dense solver of the
    // network tests, an elimination with partial pivoting.
    let mut inverse = vec![vec![0.0; f]; f];
    for (k, column) in inverse.iter_mut().enumerate() {
        let m: Vec<Vec<f64>> = (0..f)
            .map(|i| (0..f).map(|j| entry(floating, i, floating, j)).collect())
            .collect();
        let rhs: Vec<f64> = (0..f).map(|i| f64::from(i == k)).collect();
        *column = network::solve_dense(&m, &rhs);
    }
    (0..g)
        .map(|i| {
            (0..g)
                .map(|j| {
                    let correction: f64 = (0..f)
                        .map(|a| {
                            (0..f)
                                .map(|b| {
                                    entry(&held, i, floating, a)
                                        * inverse[a][b]
                                        * entry(floating, b, &held, j)
                                })
                                .sum::<f64>()
                        })
                        .sum();
                    entry(&held, i, &held, j) - correction
                })
                .collect()
        })
        .collect()
}

/// The largest `|a[i][j] − b[i][j]|` over two matrices, over `scale`.
fn difference(a: &[Vec<f64>], b: &[Vec<f64>], scale: f64) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .flat_map(|(x, y)| x.iter().zip(y))
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max)
        / scale
}

/// A mesh with `floating` set to float solved in `medium`, its result held
/// to the Schur complement of the matrix with every conductor held and to
/// the invariants. Returns the reduced matrix.
fn against_schur(panels: &PanelMesh, medium: &Medium, what: &str) -> Vec<Vec<f64>> {
    let floating: Vec<usize> = panels.floating.iter().copied().collect();
    let every = solved(&held(panels), medium);
    check(
        &held(panels),
        &every,
        &format!("{what}, every conductor held"),
    );
    let reduced = solved(panels, medium);
    check(panels, &reduced, what);
    let expected = schur(&every.matrix, &floating);
    let error = difference(&reduced.matrix, &expected, largest(&every.matrix));
    eprintln!("{what}: against C_gg − C_gf C_ff⁻¹ C_fg within {error:.3e} of max C_ii");
    assert!(error <= SCHUR_RTOL, "{what}: {error:e}");
    assert!(
        largest(&reduced.matrix) <= largest(&every.matrix),
        "{what}: a diagonal entry grew"
    );
    reduced.matrix
}

/// The error of a windowed solve against the dense one, the largest entry
/// over the geometric mean of the two diagonal entries.
fn windowed_error(windowed: &[Vec<f64>], dense: &[Vec<f64>]) -> f64 {
    windowed
        .iter()
        .zip(dense)
        .enumerate()
        .flat_map(|(i, (x, y))| {
            x.iter()
                .zip(y)
                .enumerate()
                .map(move |(j, (a, b))| (a - b).abs() / (dense[i][i] * dense[j][j]).sqrt())
        })
        .fold(0.0, f64::max)
}

#[test]
fn a_floating_plate_between_two_plates_gives_the_series_capacitance() {
    // Three thin 12 by 30 µm sheets in a dielectric of 3.9 open on every
    // side, the lower at 0.55 µm, the floating one at 0.65 and the upper
    // at 0.80: gaps of 0.1 and 0.15 µm, 0.25 µm apart in all. Cells of
    // 6 µm graded six times towards every edge, 238 panels a sheet.
    let stackup = plates_stackup();
    let outline = rect(0.0, 0.0, 12.0, 30.0);
    let geometry = geometry(
        &stackup,
        SurfaceConvention::ThinSheet,
        vec![
            shape("LOW", "low", outline.clone()),
            shape("MID", "fill", outline.clone()),
            shape("HIGH", "high", outline),
        ],
        &["fill"],
    );
    let panels = cut(&geometry, &cells(6.0, 6));
    assert_eq!(panels.panels.len(), 3 * 238);
    assert!(panels.is_floating(1) && !panels.is_floating(0));
    let medium = open();
    let reduced = against_schur(&panels, &medium, "a floating plate between two plates");
    // The capacitance between the outer plates, the two-port capacitance
    // of their matrix.
    let between = |c: &[Vec<f64>]| {
        (c[0][0] * c[1][1] - c[0][1] * c[1][0]) / (c[0][0] + c[1][1] + c[0][1] + c[1][0])
    };
    let series = between(&reduced) * 1e15;
    let area = EPSILON_0 * 3.9 * (12e-6 * 30e-6) / 0.25e-6 * 1e15;
    // With the plate held at zero the outer plates are shielded: the
    // capacitance between them is a fringing residue, a tenth of the
    // series value or less.
    // The coupling of the outer plates: the series capacitance with the
    // plate floating, the fringing residue alone with it held at zero.
    let coupling = |c: &[Vec<f64>]| -c[0][1] * 1e15;
    // The outer plates are the first and the last conductor with every
    // conductor held.
    let zero = solved(&held(&panels), &medium).matrix;
    let shielded = -zero[0][2] * 1e15;
    eprintln!(
        "outer plates: {series:.4} fF between them, coupling {:.4} fF with the plate floating \
         and {shielded:.4} fF with it at zero; the area term over 0.25 µm is {area:.4} fF",
        coupling(&reduced)
    );
    // Fringing adds to the area term, which the gaps of a tenth of the
    // width leave 6 % under: within 15 % of it. With the plate held at
    // zero the coupling is a tenth of the series value or less.
    assert!(
        (series / area - 1.0).abs() < 0.15,
        "{series:.4} against {area:.4} fF"
    );
    assert!(
        shielded < 0.1 * series,
        "{shielded:.4} against {series:.4} fF"
    );
}

#[test]
fn a_floating_plate_between_two_plates_meets_the_published_value() {
    // The `parallel-plates` case of `pex::benchmarks`: two thin 12 by
    // 30 µm plates 0.25 µm apart in a dielectric of 3.9, open on every
    // side, with a third thin plate half-way between them, floating. Under
    // equal and opposite potentials the two plates and their open medium
    // are antisymmetric about that mid-plane, so it is an equipotential and
    // a neutral sheet of no thickness laid in it carries no charge: the
    // capacitance is that of the two plates, fringing included, and the
    // published value of the case is the reference. Off the mid-plane the
    // sheet keeps the area term alone, the test above. The value: Palmer's
    // rectangular edge factor (H. E. Palmer, *The capacitance of a
    // parallel-plate capacitor by the Schwartz-Christoffel
    // transformation*, Trans. AIEE 56 (1937) 363,
    // doi:10.1109/T-AIEE.1937.5057547, as given by
    // doi:10.1186/s43067-020-00022-7, Eq. 2), 52.988 fF within its 1 %
    // band. The setup: the meshes and the medium of the test above, `MID`
    // moved from 0.65 to 0.675 µm and thinned to 0.02 µm to stay clear of
    // its neighbours, the default `SolveControl`.
    let cases = pex::benchmarks::suite().unwrap();
    let case = cases.iter().find(|c| c.id == "parallel-plates").unwrap();
    let (width_um, length_um, gap_um, epsilon_r) = match &case.inputs {
        pex::benchmarks::Inputs::Plates {
            width_um,
            length_um,
            gap_um,
            epsilon_r,
        } => (*width_um, *length_um, *gap_um, *epsilon_r),
        _ => panic!("the parallel-plates case holds plates"),
    };
    let finite = case
        .expected
        .iter()
        .find(|r| r.quantity == "finite_capacitance")
        .unwrap();
    let pex::benchmarks::Tolerance::Relative(band) = finite.tolerance else {
        panic!("the finite-plate band is relative");
    };
    let halfway = PLATES_STACKUP.replace(
        "z_bottom_um = 0.61\nthickness_um = 0.08",
        "z_bottom_um = 0.665\nthickness_um = 0.02",
    );
    assert_ne!(halfway, PLATES_STACKUP);
    let stackup = Stackup::from_toml(&halfway).unwrap();
    assert_eq!(gap_um, 0.25);
    let outline = rect(0.0, 0.0, width_um, length_um);
    let geometry = geometry(
        &stackup,
        SurfaceConvention::ThinSheet,
        vec![
            shape("LOW", "low", outline.clone()),
            shape("MID", "fill", outline.clone()),
            shape("HIGH", "high", outline),
        ],
        &["fill"],
    );
    let medium = Medium {
        epsilon_r,
        boundary: Boundary::Open,
    };
    let between = |c: &[Vec<f64>]| {
        (c[0][0] * c[1][1] - c[0][1] * c[1][0]) / (c[0][0] + c[1][1] + c[0][1] + c[1][0])
    };
    let mut series = Vec::new();
    for levels in [0, 2, 4, 6] {
        let panels = cut(&geometry, &cells(6.0, levels));
        let reduced = solved(&panels, &medium);
        check(&panels, &reduced, "the floating plate, published value");
        let value = between(&reduced.matrix) * 1e15;
        // The same mesh without the middle sheet: the two plates alone.
        let mut outer = geometry.clone();
        outer.shapes.retain(|shape| shape.conductor != "fill");
        outer.floating.clear();
        let alone = between(&solved(&cut(&outer, &cells(6.0, levels)), &medium).matrix) * 1e15;
        assert!(
            (value / alone - 1.0).abs() < SYMMETRY_RTOL,
            "{value} against {alone} fF alone"
        );
        series.push((panels.panels.len(), value));
    }
    let error = (series[3].1 / finite.value - 1.0).abs();
    eprintln!(
        "floating plate, fF: Palmer {}; 6 µm cells graded 0, 2, 4, 6 times (panels, fF) \
         {series:.4?}; the last {error:.3} from Palmer, band {band}",
        finite.value
    );
    assert!(series.windows(2).all(|pair| pair[1].1 > pair[0].1));
    assert!(error <= band, "{} against {} fF", series[3].1, finite.value);
    // Held at zero, the plate between screens the outer ones: their
    // coupling is a twenty-fifth of the published value or less, far
    // outside the band.
    let panels = cut(&geometry, &cells(6.0, 6));
    let zero = solved(&held(&panels), &medium).matrix;
    let shielded = -zero[0][2] * 1e15;
    eprintln!("plate held at zero: the outer plates couple by {shielded:.4} fF");
    assert!(
        shielded < 0.04 * finite.value,
        "{shielded:.4} against {} fF",
        finite.value
    );
}

#[test]
fn a_floating_strip_far_away_changes_nothing() {
    // A thin 10 by 1 µm wire 0.65 µm over a ground plane in a dielectric
    // of 3.9, in cells of 0.5 µm (20 panels), alone and with a 1 by 1 µm
    // strip `D` µm to its right: floating, and held at zero. In cells of
    // 0.25 µm the strip is four panels.
    let strip = |distance: f64| rect(10.0 + distance, 0.0, 11.0 + distance, 1.0);
    let wire = rect(0.0, 0.0, 10.0, 1.0);
    let alone = cut(
        &geometry(
            stackup(),
            SurfaceConvention::ThinSheet,
            vec![shape("M1", "w", wire.clone())],
            &[],
        ),
        &cells(0.5, 0),
    );
    let medium = ground();
    let reference = solved(&alone, &medium).matrix[0][0];
    let floating = |distance: f64| {
        let panels = cut(
            &geometry(
                stackup(),
                SurfaceConvention::ThinSheet,
                vec![
                    shape("M1", "w", wire.clone()),
                    shape("M1", "f", strip(distance)),
                ],
                &["f"],
            ),
            &cells(0.5, 0),
        );
        check(
            &panels,
            &solved(&panels, &medium),
            "a floating strip far away",
        );
        solved(&panels, &medium).matrix[0][0]
    };
    let zero = |distance: f64| {
        let panels = cut(
            &geometry(
                stackup(),
                SurfaceConvention::ThinSheet,
                vec![
                    shape("M1", "w", wire.clone()),
                    shape("M1", "f", strip(distance)),
                ],
                &[],
            ),
            &cells(0.5, 0),
        );
        solved(&panels, &medium).matrix[0][0]
    };
    // The strip held at zero adds its coupling to the wire's capacitance
    // to ground, falling as the inverse of the distance; floating, it
    // moves it by the square of that over its own capacitance, as the
    // inverse cube. Measured: 1.1e-7 and 7.0e-10 of the wire's
    // capacitance at 10 µm, 6.8e-13 and nothing to the bit at 100 µm.
    // Stated: at most 1e-8 and 1e-10 floating, and a hundredth of what
    // the strip at zero adds or less.
    for (distance, tolerance, ratio) in [(10.0, 1e-8, 1e2), (100.0, 1e-10, 1e2)] {
        let (floating, zero) = (
            (floating(distance) / reference - 1.0).abs(),
            (zero(distance) / reference - 1.0).abs(),
        );
        eprintln!(
            "strip at {distance} µm: floating moves the wire by {floating:.3e} of its \
             capacitance, held at zero by {zero:.3e}"
        );
        assert!(floating <= tolerance, "{distance} µm: {floating:e}");
        assert!(
            zero >= ratio * floating,
            "{distance} µm: {zero:e} against {floating:e}"
        );
    }
    // A mesh of floating conductors alone solves to an empty matrix.
    let panels = cut(
        &geometry(
            stackup(),
            SurfaceConvention::ThinSheet,
            vec![shape("M1", "f", strip(0.0))],
            &["f"],
        ),
        &cells(0.5, 0),
    );
    let empty = solved(&panels, &medium);
    assert!(empty.conductors.is_empty() && empty.matrix.is_empty() && empty.charges.is_empty());
}

#[test]
fn the_result_is_the_schur_complement_of_the_matrix_with_every_conductor_held() {
    // Two thick 6 by 1 µm wires on M1 at y = 0 and 3, a floating bar of
    // 8 by 0.5 µm between them at y = 1.25, and a floating square of
    // 2 µm on M2 over the first wire: in cells of 0.5 µm, the square
    // beside the bar in height. Over a ground plane and in the open; in
    // dielectric slabs, 0.5 µm of oxide under air, backside grounded
    // and open.
    let shapes = || {
        vec![
            shape("M1", "a", rect(0.0, 0.0, 6.0, 1.0)),
            shape("M1", "b", rect(0.0, 3.0, 6.0, 4.0)),
            shape("M1", "bar", rect(-1.0, 1.25, 7.0, 1.75)),
            shape("M2", "top", rect(1.0, -0.5, 3.0, 1.5)),
        ]
    };
    let floating = ["bar", "top"];
    let mut both = Vec::new();
    for (what, medium) in [("ground plane", ground()), ("open", open())] {
        let panels = cut(
            &geometry(
                stackup(),
                SurfaceConvention::FiniteThickness,
                shapes(),
                &floating,
            ),
            &cells(0.5, 0),
        );
        let reduced = against_schur(&panels, &medium, &format!("two wires and fill, {what}"));
        assert_eq!(reduced.len(), 2);
        if what == "ground plane" {
            both = reduced;
        }
    }
    // In slabs, thin sheets: 1 µm of oxide, the sheet on M1 at 0.65 µm
    // inside it and that on M2 at 1.3 µm in the air above.
    let stack = Stackup::from_toml(&STACKUP.replace(
        "thickness_um = 0.5\nepsilon_r = 3.9",
        "thickness_um = 1.0\nepsilon_r = 3.9",
    ))
    .unwrap();
    for backside in [Backside::Ground, Backside::Open { epsilon_r: 1.0 }] {
        let medium = StratifiedMedium::new(&stack, 1.0, backside).unwrap();
        let panels = cut(
            &geometry(&stack, SurfaceConvention::ThinSheet, shapes(), &floating),
            &cells(0.5, 0),
        );
        let every = solve_stratified(&held(&panels), &medium, &control()).unwrap();
        check(&held(&panels), &every, "stratified, every conductor held");
        let reduced = solve_stratified(&panels, &medium, &control()).unwrap();
        check(&panels, &reduced, "stratified");
        let expected = schur(&every.matrix, &[2, 3]);
        let error = difference(&reduced.matrix, &expected, largest(&every.matrix));
        eprintln!("stratified, {backside:?}: against the Schur complement within {error:.3e}");
        assert!(error <= SCHUR_RTOL, "{error:e}");
    }
    // Another floating set on the same mesh: only the bar floats, and
    // the square is a conductor with a row.
    let panels = cut(
        &geometry(
            stackup(),
            SurfaceConvention::FiniteThickness,
            shapes(),
            &["bar"],
        ),
        &cells(0.5, 0),
    );
    let every = solved(&held(&panels), &ground());
    let reduced = solved(&panels, &ground());
    check(&panels, &reduced, "the bar alone floating");
    assert_eq!(reduced.conductors, ["a", "b", "top"]);
    let expected = schur(&every.matrix, &[2]);
    let error = difference(&reduced.matrix, &expected, largest(&every.matrix));
    assert!(error <= SCHUR_RTOL, "{error:e}");
    // The charges are a combination of the columns with everything held,
    // the same weights: the row of the reduced matrix from the charges.
    for (j, column) in reduced.charges.iter().enumerate() {
        let mut sums = vec![0.0; 3];
        for (panel, charge) in panels.panels.iter().zip(column) {
            if panel.conductor != 2 {
                let row = panels.rows()[panel.conductor].unwrap();
                sums[row] += charge;
            }
        }
        assert_eq!(
            sums,
            reduced.matrix.iter().map(|row| row[j]).collect::<Vec<_>>()
        );
    }
    // The same shapes in another order give the same matrix, the bar and
    // the square both floating.
    let mut reordered = shapes();
    reordered.swap(0, 3);
    reordered.swap(1, 2);
    let other = cut(
        &geometry(
            stackup(),
            SurfaceConvention::FiniteThickness,
            reordered,
            &floating,
        ),
        &cells(0.5, 0),
    );
    let other_mesh = other;
    let other = solved(&other_mesh, &ground());
    check(&other_mesh, &other, "two wires and fill in another order");
    assert_eq!(other.conductors, ["b", "a"]);
    for (i, j) in [(0, 1), (1, 0)] {
        assert!(
            (other.matrix[i][i] - both[j][j]).abs() <= 1e-9 * largest(&both),
            "{} against {}",
            other.matrix[i][i],
            both[j][j]
        );
    }
    assert!((other.matrix[0][1] - both[0][1]).abs() <= 1e-9 * largest(&both));
}

#[test]
fn a_floating_conductor_the_mesh_cannot_name_is_refused() {
    let marked = geometry(
        stackup(),
        SurfaceConvention::ThinSheet,
        vec![shape("M1", "w", rect(0.0, 0.0, 1.0, 1.0))],
        &["nobody"],
    );
    assert_eq!(
        mesh(&marked, &cells(0.5, 0)),
        Err(pex::capacitance::Error::UnknownFloating {
            conductor: "nobody".into()
        })
    );
    let panels = cut(
        &geometry(
            stackup(),
            SurfaceConvention::ThinSheet,
            vec![shape("M1", "w", rect(0.0, 0.0, 1.0, 1.0))],
            &[],
        ),
        &cells(0.5, 0),
    );
    let beyond = PanelMesh {
        floating: [0, 1].into_iter().collect(),
        ..panels.clone()
    };
    assert_eq!(
        solve(&beyond, &ground(), &control()),
        Err(SolveError::UnknownFloating { conductor: 1 })
    );
    assert_eq!(
        solve_windowed(
            &beyond,
            &ground(),
            &WindowControl {
                halo_um: 1.0,
                section_um: 1.0,
                threads: 1,
            },
            &control()
        )
        .unwrap_err()
        .to_string(),
        "conductor 1 is named floating, beyond the list of conductors"
    );
    // Every conductor of a mesh floating and a repeated ID is still a
    // repeated ID.
    let mut duplicate = PanelMesh {
        floating: [0].into_iter().collect(),
        ..panels.clone()
    };
    duplicate.conductors.push("w".into());
    assert!(matches!(
        solve_windowed(
            &duplicate,
            &ground(),
            &WindowControl {
                halo_um: 1.0,
                section_um: 1.0,
                threads: 1,
            },
            &control()
        ),
        Err(WindowError::DuplicateConductorId { .. })
    ));
}

fn hand_mesh(floating: bool) -> (PanelMesh, Stackup) {
    // The three ports of the admittance tests of `pex/tests/capacitance.rs`
    // and a fourth sheet, 2 by 2 µm in four panels at 5.3 µm, between the
    // two squares and under the bridge, floating or not, on the oxide
    // panels, on the oxide over 4 µm of 10 Ω·cm silicon under a nitride.
    let m = |um: f64| um * 1e-6;
    let panel = |conductor: usize, corners: &[[f64; 2]]| Panel {
        conductor,
        surface: pex::capacitance::Surface::Midplane,
        vertices: corners
            .iter()
            .map(|c| {
                [
                    m(c[0]),
                    m(c[1]),
                    m(match conductor {
                        2 => 5.6,
                        3 => 5.3,
                        _ => 5.0,
                    }),
                ]
            })
            .collect(),
        area: 0.0,
        normal: [0.0, 0.0, 1.0],
        centroid: [0.0; 3],
    };
    let mut panels = Vec::new();
    for (conductor, (x0, y0)) in [(0, (0.0, 0.0)), (1, (5.0, 0.0)), (3, (3.5, 1.0))] {
        let side = if conductor == 3 { 1.0 } else { 2.0 };
        for i in 0..2 {
            for j in 0..2 {
                let (a, b) = (x0 + side * i as f64, y0 + side * j as f64);
                panels.push(panel(
                    conductor,
                    &[[a, b], [a + side, b], [a + side, b + side], [a, b + side]],
                ));
            }
        }
    }
    for i in 0..5 {
        for j in 0..2 {
            let (a, b) = (2.0 + i as f64, 1.0 + j as f64);
            panels.push(panel(
                2,
                &[[a, b], [a + 1.0, b], [a + 1.0, b + 1.0], [a, b + 1.0]],
            ));
        }
    }
    let mesh = PanelMesh {
        conductors: ["left", "right", "bridge", "fill"]
            .map(String::from)
            .to_vec(),
        panels,
        floating: if floating {
            [3].into_iter().collect()
        } else {
            BTreeSet::new()
        },
    };
    let stack = Stackup {
        dielectrics: vec![
            DielectricLayer {
                z_bottom_um: 0.0,
                thickness_um: 4.0,
                epsilon_r: 11.9,
                conductivity_s_per_m: 10.0,
                loss_tangent: 0.0,
            },
            DielectricLayer {
                z_bottom_um: 4.0,
                thickness_um: 1.0,
                epsilon_r: 3.9,
                conductivity_s_per_m: 0.0,
                loss_tangent: 0.0,
            },
            DielectricLayer {
                z_bottom_um: 5.0,
                thickness_um: 0.6,
                epsilon_r: 7.0,
                conductivity_s_per_m: 0.0,
                loss_tangent: 0.0,
            },
        ],
        conductors: vec![],
        vias: vec![],
        reference_temperature_c: None,
    };
    (mesh, stack)
}

#[test]
fn the_admittance_is_the_schur_complement_of_the_admittance_with_every_conductor_held() {
    // Over a grounded and over an open backside, at 1e-4, 1 and 1e4
    // times the dielectric relaxation of the silicon.
    let relaxation = 10.0 / (11.9 * EPSILON_0) / (2.0 * PI);
    for backside in [Backside::Ground, Backside::Open { epsilon_r: 1.0 }] {
        let (floating, stack) = hand_mesh(true);
        let (_, every_stack) = hand_mesh(false);
        let every = hand_mesh(false).0;
        let medium = StratifiedMedium::new(&stack, 1.0, backside).unwrap();
        let medium_every = StratifiedMedium::new(&every_stack, 1.0, backside).unwrap();
        for scale in [1e-4, 1.0, 1e4] {
            let frequency_hz = scale * relaxation;
            let what = format!("admittance, {backside:?}, {scale} of relaxation");
            let reduced = solve_admittance(&floating, &medium, frequency_hz, &control()).unwrap();
            let all = solve_admittance(&every, &medium_every, frequency_hz, &control()).unwrap();
            assert_eq!(reduced.conductors, ["left", "right", "bridge"], "{what}");
            assert_eq!(all.conductors.len(), 4);
            // The complex Schur complement of `Y`, by the elimination of
            // the real one on the two parts.
            let y = |i, j| all.admittance(i, j);
            let inverse = |a: [f64; 2]| {
                [
                    a[0] / (a[0] * a[0] + a[1] * a[1]),
                    -a[1] / (a[0] * a[0] + a[1] * a[1]),
                ]
            };
            let product =
                |a: [f64; 2], b: [f64; 2]| [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
            let minus = |a: [f64; 2], b: [f64; 2]| [a[0] - b[0], a[1] - b[1]];
            let [g_ff, b_ff] = y(3, 3);
            let scale = g_ff.hypot(b_ff);
            let mut worst = 0.0_f64;
            for i in 0..3 {
                for j in 0..3 {
                    let expected = minus(
                        y(i, j),
                        product(product(y(i, 3), inverse(y(3, 3))), y(3, j)),
                    );
                    let got = reduced.admittance(i, j);
                    let error = (got[0] - expected[0]).hypot(got[1] - expected[1]) / scale;
                    worst = worst.max(error);
                }
            }
            eprintln!("{what}: Ŷ within {worst:.3e} of Y_ff in magnitude");
            assert!(worst <= 1e-10, "{what}: {worst:e}");
            // Reciprocal, and passive as the solve checks it: `C_eff`
            // positive definite and `G` positive semidefinite, else the
            // solve would have refused it. The net charge on the floating
            // sheet, in phase and lagging, is zero.
            let (g, c) = (&reduced.conductance, &reduced.capacitance);
            admittance_checks::check_reciprocity(&reduced, &what);
            assert!(positive_definite(c), "{what}");
            let mut semidefinite = g.clone();
            let shift = 1e-6 * reduced.omega() * largest(c);
            for (i, row) in semidefinite.iter_mut().enumerate() {
                row[i] += shift;
            }
            assert!(
                positive_definite(&semidefinite),
                "{what}: G not positive semidefinite"
            );
        }
    }
    // At zero frequency the electrostatic matrix with the sheet
    // eliminated: the stratified solve.
    let (floating, stack) = hand_mesh(true);
    let medium = StratifiedMedium::new(&stack, 1.0, Backside::Ground).unwrap();
    let zero = solve_admittance(&floating, &medium, 0.0, &control()).unwrap();
    let electrostatic = solve_stratified(&floating, &medium, &control()).unwrap();
    assert_eq!(zero.capacitance, electrostatic.matrix);
    assert!(zero.conductance.iter().flatten().all(|g| g == &0.0));
}

/// A fill pattern: two thin wires of 40 by 0.5 µm at y = 0 and 2, and
/// twenty floating squares of 1 µm between them, from x = 0.5 µm at a
/// pitch of 2 µm, in cells of 0.5 µm (240 panels): four to a square, so
/// that the edge of a window can fall inside one.
fn fill_pattern(reverse: bool) -> PanelMesh {
    let mut shapes = vec![
        shape("M1", "a", rect(0.0, 0.0, 40.0, 0.5)),
        shape("M1", "b", rect(0.0, 2.0, 40.0, 2.5)),
    ];
    let floating: Vec<String> = (0..20)
        .map(|k| {
            let name = format!("fill{k:02}");
            shapes.push(shape(
                "M1",
                &name,
                rect(0.5 + 2.0 * k as f64, 0.75, 1.5 + 2.0 * k as f64, 1.75),
            ));
            name
        })
        .collect();
    if reverse {
        shapes.reverse();
    }
    let floating: Vec<&str> = floating.iter().map(String::as_str).collect();
    cut(
        &geometry(stackup(), SurfaceConvention::ThinSheet, shapes, &floating),
        &cells(0.5, 0),
    )
}

#[test]
fn window_errors_name_the_section_owner_and_the_input_excitation() {
    let panels = fill_pattern(true);
    let all_held = held(&panels);
    let window = WindowControl {
        halo_um: 1.5,
        section_um: 2.5,
        threads: 1,
    };
    let strict = SolveControl {
        potential_tolerance: 1e-24,
        max_refinements: 0,
        ..control()
    };
    for (mesh, excited) in [(&panels, "fill00"), (&all_held, "a")] {
        let error = solve_windowed(mesh, &ground(), &window, &strict).unwrap_err();
        let expected = mesh.conductors.iter().position(|id| id == excited).unwrap();
        assert!(
            matches!(
                &error,
                WindowError::Solve {
                    conductor: Some(owner),
                    error: SolveError::NotConverged { conductor, .. }
                } if owner == "a" && *conductor == expected
            ),
            "{excited} (input index {expected}) in the window of a: {error}"
        );
    }

    // Underflow the charge scale to zero so even a converged excitation
    // leaves a zero pivot when the window factors its floating block.
    let tiny = Medium {
        epsilon_r: f64::from_bits(1),
        ..ground()
    };
    let expected = panels
        .conductors
        .iter()
        .position(|id| id == "fill00")
        .unwrap();
    assert_eq!(
        solve_windowed(&panels, &tiny, &window, &control()).unwrap_err(),
        WindowError::Solve {
            conductor: Some("a".into()),
            error: SolveError::FloatingSingular {
                conductor: expected
            },
        }
    );
}

#[test]
fn the_windowed_solve_converges_to_the_dense_one_as_the_halo_grows() {
    let panels = fill_pattern(false);
    assert_eq!(panels.panels.len(), 240);
    assert_eq!(panels.floating.len(), 20);
    let medium = ground();
    let dense = solved(&panels, &medium);
    check(&panels, &dense, "the fill pattern, dense");
    // Without the fill the wires couple less; with it held at zero, at
    // half: the floating fill passes the coupling on. Stated: 0.9 of the
    // coupling without fill or more when the fill floats, 0.7 of it or
    // less with the fill held at zero volts.
    let without = {
        let geometry = geometry(
            stackup(),
            SurfaceConvention::ThinSheet,
            vec![
                shape("M1", "a", rect(0.0, 0.0, 40.0, 0.5)),
                shape("M1", "b", rect(0.0, 2.0, 40.0, 2.5)),
            ],
            &[],
        );
        solved(&cut(&geometry, &cells(0.5, 0)), &medium).matrix
    };
    let zero = solved(&held(&panels), &medium).matrix;
    let coupling = |c: &[Vec<f64>]| -c[0][1] / (c[0][0] * c[1][1]).sqrt();
    eprintln!(
        "coupling over the geometric mean: without fill {:.4}, fill floating {:.4}, fill at \
         zero volts {:.4}",
        coupling(&without),
        coupling(&dense.matrix),
        coupling(&zero)
    );
    assert!(coupling(&dense.matrix) > 0.9 * coupling(&without));
    assert!(coupling(&zero) < 0.7 * coupling(&without));

    let whole = |halo_um: f64| WindowControl {
        halo_um,
        section_um: f64::INFINITY,
        threads: 1,
    };
    let in_sections = |halo_um: f64| WindowControl {
        halo_um,
        section_um: 2.5,
        threads: 1,
    };
    // Every window whole: the dense matrix within 1e-9, no fill cut.
    for window in [whole(f64::INFINITY), in_sections(f64::INFINITY)] {
        let result = solve_windowed(&panels, &medium, &window, &control()).unwrap();
        assert_eq!(result.conductors, ["a", "b"]);
        assert!(result.complete, "{window:?}");
        assert!(result.cut_floating.is_empty(), "{window:?}");
        let error = windowed_error(&result.matrix, &dense.matrix);
        eprintln!("halo {window:?}: within {error:.3e} of the dense matrix");
        assert!(error <= WINDOWED_RTOL, "{window:?}: {error:e}");
    }
    // The halo table: the error against the dense matrix at each halo,
    // the wires whole and in sections of 2.5 µm, and the squares of fill
    // the windows cut.
    let mut table = Vec::new();
    for halo_um in [0.5, 1.0, 1.5, 2.0, 2.5, 3.5, 5.0] {
        let (a, b) = (
            solve_windowed(&panels, &medium, &whole(halo_um), &control()).unwrap(),
            solve_windowed(&panels, &medium, &in_sections(halo_um), &control()).unwrap(),
        );
        assert_eq!(a.conductors, ["a", "b"]);
        assert_eq!(b.conductors, ["a", "b"]);
        if halo_um >= 1.5 {
            assert!(
                a.dropped.is_empty() && b.dropped.is_empty(),
                "halo {halo_um}"
            );
        }
        table.push((
            halo_um,
            windowed_error(&a.matrix, &dense.matrix),
            a.cut_floating.len(),
            windowed_error(&b.matrix, &dense.matrix),
            b.cut_floating.len(),
        ));
    }
    for (halo_um, error, cut, error_sections, cut_sections) in &table {
        eprintln!(
            "halo {halo_um} µm: error {error:.3e} whole, {error_sections:.3e} in sections; \
             fill cut {cut} and {cut_sections}"
        );
    }
    // Measured. The wires whole: at 0.5 and 1 µm of halo the other wire
    // is outside every window and the error is 8.2e-2; from 1.5 µm every
    // window holds the whole pattern and it is roundoff. In sections of
    // 2.5 µm the error is 2.0e-2, 1.0e-2, 5.7e-3, 3.7e-3 and 2.1e-3 at
    // 1.5, 2, 2.5, 3.5 and 5 µm: the edge of a window falls inside the
    // squares along the wire at every halo, which are cut and named, and
    // the further the edge lies from the section the less they matter.
    // Stated: the error falls as the halo grows, either way; the wires
    // whole are within 1e-9 from 1.5 µm; in sections within 3e-2 at
    // 1.5 µm, 1e-2 at 2.5 µm and 3e-3 at 5 µm; and a window in
    // sections cuts fill at every finite halo, the wires whole at
    // 0.5 µm of halo, where every square is cut.
    for pair in table.windows(2) {
        assert!(pair[1].1 <= pair[0].1 + 1e-12, "{pair:?}");
        assert!(pair[1].3 <= pair[0].3 + 1e-12, "{pair:?}");
    }
    for (halo_um, error, cut, _error_sections, cut_sections) in &table {
        if *halo_um >= 1.5 {
            assert!(*error <= WINDOWED_RTOL, "halo {halo_um}: {error:.3e}");
        }
        assert!(*cut_sections > 0, "halo {halo_um}: a window cuts fill");
        if *halo_um <= 0.5 {
            assert!(*cut > 0, "halo {halo_um}: a window cuts fill");
        }
    }
    let at = |halo: f64| table.iter().find(|row| row.0 == halo).unwrap().3;
    assert!(at(1.5) <= 3e-2, "{}", at(1.5));
    assert!(at(2.5) <= 1e-2, "{}", at(2.5));
    assert!(at(5.0) <= 3e-3, "{}", at(5.0));
    // The fill is named, in byte order, when a window cuts it.
    let cut = solve_windowed(&panels, &medium, &in_sections(0.5), &control()).unwrap();
    let names = cut.cut_floating.clone();
    assert!(names.windows(2).all(|p| p[0] < p[1]), "{names:?}");
    assert!(names.iter().all(|name| name.starts_with("fill")));
    eprintln!("halo 0.5 µm in sections: the fill cut {names:?}");
    // The same shapes in another order give the same result, bit for
    // bit, the fill cut named alike.
    let other = fill_pattern(true);
    assert_eq!(other.conductors.len(), 22);
    let (first, second) = (
        solve_windowed(&panels, &medium, &in_sections(1.0), &control()).unwrap(),
        solve_windowed(&other, &medium, &in_sections(1.0), &control()).unwrap(),
    );
    assert_eq!(first.conductors, second.conductors);
    assert_eq!(first.matrix, second.matrix);
    assert_eq!(first.cut_floating, second.cut_floating);
    // In dielectric slabs too.
    let stack = Stackup::from_toml(&STACKUP.replace(
        "thickness_um = 0.5\nepsilon_r = 3.9",
        "thickness_um = 1.0\nepsilon_r = 3.9",
    ))
    .unwrap();
    let medium = StratifiedMedium::new(&stack, 1.0, Backside::Ground).unwrap();
    let dense = solve_stratified(&panels, &medium, &control()).unwrap();
    check(&panels, &dense, "the fill pattern in slabs, dense");
    let result =
        solve_windowed_stratified(&panels, &medium, &in_sections(1.5), &control()).unwrap();
    assert_eq!(result.conductors, ["a", "b"]);
    let error = windowed_error(&result.matrix, &dense.matrix);
    eprintln!("stratified, halo 1.5 µm in sections: within {error:.3e} of the dense matrix");
    assert!(error <= 2e-2);
    let result =
        solve_windowed_stratified(&panels, &medium, &whole(f64::INFINITY), &control()).unwrap();
    assert!(windowed_error(&result.matrix, &dense.matrix) <= WINDOWED_RTOL);
}

/// `b` is `a` bit for bit, the threads it was solved on apart: every
/// figure of the solve and every conductor it names.
fn same_solve(a: &Windowed, b: &Windowed) {
    assert_eq!(a.conductors, b.conductors);
    assert_eq!(a.matrix, b.matrix);
    assert_eq!(a.asymmetry, b.asymmetry);
    assert_eq!(a.dropped, b.dropped);
    assert_eq!(a.cut_floating, b.cut_floating);
    assert_eq!(
        (a.windows, a.largest_window, a.complete),
        (b.windows, b.largest_window, b.complete)
    );
}

/// The elements of `network` in order, with the exact bits of each value.
fn bits(network: &pex::reduce::Network) -> Vec<(u64, String, Option<String>)> {
    network
        .elements()
        .iter()
        .map(|e| (e.kind.value().to_bits(), e.a.clone(), e.b.clone()))
        .collect()
}

/// The resistance sheet of wire `id` of the fill pattern, 40 by 0.5 µm
/// with its bottom edge at `y`, in cells of 0.5 µm with full-width end
/// contacts `<id>_in` and `<id>_out`.
fn wire_sheet(id: &str, y: f64) -> pex::resistance::Extraction {
    pex::resistance::extract(
        &Conductor {
            sheet_resistance: 0.1,
            outline: rect(0.0, y, 40.0, y + 0.5),
            holes: Vec::new(),
            terminals: vec![
                Terminal::edge(
                    format!("{id}_in"),
                    Point::new(0, dbu(y)),
                    Point::new(0, dbu(y + 0.5)),
                ),
                Terminal::edge(
                    format!("{id}_out"),
                    Point::new(40_000, dbu(y + 0.5)),
                    Point::new(40_000, dbu(y)),
                ),
            ],
        },
        &SheetControl {
            max_cell: 500.0,
            regions: Vec::new(),
        },
        &Solver::default(),
    )
    .unwrap()
}

#[test]
fn the_solve_and_the_network_are_the_same_bits_on_every_thread_count() {
    // The fill pattern in sections of 2.5 µm at a halo of 1 µm: 32
    // windows, every square of fill cut by the edge of a window, and the
    // pair of the wires dropped, 1.5 µm apart; the conductors `a`, `b` and
    // twenty that float.
    let panels = fill_pattern(false);
    let window = |threads| WindowControl {
        halo_um: 1.0,
        section_um: 2.5,
        threads,
    };
    let control = control();
    let one = solve_windowed(&panels, &ground(), &window(1), &control).unwrap();
    assert_eq!(one.windows, 32);
    assert!(!one.complete);
    assert_eq!(one.dropped, [[0, 1]]);
    assert!(!one.cut_floating.is_empty() && one.cut_floating.is_sorted());
    eprintln!(
        "halo 1 µm in sections of 2.5 µm: {} squares cut",
        one.cut_floating.len()
    );
    assert!(one.asymmetry.is_none());
    // Zero is one; two and eight threads give the same bits.
    for threads in [0, 2, 8] {
        let other = solve_windowed(&panels, &ground(), &window(threads), &control).unwrap();
        same_solve(&other, &one);
    }
    // In dielectric slabs too, with the stratified kernel per thread.
    let stack = Stackup::from_toml(&STACKUP.replace(
        "thickness_um = 0.5\nepsilon_r = 3.9",
        "thickness_um = 1.0\nepsilon_r = 3.9",
    ))
    .unwrap();
    let medium = StratifiedMedium::new(&stack, 1.0, Backside::Ground).unwrap();
    let one = solve_windowed_stratified(&panels, &medium, &window(1), &control).unwrap();
    assert_eq!(one.windows, 32);
    assert!(!one.cut_floating.is_empty());
    for threads in [0, 2, 8] {
        let other =
            solve_windowed_stratified(&panels, &medium, &window(threads), &control).unwrap();
        same_solve(&other, &one);
    }
    // The charges given to the RC join, and the network they build, are
    // the same bits: the join is fed in the order of the sections on the
    // calling thread, whatever thread solved a window.
    let sheets = [wire_sheet("a", 0.0), wire_sheet("b", 2.0)];
    let ids = ["a", "b"];
    let nets: Vec<Net> = ids
        .iter()
        .zip(&sheets)
        .map(|(id, sheet)| Net {
            conductor: id,
            sheet,
        })
        .collect();
    for (name, stratified) in [("homogeneous", false), ("stratified", true)] {
        let join = |threads: usize| {
            if stratified {
                extract_windowed_stratified(
                    &nets,
                    &panels,
                    &medium,
                    &window(threads),
                    &control,
                    DBU_UM,
                )
            } else {
                extract_windowed(
                    &nets,
                    &panels,
                    &ground(),
                    &window(threads),
                    &control,
                    DBU_UM,
                )
            }
            .unwrap()
        };
        let one = join(1);
        assert_eq!(one.extraction.network.nodes().len(), 2 * (80 + 2));
        for threads in [2, 8] {
            let other = join(threads);
            same_solve(&other.solve, &one.solve);
            assert_eq!(
                bits(&other.extraction.network),
                bits(&one.extraction.network),
                "{name}"
            );
            assert_eq!(other.extraction.nets, one.extraction.nets, "{name}");
        }
    }
}

#[test]
fn every_thread_count_returns_the_error_of_the_first_failing_section() {
    // A plate of 8 by 8 µm in 0.25 µm cells, 1024 panels, and three
    // squares of four panels 12, 10 and 10 µm on: four conductors, each
    // its own section and window, the plate's window hundreds of times
    // the work of a square's. Under a tolerance no excitation meets, every
    // window fails: on several threads the squares finish long before the
    // plate, so an error chosen by order of completion would name a
    // square. The sections are in order of conductor ID, `a` first.
    let outline = |id: &str| match id {
        "a" => rect(0.0, 0.0, 8.0, 8.0),
        "b" => rect(20.0, 0.0, 20.5, 0.5),
        "c" => rect(30.0, 0.0, 30.5, 0.5),
        _ => rect(40.0, 0.0, 40.5, 0.5),
    };
    let ids = ["a", "b", "c", "d"];
    let panels = cut(
        &geometry(
            stackup(),
            SurfaceConvention::ThinSheet,
            ids.iter().map(|id| shape("M1", id, outline(id))).collect(),
            &[],
        ),
        &cells(0.25, 0),
    );
    assert_eq!(panels.panels.len(), 1036);
    assert_eq!(panels.conductors, ids);
    let strict = SolveControl {
        potential_tolerance: 1e-24,
        max_refinements: 0,
        ..control()
    };
    let window = |threads| WindowControl {
        halo_um: 1.0,
        section_um: f64::INFINITY,
        threads,
    };
    // Each conductor alone fails its excitation under the same control,
    // so each of the four windows fails, naming its own conductor.
    for id in ids {
        let alone = cut(
            &geometry(
                stackup(),
                SurfaceConvention::ThinSheet,
                vec![shape("M1", id, outline(id))],
                &[],
            ),
            &cells(0.25, 0),
        );
        assert!(matches!(
            solve(&alone, &ground(), &strict).unwrap_err(),
            SolveError::NotConverged { conductor: 0, .. }
        ));
    }
    // Every thread count: the fault of the first section in order.
    for threads in [1, 2, 4, usize::MAX] {
        let started = std::time::Instant::now();
        let error = solve_windowed(&panels, &ground(), &window(threads), &strict).unwrap_err();
        eprintln!(
            "{threads} threads: {error} after {:.2} s",
            started.elapsed().as_secs_f64()
        );
        assert!(
            matches!(
                error,
                WindowError::Solve {
                    conductor: Some(ref owner),
                    error: SolveError::NotConverged { conductor: 0, .. }
                } if owner == "a"
            ),
            "{threads} threads: {error}"
        );
    }
}

#[test]
fn a_net_cannot_name_a_floating_conductor_and_the_network_is_the_reduced_matrix() {
    // A 10 by 1 µm sheet of 0.1 ohm per square in four cells, a floating
    // 1 µm square 0.5 µm above it, dense and windowed.
    let outline = rect(0.0, 0.0, 10.0, 1.0);
    let conductor = Conductor {
        sheet_resistance: 0.1,
        outline: outline.clone(),
        holes: Vec::new(),
        terminals: vec![
            Terminal::edge("in", Point::new(0, 0), Point::new(0, 1_000)),
            Terminal::edge("out", Point::new(10_000, 1_000), Point::new(10_000, 0)),
        ],
    };
    let sheet = pex::resistance::extract(
        &conductor,
        &SheetControl {
            max_cell: 2_500.0,
            regions: Vec::new(),
        },
        &Solver::default(),
    )
    .unwrap();
    let panels = cut(
        &geometry(
            stackup(),
            SurfaceConvention::FiniteThickness,
            vec![
                shape("M1", "w", rect(0.0, 0.0, 10.0, 1.0)),
                shape("M1", "f", rect(4.0, 2.0, 5.0, 3.0)),
            ],
            &["f"],
        ),
        &cells(1.0, 0),
    );
    let medium = ground();
    let maxwell = solved(&panels, &medium);
    let dense = extract(
        &[Net {
            conductor: "w",
            sheet: &sheet,
        }],
        &panels,
        &maxwell,
        DBU_UM,
    )
    .unwrap();
    let ground_of = |network: &pex::reduce::Network| -> f64 {
        network
            .elements()
            .iter()
            .filter(|e| e.b.is_none())
            .map(|e| e.kind.value())
            .sum()
    };
    let within = 1e-9 * maxwell.matrix[0][0];
    assert!((ground_of(&dense.network) - maxwell.matrix[0][0]).abs() <= within);
    assert_eq!(maxwell.conductors, ["w"]);
    network::check_invariants(&dense.network, 0.0, 1e-9 * maxwell.matrix[0][0]);
    // A net naming the floating conductor is refused.
    assert_eq!(
        extract(
            &[Net {
                conductor: "f",
                sheet: &sheet
            }],
            &panels,
            &maxwell,
            DBU_UM
        )
        .unwrap_err(),
        pex::rc::Error::FloatingConductor {
            net: 0,
            conductor: "f".into()
        }
    );
    // The windowed network, every window whole, is the dense one.
    let windowed = extract_windowed(
        &[Net {
            conductor: "w",
            sheet: &sheet,
        }],
        &panels,
        &medium,
        &WindowControl {
            halo_um: f64::INFINITY,
            section_um: 5.0,
            threads: 1,
        },
        &control(),
        DBU_UM,
    )
    .unwrap();
    assert!(windowed.solve.complete);
    assert_eq!(windowed.solve.conductors, ["w"]);
    let (a, b) = (
        dense.network.elements(),
        windowed.extraction.network.elements(),
    );
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(b) {
        assert_eq!((&x.a, &x.b), (&y.a, &y.b));
        assert!(
            (x.kind.value() - y.kind.value()).abs() <= 1e-9 * maxwell.matrix[0][0],
            "{x:?} against {y:?}"
        );
    }
    // In sections with a halo that takes the square whole, the ground
    // share still sums to the windowed matrix.
    let windowed = extract_windowed(
        &[Net {
            conductor: "w",
            sheet: &sheet,
        }],
        &panels,
        &medium,
        &WindowControl {
            halo_um: 3.0,
            section_um: 5.0,
            threads: 1,
        },
        &control(),
        DBU_UM,
    )
    .unwrap();
    let (found, expected) = (
        ground_of(&windowed.extraction.network),
        windowed.solve.matrix[0][0],
    );
    assert!((found - expected).abs() <= 1e-9 * expected.max(found));
    assert!(windowed.solve.cut_floating.is_empty());
}

fn port(name: &str, x: i64, y: i64) -> Pin {
    Pin {
        name: name.into(),
        kind: PinKind::Port,
        direction: Direction::InOut,
        layer: "M1".into(),
        min: Point::new(x, y),
        max: Point::new(x + 500, y + 500),
    }
}

fn layout(marked: bool) -> Layout {
    // Two wires `a` and `b` on M1 with a port at each end, and three
    // squares of fill between them, marked or not.
    let mut shapes = vec![
        pex::layout::Shape {
            layer: "M1".into(),
            net: Some("a".into()),
            floating: false,
            outline: rect(0.0, 0.0, 10.0, 0.5),
            holes: Vec::new(),
        },
        pex::layout::Shape {
            layer: "M1".into(),
            net: Some("b".into()),
            floating: false,
            outline: rect(0.0, 2.0, 10.0, 2.5),
            holes: Vec::new(),
        },
    ];
    for k in 0..3 {
        shapes.push(pex::layout::Shape {
            layer: "M1".into(),
            net: None,
            floating: marked,
            outline: rect(1.0 + 3.0 * k as f64, 0.75, 2.0 + 3.0 * k as f64, 1.75),
            holes: Vec::new(),
        });
    }
    Layout {
        dbu_um: DBU_UM,
        shapes,
        cuts: Vec::new(),
        pins: vec![
            port("a0", 0, 0),
            port("a1", 9_500, 0),
            port("b0", 0, 2_000),
            port("b1", 9_500, 2_000),
        ],
    }
}

fn options(windowed: bool) -> Options {
    Options {
        surface: SurfaceConvention::ThinSheet,
        panels: cells(0.5, 0),
        sheets: SheetControl {
            max_cell: 500.0,
            regions: Vec::new(),
        },
        windowed,
        windows: WindowControl {
            halo_um: f64::INFINITY,
            section_um: 2.5,
            threads: 1,
        },
        ..Options::default()
    }
}

fn extract_layout(layout: &Layout, options: &Options) -> pex::pipeline::Extraction {
    pex::pipeline::extract(
        layout,
        stackup(),
        &Dielectric::Homogeneous(ground()),
        options,
    )
    .unwrap_or_else(|error| panic!("expected an extraction, got {error}"))
}

fn file(extraction: &pex::pipeline::Extraction, which: &str) -> String {
    match which {
        "spef" => extraction.spef().unwrap(),
        "spice" => extraction.spice("extracted_rc").unwrap(),
        _ => extraction.json().unwrap(),
    }
}

#[test]
fn the_pipeline_extracts_fill_as_floating_metal() {
    let layout = layout(true);
    let nets = layout.resolve(stackup()).unwrap();
    let names: Vec<&str> = nets.nets().iter().map(|net| net.name.as_str()).collect();
    let floating: Vec<String> = nets.floating().into_iter().collect();
    assert_eq!(names, ["a", "b", "net0", "net1", "net2"]);
    assert_eq!(floating, ["net0", "net1", "net2"]);
    assert!(nets
        .nets()
        .iter()
        .all(|net| net.floating == (net.name != "a" && net.name != "b")));
    let geometry = nets.geometry(options(false).surface);
    assert_eq!(
        geometry.floating,
        ["net0", "net1", "net2"]
            .into_iter()
            .map(String::from)
            .collect::<BTreeSet<_>>()
    );
    let panels = cut(&geometry, &cells(0.5, 0));
    let medium = ground();
    let reduced = solved(&panels, &medium);
    // Held at zero, as the fill would be unmarked: another matrix.
    let zero = solved(&held(&panels), &medium);
    assert!(zero.matrix[0][1] > 2.0 * reduced.matrix[0][1]);

    for windowed in [false, true] {
        let what = if windowed { "windowed" } else { "dense" };
        let extraction = extract_layout(&layout, &options(windowed));
        let summary = &extraction.summary;
        assert_eq!(summary.floating.conductors, 3, "{what}");
        assert!(summary.floating.cut.is_empty(), "{what}");
        assert!(
            summary.warnings.is_empty(),
            "{what}: {:?}",
            summary.warnings
        );
        assert_eq!(summary.net_count, 2);
        match &summary.solve {
            Solve::Dense => assert!(!windowed),
            Solve::Windowed(windows) => {
                assert!(windowed);
                assert_eq!(
                    (windows.halo_um, windows.section_um, windows.complete),
                    (f64::INFINITY, 2.5, true)
                );
                assert!(windows.dropped.is_empty() && windows.cut_floating.is_empty());
                assert!(windows
                    .asymmetry
                    .as_ref()
                    .is_none_or(|worst| worst.relative <= 1e-9));
            }
        }
        // No node for the fill, in any file: the nets are `a` and `b`.
        for which in ["spef", "spice", "json"] {
            let text = file(&extraction, which);
            assert!(
                !text.contains("net0") && !text.contains("net1") && !text.contains("net2"),
                "{what} {which}:\n{text}"
            );
        }
        let spef = file(&extraction, "spef");
        assert_eq!(
            spef.lines()
                .filter(|line| line.starts_with("*D_NET "))
                .count(),
            2
        );
        let spice = file(&extraction, "spice");
        assert!(
            spice.contains(".subckt extracted_rc a0 a1 b0 b1\n"),
            "{spice}"
        );
        // The net capacitances are the reduced matrix: the row of each
        // net is its capacitance to ground and to the other net.
        let rows = panels.rows();
        let (a, b) = (rows[0].unwrap(), rows[1].unwrap());
        let net = |name: &str| summary.nets.iter().find(|net| net.name == name).unwrap();
        let within = 1e-9 * largest(&reduced.matrix);
        assert!(
            (net("a").ground_capacitance_f - (reduced.matrix[a][a] + reduced.matrix[a][b])).abs()
                <= within,
            "{what}"
        );
        assert!(
            (net("b").ground_capacitance_f - (reduced.matrix[b][b] + reduced.matrix[a][b])).abs()
                <= within,
            "{what}"
        );
        assert!(
            (net("a").coupling_capacitance_f["b"] - (-reduced.matrix[a][b])).abs() <= within,
            "{what}"
        );
        assert!(
            (net("b").coupling_capacitance_f["a"] - (-reduced.matrix[a][b])).abs() <= within,
            "{what}"
        );
        network::check_invariants(&extraction.network, 0.0, within);
        let json = file(&extraction, "json");
        assert!(
            json.contains("\"floating\": {\n    \"conductors\": 3,\n    \"cut\": []\n  }"),
            "{json}"
        );
        // Deterministic across runs.
        assert_eq!(
            json,
            file(&extract_layout(&layout, &options(windowed)), "json")
        );
    }
    // The dense and the windowed files agree, every window whole: the
    // network is the dense one within the roundoff of another order of
    // the panels.
    let (dense, windowed) = (
        extract_layout(&layout, &options(false)),
        extract_layout(&layout, &options(true)),
    );
    let (a, b) = (dense.network.elements(), windowed.network.elements());
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        assert_eq!((&x.a, &x.b), (&y.a, &y.b));
        assert!(
            (x.kind.value() - y.kind.value()).abs() <= 1e-9 * largest(&reduced.matrix),
            "{x:?} against {y:?}"
        );
    }
    // A window that cuts the fill is reported, in the summary and on the
    // standard error of the command.
    let mut options = options(true);
    options.windows.halo_um = 0.6;
    let cut = extract_layout(&layout, &options);
    assert_eq!(cut.summary.floating.conductors, 3);
    assert!(!cut.summary.floating.cut.is_empty());
    let Solve::Windowed(windows) = &cut.summary.solve else {
        panic!("windowed")
    };
    assert_eq!(windows.cut_floating, cut.summary.floating.cut);
    let names: Vec<String> = cut.summary.floating.cut.clone();
    assert!(names
        .iter()
        .all(|name| ["net0", "net1", "net2"].contains(&name.as_str())));
    assert_eq!(names, {
        let mut sorted = names.clone();
        sorted.sort();
        sorted
    });
    let json = file(&cut, "json");
    assert!(json.contains("\"cut_floating\": ["), "{json}");
}

#[test]
fn the_files_are_the_same_bytes_on_every_thread_count() {
    // The layout with its fill floating, by the windowed path in sections
    // of 2.5 µm at a halo of 0.6 µm: eight windows that cut the fill, in
    // one dielectric and in the slabs of the stackup. Two and eight
    // threads give the SPEF, SPICE and JSON files byte for byte.
    let layout = layout(true);
    let options = |threads| Options {
        windows: WindowControl {
            halo_um: 0.6,
            section_um: 2.5,
            threads,
        },
        ..options(true)
    };
    let slabs = StratifiedMedium::new(stackup(), 1.0, Backside::Ground).unwrap();
    for dielectric in [
        Dielectric::Homogeneous(ground()),
        Dielectric::Stratified(slabs),
    ] {
        let run = |threads| {
            pex::pipeline::extract(&layout, stackup(), &dielectric, &options(threads))
                .unwrap_or_else(|error| panic!("expected an extraction, got {error}"))
        };
        let one = run(1);
        let Solve::Windowed(windows) = &one.summary.solve else {
            panic!("the windowed path");
        };
        assert_eq!(windows.windows, 8);
        assert!(!windows.cut_floating.is_empty());
        assert_eq!(one.summary.floating.conductors, 3);
        for threads in [0, 2, 8] {
            let other = run(threads);
            assert_eq!(
                other.network, one.network,
                "{dielectric:?} on {threads} threads"
            );
            assert_eq!(
                other.summary, one.summary,
                "{dielectric:?} on {threads} threads"
            );
            for which in ["spef", "spice", "json"] {
                assert_eq!(
                    file(&other, which),
                    file(&one, which),
                    "{which} on {threads} threads"
                );
            }
        }
    }
}

#[test]
fn only_pinless_unnamed_nets_are_inferred_as_fill() {
    let mut layout = layout(false);
    layout.shapes[0].net = None; // net0 still has pins a0 and a1.
    layout.shapes[2].floating = true;
    layout.shapes[4].net = Some("shield".into());

    let pinless = |name: &str| Warning::TooFewPins {
        net: name.into(),
        pins: 0,
    };
    for windowed in [false, true] {
        for (float_unnamed, floating, warnings) in [
            (false, 1, vec![pinless("net2"), pinless("shield")]),
            (true, 2, vec![pinless("shield")]),
        ] {
            let options = Options {
                float_unnamed,
                ..options(windowed)
            };
            let summary = extract_layout(&layout, &options).summary;
            let wires: Vec<_> = summary.nets.iter().map(|net| net.name.as_str()).collect();
            assert_eq!(wires, ["b", "net0"]);
            assert_eq!(summary.floating.conductors, floating);
            assert_eq!(summary.warnings, warnings);
        }
    }
}

#[test]
fn a_layout_without_floating_metal_gives_the_bytes_it_gave() {
    // Unmarked, the fill is three derived nets held at zero volts: the
    // same warning as before, no `floating` member, and the three files
    // of the layout of `pex/tests/fixtures/golden/` byte for byte as the
    // `pex` command wrote them before floating conductors were.
    let extraction = extract_layout(&layout(false), &options(false));
    assert_eq!(extraction.summary.floating, Default::default());
    assert!(!file(&extraction, "json").contains("floating"));
    let nets: Vec<(Code, &str)> = extraction
        .summary
        .warnings
        .iter()
        .map(|warning| match warning {
            Warning::TooFewPins { net, .. } => (warning.code(), net.as_str()),
            other => panic!("{other}"),
        })
        .collect();
    assert_eq!(
        nets,
        [
            (Code::TooFewPins, "net0"),
            (Code::TooFewPins, "net1"),
            (Code::TooFewPins, "net2")
        ]
    );
    // Under `float_unnamed` the derived nets float, with no warning.
    let mut floating = options(false);
    floating.float_unnamed = true;
    let unnamed = extract_layout(&layout(false), &floating);
    assert_eq!(unnamed.summary.floating.conductors, 3);
    assert!(unnamed.summary.warnings.is_empty());
    assert_eq!(
        file(&unnamed, "spef"),
        file(&extract_layout(&layout(true), &options(false)), "spef")
    );

    let directory = format!("{}/tests/fixtures/golden", env!("CARGO_MANIFEST_DIR"));
    let read = |name: &str| {
        std::fs::read_to_string(format!("{directory}/{name}")).unwrap_or_else(|error| {
            panic!("golden {name} is unreadable: {error}; is it tracked by git?")
        })
    };
    let layout = Layout::from_json(&read("wires.json")).unwrap();
    let stackup = Stackup::from_toml(&read("stackup.toml")).unwrap();
    for (path, windowed) in [("dense", false), ("windowed", true)] {
        let options = Options {
            surface: SurfaceConvention::ThinSheet,
            panels: MeshControl {
                max_edge_um: 1.0,
                edge_grading: 0,
            },
            sheets: SheetControl {
                max_cell: 1000.0,
                regions: Vec::new(),
            },
            windowed,
            // The windows of the windowed path; the dense one reads none.
            windows: WindowControl {
                halo_um: 1.5,
                section_um: 2.5,
                threads: 1,
            },
            ..Options::default()
        };
        let extraction = pex::pipeline::extract(
            &layout,
            &stackup,
            &Dielectric::Homogeneous(ground()),
            &options,
        )
        .unwrap();
        assert_eq!(extraction.summary.floating, Default::default());
        assert_eq!(
            file(&extraction, "spef"),
            read(&format!("{path}.spef")),
            "{path} spef"
        );
        assert_eq!(
            file(&extraction, "spice"),
            read(&format!("{path}.spice")),
            "{path} spice"
        );
        assert_eq!(
            file(&extraction, "json"),
            read(&format!("{path}.json")),
            "{path} json"
        );
    }
}

#[test]
fn the_command_extracts_fill_as_floating_metal() {
    let directory = std::env::temp_dir().join(format!("pex-floating-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let fixture = format!("{}/tests/fixtures/golden", env!("CARGO_MANIFEST_DIR"));
    let run = |layout: &str, extra: &[&str]| {
        let json = directory.join("out.json");
        let spef = directory.join("out.spef");
        let mut args = vec![
            "--layout".to_owned(),
            layout.to_owned(),
            "--stackup".to_owned(),
            format!("{fixture}/stackup.toml"),
            "--epsilon-r".to_owned(),
            "3.9".to_owned(),
            "--ground-plane".to_owned(),
            "0".to_owned(),
            "--thin".to_owned(),
            "--max-edge".to_owned(),
            "1".to_owned(),
            "--json".to_owned(),
            json.display().to_string(),
            "--spef".to_owned(),
            spef.display().to_string(),
        ];
        args.extend(extra.iter().map(|s| s.to_string()));
        let output = Command::new(env!("CARGO_BIN_EXE_pex"))
            .args(&args)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        (
            std::fs::read_to_string(&json).unwrap(),
            String::from_utf8_lossy(&output.stderr).into_owned(),
        )
    };
    // Unmarked and unnamed: held at zero volts, a warning, no `floating`.
    let (json, stderr) = run(&format!("{fixture}/wires.json"), &[]);
    assert!(stderr.contains("too_few_pins: net `net0`"), "{stderr}");
    assert!(!json.contains("floating"), "{json}");
    // Under `--float-unnamed` the derived net floats: no warning.
    let (json, stderr) = run(&format!("{fixture}/wires.json"), &["--float-unnamed"]);
    assert!(stderr.is_empty(), "{stderr}");
    assert!(
        json.contains("\"floating\": {\n    \"conductors\": 1,\n    \"cut\": []\n  }"),
        "{json}"
    );
    assert!(!json.contains("net0"), "{json}");
    // A layout of marked fill, windowed with a halo that cuts it.
    std::fs::write(
        directory.join("fill.json"),
        r#"{ "dbu_um": 0.001,
          "shapes": [
            { "layer": "M1", "net": "a", "outline": [[0, 0], [10000, 0], [10000, 500], [0, 500]] },
            { "layer": "M1", "net": "b", "outline": [[0, 2000], [10000, 2000], [10000, 2500], [0, 2500]] },
            { "layer": "M1", "floating": true, "outline": [[1000, 750], [2000, 750], [2000, 1750], [1000, 1750]] },
            { "layer": "M1", "floating": true, "outline": [[4000, 750], [5000, 750], [5000, 1750], [4000, 1750]] },
            { "layer": "M1", "floating": true, "outline": [[7000, 750], [8000, 750], [8000, 1750], [7000, 1750]] }
          ],
          "cuts": [],
          "pins": [
            { "name": "a0", "kind": "port", "direction": "inout", "layer": "M1", "min": [0, 0], "max": [500, 500] },
            { "name": "a1", "kind": "port", "direction": "inout", "layer": "M1", "min": [9500, 0], "max": [10000, 500] },
            { "name": "b0", "kind": "port", "direction": "inout", "layer": "M1", "min": [0, 2000], "max": [500, 2500] },
            { "name": "b1", "kind": "port", "direction": "inout", "layer": "M1", "min": [9500, 2000], "max": [10000, 2500] }
          ] }"#,
    )
    .unwrap();
    let (json, stderr) = run(
        &directory.join("fill.json").display().to_string(),
        &[
            "--max-edge",
            "0.5",
            "--max-cell",
            "500",
            "--windowed",
            "--halo",
            "0.6",
            "--section",
            "2.5",
        ],
    );
    assert!(stderr.contains("floating_cut: "), "{stderr}");
    assert!(stderr.contains("widen the halo"), "{stderr}");
    assert!(
        json.contains("\"floating\": {") && json.contains("\"cut_floating\": ["),
        "{json}"
    );
    let (json, stderr) = run(
        &directory.join("fill.json").display().to_string(),
        &[
            "--max-cell",
            "500",
            "--windowed",
            "--halo",
            "inf",
            "--section",
            "2.5",
        ],
    );
    assert!(stderr.is_empty(), "{stderr}");
    assert!(
        json.contains("\"floating\": {\n    \"conductors\": 3,\n    \"cut\": []\n  }"),
        "{json}"
    );
    let spef = std::fs::read_to_string(directory.join("out.spef")).unwrap();
    assert!(!spef.contains("net0"));
    std::fs::remove_dir_all(&directory).unwrap();
}
