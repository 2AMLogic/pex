//! `pex::pipeline::refine` and `pex --refine`: the changes are those of
//! separate extractions, a finer mesh is finer at any setting, a target is
//! met or nothing is written, and the two analytic benchmarks show what a
//! change says of the error.

use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

use pex::benchmarks::{suite, Inputs};
use pex::capacitance::{Backside, Boundary, Medium, StratifiedMedium, SurfaceConvention};
use pex::layout::{Direction, Layout, Pin, PinKind, Shape};
use pex::pipeline::{
    extract, refine, Dielectric, Error, Extraction, Goal, NetSummary, Options, Refinement,
    RefinementReport, Solve, ValueChange,
};
use pex::resistance::Point;
use pex::stackup::{ConductorLayer, DielectricLayer, Stackup};

fn dbu(um: f64) -> i64 {
    (um * 1000.0).round() as i64
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point> {
    [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        .map(|(x, y)| Point::new(dbu(x), dbu(y)))
        .to_vec()
}

fn conductor(name: &str, gds_layer: u32, z: f64, thickness: f64) -> ConductorLayer {
    ConductorLayer {
        name: name.into(),
        gds_layer,
        gds_datatype: 20,
        z_bottom_um: z,
        thickness_um: thickness,
        sheet_resistance_ohm_per_sq: 0.1,
        etch_bias_um: 0.0,
        tc1_per_k: None,
        tc2_per_k2: None,
    }
}

fn stackup() -> Stackup {
    Stackup {
        dielectrics: vec![],
        conductors: vec![conductor("M1", 68, 0.5, 0.3)],
        vias: vec![],
        reference_temperature_c: None,
    }
}

fn shape(layer: &str, net: &str, outline: Vec<Point>) -> Shape {
    Shape {
        layer: layer.into(),
        floating: false,
        net: Some(net.into()),
        outline,
        holes: vec![],
    }
}

fn port(name: &str, layer: &str, x: f64, y: f64, side: f64) -> Pin {
    Pin {
        name: name.into(),
        kind: PinKind::Port,
        direction: Direction::InOut,
        layer: layer.into(),
        min: Point::new(dbu(x), dbu(y)),
        max: Point::new(dbu(x + side), dbu(y + side)),
    }
}

/// Two L-shaped coupled nets `a` and `b` with two pins each, and a short
/// line `c` with one pin far enough from `a` for its coupling to be small.
fn three_nets() -> Layout {
    Layout {
        dbu_um: 0.001,
        shapes: vec![
            shape("M1", "a", rect(0.0, 0.0, 8.0, 1.0)),
            shape("M1", "a", rect(7.0, 1.0, 8.0, 5.0)),
            shape("M1", "b", rect(0.0, 2.0, 6.0, 3.0)),
            shape("M1", "c", rect(0.0, 14.0, 2.0, 15.0)),
        ],
        cuts: vec![],
        pins: vec![
            port("a0", "M1", 0.0, 0.25, 0.5),
            port("a1", "M1", 7.25, 4.25, 0.5),
            port("b0", "M1", 0.0, 2.25, 0.5),
            port("b1", "M1", 5.25, 2.25, 0.5),
            port("c0", "M1", 0.0, 14.25, 0.5),
        ],
    }
}

fn dielectric() -> Dielectric {
    Dielectric::Homogeneous(Medium {
        epsilon_r: 3.9,
        boundary: Boundary::GroundPlane { z_um: 0.0 },
    })
}

/// Thin sheets at the unrefined mesh.
fn thin() -> Options {
    Options {
        surface: SurfaceConvention::ThinSheet,
        ..Options::default()
    }
}

fn meshes(count: u32) -> Refinement {
    Refinement::new(Goal::Meshes(count))
}

fn target(change: f64, max_panels: usize) -> Refinement {
    Refinement::new(Goal::Target { change, max_panels })
}

fn run(options: &Options, refinement: &Refinement) -> Result<Extraction, Error> {
    refine(
        &three_nets(),
        &stackup(),
        &dielectric(),
        options,
        refinement,
    )
}

fn plain(options: &Options) -> Extraction {
    extract(&three_nets(), &stackup(), &dielectric(), options).unwrap()
}

fn report(extraction: &Extraction) -> &RefinementReport {
    extraction.summary.refinement.as_ref().expect("a report")
}

fn net<'a>(extraction: &'a Extraction, name: &str) -> &'a NetSummary {
    extraction
        .summary
        .nets
        .iter()
        .find(|net| net.name == name)
        .expect("the net")
}

fn assert_values(value: &ValueChange, coarse: f64, fine: f64) {
    assert_eq!((value.coarse, value.fine), (coarse, fine));
    assert_eq!(value.change, ((fine - coarse) / fine).abs());
}

/// The report of `refined` holds the values of the two separate extractions.
fn assert_report_of(refined: &Extraction, coarse: &Extraction, fine: &Extraction) {
    // The finest mesh gives the summary and the files.
    assert_eq!(refined.network, fine.network);
    assert_eq!(refined.summary.nets, fine.summary.nets);
    assert_eq!(refined.spef().unwrap(), fine.spef().unwrap());
    assert_eq!(refined.spice("x").unwrap(), fine.spice("x").unwrap());
    let report = report(refined);
    let small = report.small_coupling_fraction;
    assert_eq!(report.nets.len(), fine.summary.nets.len());
    let mut largest = 0.0f64;
    for change in &report.nets {
        let (before, after) = (net(coarse, &change.name), net(fine, &change.name));
        let total = after.ground_capacitance_f + after.coupling_capacitance_f.values().sum::<f64>();
        assert_values(
            &change.ground_capacitance_f,
            before.ground_capacitance_f,
            after.ground_capacitance_f,
        );
        largest = largest.max(change.ground_capacitance_f.change);
        for (to, coupling) in &after.coupling_capacitance_f {
            let previous = before
                .coupling_capacitance_f
                .get(to)
                .copied()
                .unwrap_or(0.0);
            if previous.max(*coupling) < small * total {
                assert!(!change.coupling_capacitance_f.contains_key(to), "{to}");
                let group = change.small_couplings.as_ref().expect("a group");
                assert!(group.nets.contains(to));
                largest = largest.max(group.largest_change_of_total);
            } else {
                assert_values(&change.coupling_capacitance_f[to], previous, *coupling);
                largest = largest.max(change.coupling_capacitance_f[to].change);
            }
        }
        assert_eq!(change.resistance_ohm.len(), after.resistance_ohm.len());
        for ((value, before), after) in change
            .resistance_ohm
            .iter()
            .zip(&before.resistance_ohm)
            .zip(&after.resistance_ohm)
        {
            assert_eq!((&value.a, &value.b), (&after.a, &after.b));
            assert_values(&value.ohm, before.ohm, after.ohm);
            largest = largest.max(value.ohm.change);
        }
    }
    assert_eq!(report.largest_change, largest);
}

#[test]
fn the_changes_are_those_of_separate_extractions() {
    let mut options = thin();
    options.panels.max_edge_um = 1.0;
    options.sheets.max_cell = 500.0;
    let refined = run(&options, &meshes(2)).unwrap();
    let at = |halvings| {
        plain(&Options {
            halvings,
            ..options.clone()
        })
    };
    assert_report_of(&refined, &at(1), &at(2));
    let report = report(&refined);
    let levels: Vec<_> = report
        .levels
        .iter()
        .map(|l| (l.halvings, l.solve))
        .collect();
    assert_eq!(levels, [(0, "dense"), (1, "dense"), (2, "dense")]);
    assert_eq!(report.levels[0].panels, at(0).summary.panels);
    assert!(report.halo.is_none() && report.target.is_none());
    // Each quantity has a worst net; `c`, with one pin, has no resistance.
    let worst = &report.worst;
    let worst_resistance = worst.resistance.as_ref().unwrap();
    let largest = report
        .nets
        .iter()
        .flat_map(|net| &net.resistance_ohm)
        .fold(0.0, |m: f64, r| m.max(r.ohm.change));
    assert_eq!(worst_resistance.change, largest);
    assert!(largest > 0.0 && worst_resistance.net != "c");
    assert!(worst.ground_capacitance.as_ref().unwrap().change > 0.0);
    assert!(worst.coupling_capacitance.as_ref().unwrap().change > 0.0);
    let c = report.nets.iter().find(|net| net.name == "c").unwrap();
    assert!(c.resistance_ohm.is_empty());
}

#[test]
fn a_small_coupling_is_grouped_under_the_printed_fraction() {
    let mut options = thin();
    options.panels.max_edge_um = 1.0;
    let refined = run(&options, &meshes(1)).unwrap();
    let report = report(&refined);
    assert_eq!(report.small_coupling_fraction, 0.01);
    let a = report.nets.iter().find(|net| net.name == "a").unwrap();
    let group = a.small_couplings.as_ref().expect("`c` is far from `a`");
    assert_eq!(group.nets, ["c"]);
    assert!(!a.coupling_capacitance_f.contains_key("c"));
    assert!(a.coupling_capacitance_f.contains_key("b"));
    assert!(group.largest_change_of_total < 0.01);
    assert!(report.worst.small_coupling.is_some());
    let json = refined.json().unwrap();
    assert!(json.contains("\"small_coupling_fraction\": 0.01"), "{json}");
    // A fraction of zero groups nothing.
    let mut every = meshes(1);
    every.small_coupling = 0.0;
    let refined = run(&options, &every).unwrap();
    let nets = &refined.summary.refinement.as_ref().unwrap().nets;
    assert!(nets.iter().all(|net| net.small_couplings.is_none()));
}

/// The default mesh leaves every trapezoid and base interval whole, and a
/// limit above every length cuts nothing when halved: each step still cuts
/// every cell.
#[test]
fn a_finer_mesh_is_finer_whatever_the_limits() {
    let mut loose = thin();
    loose.panels.max_edge_um = 1000.0;
    loose.sheets.max_cell = 1e9;
    // Thick surfaces at the default mesh, on one net: the join refuses the
    // three nets of the other cases there.
    let mut one = three_nets();
    one.shapes.truncate(2);
    one.pins.truncate(2);
    for options in [Options::default(), thin(), loose] {
        let refined = refine(&one, &stackup(), &dielectric(), &options, &meshes(2)).unwrap();
        for pair in report(&refined).levels.windows(2) {
            assert!(pair[1].panels > pair[0].panels, "{pair:?}");
            assert!(pair[1].cells > pair[0].cells, "{pair:?}");
            assert!(pair[1].largest_change.unwrap() > 0.0);
        }
    }
}

#[test]
fn a_target_is_met_on_the_dense_path() {
    let options = thin();
    let refined = run(&options, &target(0.05, 8192)).unwrap();
    let report = report(&refined);
    assert_eq!(report.target, Some(0.05));
    assert!(report.largest_change <= 0.05);
    assert_eq!(refined.summary.solve, Solve::Dense);
    assert!(report.halo.is_none());
    // It stopped at the first mesh that met the target.
    let changes: Vec<f64> = report
        .levels
        .iter()
        .filter_map(|level| level.largest_change)
        .collect();
    assert!(changes[..changes.len() - 1].iter().all(|&c| c > 0.05));
}

#[test]
fn a_target_is_met_on_the_windowed_path_with_the_halo_apart() {
    let mut options = thin();
    options.windowed = true;
    options.windows.halo_um = 3.0;
    options.windows.section_um = 4.0;
    let refined = run(&options, &target(0.05, 8192)).unwrap();
    let found = report(&refined);
    assert!(found.largest_change <= 0.05);
    let halo = found.halo.as_ref().expect("the halo line");
    assert_eq!((halo.halo_um, halo.complete), (3.0, false));
    assert!(halo.error.starts_with("not measured"));
    assert!(found.levels.iter().all(|level| level.solve == "windowed"));
    let last = found.levels.last().unwrap().halvings;
    let at = |halvings| {
        plain(&Options {
            halvings,
            ..options.clone()
        })
    };
    assert_report_of(&refined, &at(last - 1), &at(last));
    assert!(refined.json().unwrap().contains("\"halo\": {"));
}

/// A 10 µm square on one net with one pin.
fn square() -> Layout {
    Layout {
        dbu_um: 0.001,
        shapes: vec![shape("M1", "q", rect(0.0, 0.0, 10.0, 10.0))],
        cuts: vec![],
        pins: vec![port("a", "M1", 0.5, 0.5, 1.0)],
    }
}

fn refine_square(options: &Options, refinement: &Refinement) -> Result<Extraction, Error> {
    refine(&square(), &stackup(), &dielectric(), options, refinement)
}

/// When a finer mesh is above the dense limit, the one before it is solved
/// windowed too, so that no change mixes the two paths; the change measured
/// densely keeps its own levels.
#[test]
fn a_change_across_the_dense_limit_compares_one_path() {
    let mut options = thin();
    options.panels.max_edge_um = 0.4;
    options.windows.halo_um = 0.2;
    options.windows.section_um = 1.0;
    let at = |halvings, windowed| {
        let options = Options {
            halvings,
            windowed,
            ..options.clone()
        };
        extract(&square(), &stackup(), &dielectric(), &options).unwrap()
    };
    let dense = refine_square(&options, &meshes(1)).unwrap();
    let refined = refine_square(&options, &meshes(2)).unwrap();
    assert_report_of(&refined, &at(1, true), &at(2, false));
    let levels = &report(&refined).levels;
    let solved: Vec<_> = levels
        .iter()
        .map(|l| (l.halvings, l.panels, l.solve))
        .collect();
    assert_eq!(
        solved,
        [
            (0, 625, "dense"),
            (1, 2500, "dense"),
            (1, 2500, "windowed"),
            (2, 10_000, "windowed"),
        ]
    );
    assert_eq!(levels[..2], report(&dense).levels[..]);
    assert_eq!(levels[2].largest_change, None);
    assert_eq!(
        levels[3].largest_change,
        Some(report(&refined).largest_change)
    );
}

/// Every panel, graded ones too, is cut in two along each axis.
#[test]
fn a_finer_mesh_bisects_the_graded_panels() {
    for surface in [SurfaceConvention::ThinSheet, Options::default().surface] {
        let mut options = Options {
            surface,
            ..Options::default()
        };
        options.panels.edge_grading = 2;
        let refined = refine_square(&options, &meshes(2)).unwrap();
        let panels: Vec<_> = report(&refined).levels.iter().map(|l| l.panels).collect();
        assert_eq!(panels[1..], [4 * panels[0], 16 * panels[0]], "{surface:?}");
    }
}

/// The limit is that of the panels the mesh would have, found before they
/// are made: here on a sloped outline, where the mesher's bound is above it.
#[test]
fn the_panel_limit_is_exact_and_comes_before_the_mesh() {
    let mut fine = thin();
    fine.panels.max_edge_um = 0.004;
    // 6 250 000 panels: more than any mesh may hold.
    assert!(matches!(
        refine_square(&fine, &target(0.1, 16)),
        Err(Error::NotConverged {
            change: None,
            panels: 6_250_000,
            ..
        })
    ));

    let mut layout = square();
    layout.shapes[0].outline = [(0.0, 0.0), (10.0, 0.0), (0.0, 10.0)]
        .map(|(x, y)| Point::new(dbu(x), dbu(y)))
        .to_vec();
    let mut options = thin();
    options.panels.max_edge_um = 1.0;
    options.panels.edge_grading = 2;
    let panels = |halvings| {
        let options = Options {
            halvings,
            ..options.clone()
        };
        let found = extract(&layout, &stackup(), &dielectric(), &options).unwrap();
        found.summary.panels
    };
    let [first, second] = [panels(0), panels(1)];
    let limited = |limit| {
        refine(
            &layout,
            &stackup(),
            &dielectric(),
            &options,
            &target(1e-12, limit),
        )
    };
    assert!(matches!(
        limited(first - 1),
        Err(Error::NotConverged { change: None, panels, .. }) if panels == first
    ));
    assert!(matches!(
        limited(second - 1),
        Err(Error::NotConverged { change: None, panels, .. }) if panels == second
    ));
    assert!(matches!(
        limited(second),
        Err(Error::NotConverged { change: Some(_), panels, .. }) if panels > second
    ));
}

/// A layout with nothing extracted meets no target.
#[test]
fn nothing_to_compare_is_an_error() {
    let empty = Layout {
        dbu_um: 0.001,
        shapes: vec![],
        cuts: vec![],
        pins: vec![],
    };
    let mut unpinned = three_nets();
    unpinned.pins.clear();
    for layout in [empty, unpinned] {
        for refinement in [meshes(1), target(1e-12, 8192)] {
            let found = refine(&layout, &stackup(), &dielectric(), &thin(), &refinement);
            assert_eq!(found, Err(Error::NothingToCompare));
        }
    }
}

#[test]
fn an_unmet_target_and_the_wrong_refinements_are_typed_errors() {
    let options = thin();
    let Err(Error::NotConverged {
        target: asked,
        change: Some(change),
        panels,
        max_panels,
    }) = run(&options, &target(1e-12, 500))
    else {
        panic!("not converged");
    };
    assert_eq!((asked, max_panels), (1e-12, 500));
    assert!(change > 1e-12 && panels > 500);
    // A limit below the first mesh solves nothing.
    assert!(matches!(
        run(&options, &target(0.1, 1)),
        Err(Error::NotConverged { change: None, .. })
    ));
    for wrong in [meshes(0), target(0.0, 500), target(f64::NAN, 500)] {
        assert_eq!(run(&options, &wrong), Err(Error::InvalidRefinement));
    }
    // A finer mesh that cannot be extracted is named.
    let mut windowed = thin();
    windowed.windowed = true;
    windowed.windows.halo_um = f64::INFINITY;
    windowed.windows.section_um = f64::INFINITY;
    let Err(Error::FinerMesh { halvings, error }) = run(&windowed, &meshes(8)) else {
        panic!("a window above the dense limit");
    };
    assert!(halvings > 0);
    assert!(matches!(*error, Error::WindowTooLarge { .. }), "{error}");
}

struct Directory(PathBuf);

impl Directory {
    fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!("pex-refine-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&path);
        fs::create_dir_all(&path).unwrap();
        let layout = r#"{ "dbu_um": 0.001, "shapes": [
  { "layer": "M1", "net": "a", "outline": [[0,0],[8000,0],[8000,1000],[0,1000]] },
  { "layer": "M1", "net": "b", "outline": [[0,2000],[8000,2000],[8000,3000],[0,3000]] } ],
  "cuts": [], "pins": [
  { "name": "a0", "kind": "port", "direction": "inout", "layer": "M1", "min": [0,0], "max": [500,500] },
  { "name": "a1", "kind": "port", "direction": "inout", "layer": "M1", "min": [7500,0], "max": [8000,500] },
  { "name": "b0", "kind": "port", "direction": "inout", "layer": "M1", "min": [0,2000], "max": [500,2500] } ] }"#;
        fs::write(path.join("layout.json"), layout).unwrap();
        fs::write(
            path.join("stackup.json"),
            serde_json::to_string(&serde_json::json!({
                "dielectrics": [],
                "conductors": [{ "name": "M1", "gds_layer": 68, "gds_datatype": 20,
                    "z_bottom_um": 0.5, "thickness_um": 0.3,
                    "sheet_resistance_ohm_per_sq": 0.1, "etch_bias_um": 0.0 }],
                "vias": []
            }))
            .unwrap(),
        )
        .unwrap();
        Self(path)
    }

    fn pex(&self, more: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_pex"))
            .current_dir(&self.0)
            .args([
                "--layout",
                "layout.json",
                "--stackup",
                "stackup.json",
                "--epsilon-r",
                "3.9",
                "--ground-plane",
                "0",
                "--thin",
            ])
            .args(more)
            .output()
            .unwrap()
    }

    fn files(&self) -> BTreeMap<String, String> {
        fs::read_dir(&self.0)
            .unwrap()
            .map(|entry| {
                let entry = entry.unwrap();
                let name = entry.file_name().to_string_lossy().into_owned();
                (name, fs::read_to_string(entry.path()).unwrap())
            })
            .collect()
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const OUTPUTS: [&str; 6] = [
    "--spef",
    "out.spef",
    "--spice",
    "out.spice",
    "--json",
    "out.json",
];

#[test]
fn the_command_writes_the_finest_files_or_none() {
    let dir = Directory::new("command");
    let with = |more: &[&str]| {
        let mut args = OUTPUTS.to_vec();
        args.extend(more);
        dir.pex(&args)
    };
    let stderr = |output: &Output| String::from_utf8_lossy(&output.stderr).into_owned();
    let plain = with(&[]);
    assert!(plain.status.success(), "{}", stderr(&plain));
    let before = dir.files();
    assert!(!before["out.json"].contains("refinement"));

    // A target out of reach: exit 1, and every file as it was.
    let unmet = with(&["--refine-target", "1e-12", "--max-panels", "300"]);
    assert_eq!(unmet.status.code(), Some(1));
    assert!(
        stderr(&unmet).contains("the refinement target 0.000000000001 was not met"),
        "{}",
        stderr(&unmet)
    );
    assert_eq!(dir.files(), before);

    for wrong in [
        &["--refine", "0"][..],
        &["--refine", "1", "--refine-target", "0.1"],
        &["--refine-target", "-1"],
        &["--max-panels", "10"],
    ] {
        assert_eq!(with(wrong).status.code(), Some(2), "{wrong:?}");
    }
    assert_eq!(
        dir.pex(&["--spef", "x", "--refine", "1"]).status.code(),
        Some(2)
    );
    assert_eq!(dir.files(), before);

    // With no net to compare, no target is met and nothing is written.
    fs::write(dir.0.join("layout.json"), r#"{ "dbu_um": 0.001 }"#).unwrap();
    let before_empty = dir.files();
    let empty = with(&["--refine-target", "1e-12"]);
    assert_eq!(empty.status.code(), Some(1), "{}", stderr(&empty));
    assert!(stderr(&empty).contains("nothing to compare"));
    assert_eq!(dir.files(), before_empty);
    fs::write(dir.0.join("layout.json"), &before["layout.json"]).unwrap();

    let refined = with(&["--refine", "1"]);
    assert!(refined.status.success(), "{}", stderr(&refined));
    let after = dir.files();
    assert!(after["out.json"].contains("\"refinement\": {"));
    assert_ne!(after["out.spef"], before["out.spef"]);
    assert_ne!(after["out.spice"], before["out.spice"]);
}

/// The values of one benchmark mesh and the next.
struct Row {
    panels: [usize; 2],
    reported: f64,
    values: [f64; 2],
}

fn print(case: &str, mesh: &str, reference: f64, rows: &[(u32, Row)]) -> Vec<(f64, f64)> {
    rows.iter()
        .map(|(finer, row)| {
            let error = ((row.values[1] - reference) / reference).abs();
            let own = ((row.values[1] - row.values[0]) / row.values[1]).abs();
            eprintln!(
                "{case}, {mesh}, --refine {finer}: panels {:?}, value {:.4} -> {:.4}, \
                 reference {reference:.4}, reported change {:.3e}, change of the value \
                 {own:.3e}, error {error:.3e}",
                row.panels, row.values[0], row.values[1], row.reported
            );
            (own, error)
        })
        .collect()
}

/// Two thin plates, one port each, in an open uniform dielectric.
#[test]
fn benchmarks_parallel_plates_change_and_error() {
    let cases = suite().unwrap();
    let case = cases.iter().find(|c| c.id == "parallel-plates").unwrap();
    let Inputs::Plates {
        width_um,
        length_um,
        gap_um,
        epsilon_r,
    } = case.inputs
    else {
        panic!("plates")
    };
    let reference = case
        .expected
        .iter()
        .find(|r| r.quantity == "finite_capacitance")
        .unwrap()
        .value;
    let layout = Layout {
        dbu_um: 0.001,
        shapes: ["LOW", "HIGH"]
            .map(|name| shape(name, name, rect(0.0, 0.0, width_um, length_um)))
            .to_vec(),
        cuts: vec![],
        pins: ["LOW", "HIGH"]
            .map(|name| port(&name.to_lowercase(), name, 0.0, 0.0, 1.0))
            .to_vec(),
    };
    let stackup = Stackup {
        conductors: vec![
            conductor("LOW", 1, -0.05, 0.1),
            conductor("HIGH", 2, gap_um - 0.05, 0.1),
        ],
        ..stackup()
    };
    let medium = Dielectric::Homogeneous(Medium {
        epsilon_r,
        boundary: Boundary::Open,
    });
    // The differential capacitance in fF of two nets' values.
    let differential = |ground: [f64; 2], coupling: f64| {
        (coupling + ground[0] * ground[1] / (ground[0] + ground[1])) * 1e15
    };
    for grading in [0, 4] {
        let mut options = thin();
        options.panels.max_edge_um = 6.0;
        options.panels.edge_grading = grading;
        let rows: Vec<(u32, Row)> = [1, 2]
            .map(|finer| {
                let found = refine(&layout, &stackup, &medium, &options, &meshes(finer)).unwrap();
                let report = report(&found);
                let [a, b] = [&report.nets[0], &report.nets[1]];
                let coupling = a.coupling_capacitance_f.values().next().unwrap();
                let (ga, gb) = (a.ground_capacitance_f, b.ground_capacitance_f);
                let levels = &report.levels[report.levels.len() - 2..];
                let row = Row {
                    panels: [levels[0].panels, levels[1].panels],
                    reported: report.largest_change,
                    values: [
                        differential([ga.coarse, gb.coarse], coupling.coarse),
                        differential([ga.fine, gb.fine], coupling.fine),
                    ],
                };
                eprintln!("plates worst, grading {grading}: {:?}", report.worst);
                (finer, row)
            })
            .into();
        let mesh = format!("--max-edge 6 --edge-grading {grading}");
        // The capacitance between the plates changes by less than it is
        // off; the largest change of the report is that of an entry.
        for (change, error) in print(&case.id, &mesh, reference, &rows) {
            assert!(change < error, "{change} {error}");
        }
    }
}

/// The two strips on their substrate with air above, over a ground plane,
/// per unit length: the difference of strips of 8 and 16 widths.
#[test]
fn benchmarks_coupled_strips_change_and_error() {
    let cases = suite().unwrap();
    let case = cases.iter().find(|c| c.id == "coupled-strips").unwrap();
    let Inputs::CoupledStrips {
        width_and_height_um: width,
        gap_um: gap,
        epsilon_r,
    } = case.inputs
    else {
        panic!("strips")
    };
    let reference = |quantity: &str| {
        let found = case.expected.iter().find(|r| r.quantity == quantity);
        found.unwrap().value
    };
    // A sheet of the conductor at mid-height `width`, on the substrate.
    let stackup = Stackup {
        dielectrics: vec![DielectricLayer {
            z_bottom_um: 0.0,
            thickness_um: width,
            epsilon_r,
            conductivity_s_per_m: 0.0,
            loss_tangent: 0.0,
        }],
        conductors: vec![conductor("M1", 1, width - 0.5, 1.0)],
        vias: vec![],
        reference_temperature_c: None,
    };
    let medium =
        Dielectric::Stratified(StratifiedMedium::new(&stackup, 1.0, Backside::Ground).unwrap());
    let strips = |length: f64| Layout {
        dbu_um: 0.001,
        shapes: vec![
            shape("M1", "left", rect(0.0, 0.0, length, width)),
            shape(
                "M1",
                "right",
                rect(0.0, width + gap, length, 2.0 * width + gap),
            ),
        ],
        cuts: vec![],
        pins: vec![
            port("l", "M1", 0.0, 0.0, 100.0),
            port("r", "M1", 0.0, width + gap, 100.0),
        ],
    };
    for grading in [0, 2] {
        let mut options = thin();
        options.panels.max_edge_um = width / 2.0;
        options.panels.edge_grading = grading;
        let [short, long] = [8.0, 16.0].map(|widths| {
            let layout = strips(widths * width);
            refine(&layout, &stackup, &medium, &options, &meshes(1)).unwrap()
        });
        let (short, long) = (report(&short), report(&long));
        let row = |quantity: &str| {
            let of = |report: &RefinementReport| {
                let net = &report.nets[0];
                let coupling = net.coupling_capacitance_f["right"];
                match quantity {
                    "self_per_length" => [
                        net.ground_capacitance_f.coarse + coupling.coarse,
                        net.ground_capacitance_f.fine + coupling.fine,
                    ],
                    _ => [coupling.coarse, coupling.fine],
                }
            };
            let (short_c, long_c) = (of(short), of(long));
            let per_length = |k: usize| (long_c[k] - short_c[k]) * 1e12 / (8.0 * width * 1e-6);
            Row {
                panels: [long.levels[0].panels, long.levels[1].panels],
                reported: long.largest_change,
                values: [per_length(0), per_length(1)],
            }
        };
        let mesh = format!("--max-edge 250 --edge-grading {grading}");
        for quantity in ["self_per_length", "mutual_per_length"] {
            let name = format!("{} {quantity}", case.id);
            let (change, error) =
                print(&name, &mesh, reference(quantity), &[(1, row(quantity))])[0];
            // Ungraded, the coupling changes by a little more than it is
            // off; every other value changes by less.
            if grading == 0 && quantity == "mutual_per_length" {
                assert!(change > error && change < 1.05 * error, "{change} {error}");
            } else {
                assert!(change < error, "{change} {error}");
            }
        }
    }
}
