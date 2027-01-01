//! Acceptance tests for process corners, `pex::stackup::corner`, and for
//! `--corners` and `--corner` of the `pex` command. Every number is
//! invented. Lengths are micrometres in a database unit of 1 nm.

use std::fs;
use std::path::PathBuf;
use std::process::Command;

use pex::capacitance::{Backside, StratifiedMedium};
use pex::stackup::corner::{CornerError, Corners};
use pex::stackup::Stackup;
use serde_json::Value;

/// The vacuum permittivity in farads per metre.
const EPSILON_0: f64 = 8.854_187_812_8e-12;

// The fixtures.

/// Three contiguous slabs, to 0.5, 1.5 and 2.5 µm, with `LOW` inside the
/// first, `M1` at the bottom of the second, `MID` half way up it and `M2`
/// in the third.
const STACKUP: &str = r#"
reference_temperature_c = 25.0

[[dielectrics]]
z_bottom_um = 0.0
thickness_um = 0.5
epsilon_r = 4.0

[[dielectrics]]
z_bottom_um = 0.5
thickness_um = 1.0
epsilon_r = 3.0

[[dielectrics]]
z_bottom_um = 1.5
thickness_um = 1.0
epsilon_r = 3.5

[[conductors]]
name = "LOW"
gds_layer = 1
gds_datatype = 0
z_bottom_um = 0.1
thickness_um = 0.2
sheet_resistance_ohm_per_sq = 10.0
etch_bias_um = 0.0

[[conductors]]
name = "M1"
gds_layer = 2
gds_datatype = 0
z_bottom_um = 0.5
thickness_um = 0.2
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = 0.0
tc1 = 0.003

[[conductors]]
name = "MID"
gds_layer = 3
gds_datatype = 0
z_bottom_um = 1.0
thickness_um = 0.2
sheet_resistance_ohm_per_sq = 0.2
etch_bias_um = 0.0

[[conductors]]
name = "M2"
gds_layer = 4
gds_datatype = 0
z_bottom_um = 1.7
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 0.05
etch_bias_um = 0.0

[[vias]]
lower = "M1"
upper = "M2"
resistance_per_cut_ohm = 2.0
cut_width_um = 0.2
"#;

/// Two lines on `M1`, 10 by 1 µm, a port at either end of each.
const LINES: &str = r#"{ "dbu_um": 0.001,
  "shapes": [
    { "layer": "M1", "net": "a", "outline": [[0, 0], [10000, 0], [10000, 1000], [0, 1000]] },
    { "layer": "M1", "net": "b", "outline": [[0, 1500], [10000, 1500], [10000, 2500], [0, 2500]] }
  ],
  "cuts": [],
  "pins": [
    { "name": "a0", "kind": "port", "direction": "inout", "layer": "M1", "min": [0, 0], "max": [1000, 1000] },
    { "name": "a1", "kind": "port", "direction": "inout", "layer": "M1", "min": [9000, 0], "max": [10000, 1000] },
    { "name": "b0", "kind": "port", "direction": "inout", "layer": "M1", "min": [0, 1500], "max": [1000, 2500] },
    { "name": "b1", "kind": "port", "direction": "inout", "layer": "M1", "min": [9000, 1500], "max": [10000, 2500] }
  ]
}"#;

const CORNERS: &str = r#"
[[corners]]
name = "typical"

[[corners]]
name = "cworst"

[[corners.dielectrics]]
index = 0
thickness_um = 0.4

[[corners.dielectrics]]
index = 1
thickness_scale = 1.2
epsilon_r_scale = 1.1

[[corners.conductors]]
layer = "M1"
thickness_scale = 1.5
sheet_resistance_ohm_per_sq = 0.2

[[corners]]
name = "rbest"

[[corners.conductors]]
layer = "M1"
sheet_resistance_scale = 0.8

[[corners.vias]]
lower = "M1"
upper = "M2"
resistance_per_cut_scale = 0.5
"#;

fn stackup() -> Stackup {
    Stackup::from_toml(STACKUP).unwrap()
}

fn at(corners: &str, name: &str) -> Result<Stackup, CornerError> {
    Corners::from_toml(corners)?.get(name)?.apply(&stackup())
}

fn near(actual: f64, expected: f64, relative: f64) {
    assert!(
        (actual - expected).abs() <= relative * expected.abs(),
        "{actual} is not within {relative} of {expected}"
    );
}

/// A directory for one test, holding the fixtures, removed when dropped.
struct Directory(PathBuf);

impl Directory {
    fn new(test: &str) -> Self {
        let path = std::env::temp_dir().join(format!("pex-corner-{}-{test}", std::process::id()));
        fs::create_dir_all(&path).unwrap();
        let directory = Self(path);
        directory.write("stackup.toml", STACKUP);
        directory.write("corners.toml", CORNERS);
        directory.write("lines.json", LINES);
        directory
    }

    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }

    fn read(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name)).unwrap()
    }

    /// Runs the command on `layout` with `extra` options and returns its
    /// exit code and its standard error.
    fn pex(&self, layout: &str, stackup: &str, extra: &[&str]) -> (i32, String) {
        let output = Command::new(env!("CARGO_BIN_EXE_pex"))
            .args(["--layout", layout, "--stackup", stackup])
            .args(["--max-cell", "1000", "--thin"])
            .args(extra)
            .current_dir(&self.0)
            .output()
            .unwrap();
        (
            output.status.code().unwrap(),
            String::from_utf8_lossy(&output.stderr).into_owned(),
        )
    }

    /// The JSON summary of a run that is to succeed.
    fn summary(&self, layout: &str, stackup: &str, extra: &[&str]) -> Value {
        let mut args = vec!["--json", "out.json"];
        args.extend_from_slice(extra);
        let (code, error) = self.pex(layout, stackup, &args);
        assert_eq!(code, 0, "{error}");
        serde_json::from_str(&self.read("out.json")).unwrap()
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn corner(name: &str) -> [&str; 4] {
    ["--corners", "corners.toml", "--corner", name]
}

// The movement rule.

#[test]
fn a_thickness_moves_what_is_above_it_and_the_stack_stays_contiguous() {
    // The first slab 0.4 for 0.5 µm and the second 1.2 for 1.0 µm.
    let moved = at(CORNERS, "cworst").unwrap();
    let slabs: Vec<_> = moved
        .dielectrics
        .iter()
        .map(|slab| (slab.z_bottom_um, slab.thickness_um))
        .collect();
    for ((bottom, thickness), (expected, thick)) in
        slabs.iter().zip([(0.0, 0.4), (0.4, 1.2), (1.6, 1.0)])
    {
        assert!((bottom - expected).abs() < 1e-12, "{slabs:?}");
        assert!((thickness - thick).abs() < 1e-12, "{slabs:?}");
    }
    for pair in slabs.windows(2) {
        assert!((pair[0].0 + pair[0].1 - pair[1].0).abs() < 1e-12);
    }
    StratifiedMedium::new(&moved, 1.0, Backside::Ground).unwrap();

    // LOW keeps its fraction of the first slab, 0.1 · 0.4 / 0.5; M1 is on
    // the face, which moves by −0.1; MID is half way up the second slab,
    // 0.4 + 0.6; M2 is above both, 1.7 − 0.1 + 0.2.
    for (layer, (z, thickness)) in
        moved
            .conductors
            .iter()
            .zip([(0.08, 0.2), (0.4, 0.3), (1.0, 0.2), (1.8, 0.3)])
    {
        near(layer.z_bottom_um, z, 1e-12);
        // Only M1, which the corner names, changes its thickness.
        near(layer.thickness_um, thickness, 1e-12);
    }
    near(moved.dielectrics[1].epsilon_r, 3.3, 1e-12);
    assert_eq!(moved.conductors[1].sheet_resistance_ohm_per_sq, 0.2);
}

#[test]
fn the_command_preserves_shared_slab_faces_when_a_corner_moves_them_near_zero() {
    // The upper two slabs are listed out of height order. Moving them down
    // by 70 µm exposes the rounding difference between 70.15 - 70 and 0.15.
    let nominal = r#"
vias = []

[[dielectrics]]
z_bottom_um = -630.0
thickness_um = 700.0
epsilon_r = 4.0

[[dielectrics]]
z_bottom_um = 70.15
thickness_um = 1.0
epsilon_r = 3.5

[[dielectrics]]
z_bottom_um = 70.0
thickness_um = 0.15
epsilon_r = 3.0

[[conductors]]
name = "M1"
gds_layer = 2
gds_datatype = 0
z_bottom_um = 70.0
thickness_um = 0.02
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = 0.0

[[conductors]]
name = "M2"
gds_layer = 4
gds_datatype = 0
z_bottom_um = 70.15
thickness_um = 0.03
sheet_resistance_ohm_per_sq = 0.05
etch_bias_um = 0.0
"#;
    let corners = r#"
[[corners]]
name = "shifted"
[[corners.dielectrics]]
index = 0
thickness_scale = 0.9
"#;
    let by_hand = nominal
        .replace("thickness_um = 700.0", "thickness_um = 630.0")
        .replace("z_bottom_um = 70.15", "z_bottom_um = 0.15")
        .replace("z_bottom_um = 70.0", "z_bottom_um = 0.0");
    let directory = Directory::new("shared-faces");
    directory.write("shift-stackup.toml", nominal);
    directory.write("corners.toml", corners);
    directory.write("by-hand.toml", &by_hand);
    let mut layout: Value = serde_json::from_str(LINES).unwrap();
    layout["shapes"][1]["layer"] = "M2".into();
    for i in [2, 3] {
        layout["pins"][i]["layer"] = "M2".into();
    }
    directory.write("lines.json", &layout.to_string());
    let written = directory.summary("lines.json", "by-hand.toml", &["--stratified"]);
    let mut args = vec!["--stratified"];
    args.extend(corner("shifted"));
    let moved = directory.summary("lines.json", "shift-stackup.toml", &args);
    assert_eq!(moved["corner"], "shifted");
    assert_eq!(moved["nets"], written["nets"]);

    let stackup = Stackup::from_toml(nominal).unwrap();
    let expected = Stackup::from_toml(&by_hand).unwrap();
    let corners = Corners::from_toml(corners).unwrap();
    let moved = corners.get("shifted").unwrap().apply(&stackup).unwrap();
    assert_eq!(moved, expected);
}

#[test]
fn a_move_keeps_a_gap_and_either_representation_of_a_shared_face() {
    let mut nominal = stackup();
    for (slab, (bottom, thickness)) in
        nominal
            .dielectrics
            .iter_mut()
            .zip([(-1.0, 1.0), (0.1, 0.2), (0.3, 1.0)])
    {
        slab.z_bottom_um = bottom;
        slab.thickness_um = thickness;
    }
    // The first two slabs have a real 0.1 µm gap. The next pair shares a
    // face, written as the lower slab's top or the upper slab's bottom.
    nominal.conductors[1].z_bottom_um = 0.05;
    nominal.conductors[2].z_bottom_um = 0.1 + 0.2;
    nominal.conductors[3].z_bottom_um = 0.3;
    let corners = Corners::from_toml(
        "[[corners]]\nname = \"moved\"\n[[corners.dielectrics]]\nindex = 0\nthickness_um = 2.0\n",
    )
    .unwrap();
    let moved = corners.get("moved").unwrap().apply(&nominal).unwrap();
    assert_eq!(moved.dielectrics[1].z_bottom_um, 1.1);
    let shared = moved.dielectrics[1].z_bottom_um + moved.dielectrics[1].thickness_um;
    assert_eq!(moved.dielectrics[2].z_bottom_um, shared);
    assert_eq!(moved.conductors[1].z_bottom_um, 1.05);
    assert_eq!(moved.conductors[2].z_bottom_um, shared);
    assert_eq!(moved.conductors[3].z_bottom_um, shared);
}

#[test]
fn a_conductor_thickness_moves_nothing_and_an_empty_corner_changes_nothing() {
    assert_eq!(at(CORNERS, "typical").unwrap(), stackup());
    let thick = r#"
[[corners]]
name = "thick"
[[corners.conductors]]
layer = "M1"
thickness_um = 0.4
"#;
    let mut expected = stackup();
    expected.conductors[1].thickness_um = 0.4;
    assert_eq!(at(thick, "thick").unwrap(), expected);
}

#[test]
fn toml_and_json_corner_files_load_alike() {
    let toml = r#"
[[corners]]
name = "c"
[[corners.vias]]
lower = "M1"
upper = "M2"
resistance_per_cut_ohm = 3.0
"#;
    let json = r#"{"corners":[{"name":"c","vias":[
        {"lower":"M1","upper":"M2","resistance_per_cut_ohm":3.0}]}]}"#;
    assert_eq!(
        Corners::from_toml(toml).unwrap(),
        Corners::from_json(json).unwrap()
    );
}

// Errors.

#[test]
fn bad_corners_are_errors_that_name_the_corner_and_the_layer() {
    let cases = [
        (
            "conductors",
            r#"layer = "M9""#,
            "thickness_um = 1.0",
            "no conductor layer `M9`",
        ),
        (
            "vias",
            "lower = \"M2\"\nupper = \"M1\"",
            "resistance_per_cut_ohm = 1.0",
            "no via layer `M2-M1`",
        ),
        (
            "dielectrics",
            "index = 3",
            "epsilon_r = 2.0",
            "no dielectrics[3]",
        ),
        (
            "conductors",
            r#"layer = "M1""#,
            "thickness_um = 0.0",
            "`thickness_um` must be finite and > 0",
        ),
        (
            "conductors",
            r#"layer = "M1""#,
            "thickness_scale = -1.0",
            "`thickness_scale` must be",
        ),
        (
            "conductors",
            r#"layer = "M1""#,
            r#"thickness_scale = "1.2""#,
            "conductor layer `M1`: `thickness_scale` must be a number",
        ),
        (
            "conductors",
            r#"layer = "M1""#,
            "sheet_resistance_ohm_per_sq = nan",
            "got NaN",
        ),
        (
            "conductors",
            r#"layer = "M1""#,
            "sheet_resistance_scale = inf",
            "got inf",
        ),
        // Written numbers that pass, on a value that does not.
        (
            "conductors",
            r#"layer = "LOW""#,
            "sheet_resistance_scale = 1e308",
            "`sheet_resistance_ohm_per_sq` must be",
        ),
        (
            "vias",
            "lower = \"M1\"\nupper = \"M2\"",
            "resistance_per_cut_scale = 0.0",
            "via layer `M1-M2`",
        ),
        (
            "dielectrics",
            "index = 1",
            "epsilon_r = -3.0",
            "dielectrics[1]: `epsilon_r`",
        ),
        (
            "dielectrics",
            "index = 1",
            "thickness_um = 0.0",
            "dielectrics[1]: `thickness_um`",
        ),
        (
            "conductors",
            r#"layer = "M1""#,
            "thickness_um = 1.0\nthickness_scale = 1.0",
            "both given",
        ),
        ("conductors", r#"layer = "M1""#, "", "changes nothing"),
        (
            "conductors",
            r#"layer = "M1""#,
            "thicknes_um = 1.0",
            "unknown field",
        ),
    ];
    for (array, layer, change, expected) in cases {
        let text = format!("[[corners]]\nname = \"bad\"\n[[corners.{array}]]\n{layer}\n{change}\n");
        let error = at(&text, "bad").expect_err(&text).to_string();
        assert!(error.contains(expected), "{error}");
        if expected != "unknown field" {
            assert!(error.contains("`bad`"), "{error}");
        }
    }
}

#[test]
fn bad_corner_files_are_errors() {
    let entry = "[[corners.conductors]]\nlayer = \"M1\"\nthickness_um = 1.0\n";
    let twice = format!("[[corners]]\nname = \"c\"\n{entry}{entry}");
    assert!(matches!(
        Corners::from_toml(&twice),
        Err(CornerError::DuplicateLayer { .. })
    ));
    assert!(matches!(
        Corners::from_toml("[[corners]]\nname = \"c\"\n[[corners]]\nname = \"c\"\n"),
        Err(CornerError::DuplicateCorner(_))
    ));
    assert!(matches!(
        Corners::from_toml("[[corners]]\nname = \"a\\nb\"\n"),
        Err(CornerError::InvalidName(_))
    ));
    for text in [r#"{"corners":[["c"]]}"#, r#"{"corners":[],"extra":1}"#] {
        assert!(matches!(
            Corners::from_json(text),
            Err(CornerError::Parse { .. })
        ));
    }
    let unknown = at(CORNERS, "cbest").unwrap_err().to_string();
    assert!(unknown.contains("typical, cworst, rbest"), "{unknown}");
}

#[test]
fn a_present_json_override_requires_a_number() {
    let cases = [
        (
            "conductors",
            serde_json::json!({"layer": "M1", "thickness_scale": 1.2}),
            "conductor layer `M1`",
            &[
                "etch_bias_um",
                "etch_bias_delta_um",
                "sheet_resistance_ohm_per_sq",
                "sheet_resistance_scale",
                "thickness_um",
                "thickness_scale",
            ][..],
        ),
        (
            "vias",
            serde_json::json!({"lower": "M1", "upper": "M2"}),
            "via layer `M1-M2`",
            &[
                "cut_width_um",
                "cut_width_scale",
                "resistance_per_cut_ohm",
                "resistance_per_cut_scale",
            ],
        ),
        (
            "dielectrics",
            serde_json::json!({"index": 1, "thickness_um": 1.0}),
            "dielectrics[1]",
            &[
                "conductivity_s_per_m",
                "conductivity_scale",
                "epsilon_r",
                "epsilon_r_scale",
                "loss_tangent",
                "loss_tangent_scale",
                "thickness_um",
                "thickness_scale",
            ],
        ),
    ];
    for (kind, layer, label, fields) in cases {
        for &field in fields {
            for value in [
                Value::Null,
                "1.0".into(),
                true.into(),
                serde_json::json!([]),
                serde_json::json!({}),
            ] {
                let mut entry = layer.clone();
                entry[field] = value;
                let input = serde_json::json!({"corners": [{"name": "bad", kind: [entry]}]});
                let error = Corners::from_json(&input.to_string())
                    .expect_err(&input.to_string())
                    .to_string();
                assert!(error.contains("corner `bad`"), "{error}");
                assert!(error.contains(label), "{error}");
                assert!(
                    error.contains(&format!("`{field}` must be a number")),
                    "{error}"
                );
            }
        }
    }
}

#[test]
fn what_the_stackup_cannot_tell_apart_or_move_is_refused() {
    let corners = Corners::from_toml(CORNERS).unwrap();
    let mut two_vias = stackup();
    two_vias.vias.push(two_vias.vias[0].clone());
    assert!(matches!(
        corners.get("rbest").unwrap().apply(&two_vias),
        Err(CornerError::AmbiguousVia { .. })
    ));
    let mut overlapping = stackup();
    overlapping.dielectrics[1].thickness_um = 1.2;
    assert!(matches!(
        corners.get("cworst").unwrap().apply(&overlapping),
        Err(CornerError::OverlappingSlabs {
            lower: 1,
            upper: 2,
            ..
        })
    ));
}

// Physics, through the command.

#[test]
fn sheet_resistance_at_two_corners_is_rs_l_over_w() {
    // A 10 by 1 µm line whose pins cover its end micrometres: the current
    // crosses 8 squares between the pins' facing edges.
    let directory = Directory::new("resistance");
    for (name, sheet) in [("cworst", 0.2), ("rbest", 0.08)] {
        let mut args = vec!["--stratified"];
        args.extend(corner(name));
        let summary = directory.summary("lines.json", "stackup.toml", &args);
        let ohm = summary["nets"][0]["resistance_ohm"][0]["ohm"]
            .as_f64()
            .unwrap();
        near(ohm, sheet * 8.0, 1e-9);
    }
}

#[test]
fn parallel_plate_capacitance_at_two_corners_meets_the_closed_form() {
    // A thin square sheet of side W = 40 µm a gap d of about 0.1 µm over a
    // ground plane. With Palmer's fringe term on each side,
    //     C = ε0 εr (W + (d/π)(1 + ln(2πW/d)))² / d,
    // which is 1.2 to 1.8 % over the area term ε0 εr W² / d. The corners of
    // the square and the panels are within the tolerance of 1.5 %.
    let directory = Directory::new("plate");
    directory.write(
        "plate-stackup.toml",
        "vias = []\n\
         [[dielectrics]]\nz_bottom_um = 0.0\nthickness_um = 0.1\nepsilon_r = 4.0\n\
         [[dielectrics]]\nz_bottom_um = 0.1\nthickness_um = 1.0\nepsilon_r = 4.0\n\
         [[conductors]]\nname = \"P\"\ngds_layer = 1\ngds_datatype = 0\nz_bottom_um = 0.1\n\
         thickness_um = 0.002\nsheet_resistance_ohm_per_sq = 1.0\netch_bias_um = 0.0\n",
    );
    directory.write(
        "plate.json",
        r#"{ "dbu_um": 0.001,
          "shapes": [ { "layer": "P", "net": "p",
            "outline": [[0, 0], [40000, 0], [40000, 40000], [0, 40000]] } ],
          "cuts": [],
          "pins": [ { "name": "p", "kind": "port", "direction": "inout", "layer": "P",
            "min": [0, 0], "max": [1000, 1000] } ] }"#,
    );
    directory.write(
        "plate-corners.toml",
        "[[corners]]\nname = \"thin\"\n\
         [[corners.dielectrics]]\nindex = 0\nthickness_um = 0.08\nepsilon_r = 4.4\n\
         [[corners.dielectrics]]\nindex = 1\nepsilon_r = 4.4\n\
         [[corners]]\nname = \"thick\"\n\
         [[corners.dielectrics]]\nindex = 0\nthickness_scale = 1.3\nepsilon_r_scale = 0.9\n\
         [[corners.dielectrics]]\nindex = 1\nepsilon_r_scale = 0.9\n",
    );
    for (name, epsilon_r, slab) in [("thin", 4.4, 0.08), ("thick", 3.6, 0.13)] {
        // One permittivity up to infinity, so the sheet and its image in
        // the ground plane are the whole of the medium.
        let top = epsilon_r.to_string();
        let summary = directory.summary(
            "plate.json",
            "plate-stackup.toml",
            &[
                "--stratified",
                "--top-epsilon-r",
                &top,
                "--max-edge",
                "4",
                "--edge-grading",
                "2",
                "--corners",
                "plate-corners.toml",
                "--corner",
                name,
            ],
        );
        let farads = summary["nets"][0]["ground_capacitance_f"].as_f64().unwrap();
        // The thin sheet is at the middle of its 2 nm of thickness.
        let gap_um = slab + 0.001;
        let fringe_um =
            gap_um / std::f64::consts::PI * (1.0 + (std::f64::consts::TAU * 40.0 / gap_um).ln());
        let side_m = (40.0 + fringe_um) * 1e-6;
        let closed = EPSILON_0 * epsilon_r * side_m * side_m / (gap_um * 1e-6);
        println!("{name}: {farads:e} F, closed form {closed:e} F");
        near(farads, closed, 0.015);
    }
}

#[test]
fn coupled_lines_at_a_corner_are_those_of_the_hand_written_stackup() {
    let directory = Directory::new("coupled");
    let by_hand = STACKUP
        .replace(
            "thickness_um = 0.5\nepsilon_r = 4.0",
            "thickness_um = 0.4\nepsilon_r = 4.0",
        )
        .replace(
            "z_bottom_um = 0.5\nthickness_um = 1.0\nepsilon_r = 3.0",
            "z_bottom_um = 0.4\nthickness_um = 1.2\nepsilon_r = 3.3",
        )
        .replace("z_bottom_um = 1.5", "z_bottom_um = 1.6")
        .replace("z_bottom_um = 0.1\n", "z_bottom_um = 0.08\n")
        .replace(
            "z_bottom_um = 0.5\nthickness_um = 0.2\nsheet_resistance_ohm_per_sq = 0.1",
            "z_bottom_um = 0.4\nthickness_um = 0.3\nsheet_resistance_ohm_per_sq = 0.2",
        )
        .replace("z_bottom_um = 1.7", "z_bottom_um = 1.8");
    assert_ne!(by_hand, STACKUP);
    directory.write("by-hand.toml", &by_hand);
    let mut args = vec!["--stratified"];
    args.extend(corner("cworst"));
    let cornered = directory.summary("lines.json", "stackup.toml", &args);
    let written = directory.summary("lines.json", "by-hand.toml", &["--stratified"]);
    let nominal = directory.summary("lines.json", "stackup.toml", &["--stratified"]);
    for net in 0..2 {
        let other = ["b", "a"][net];
        let matrix = |summary: &Value| {
            let net = &summary["nets"][net];
            [
                net["ground_capacitance_f"].as_f64().unwrap(),
                net["coupling_capacitance_f"][other].as_f64().unwrap(),
                net["resistance_ohm"][0]["ohm"].as_f64().unwrap(),
            ]
        };
        for (actual, expected) in matrix(&cornered).iter().zip(matrix(&written)) {
            near(*actual, expected, 1e-9);
        }
        // The corner does change the matrix.
        for (actual, unchanged) in matrix(&cornered).iter().zip(matrix(&nominal)) {
            assert!((actual / unchanged - 1.0).abs() > 0.01);
        }
    }
}

#[test]
fn a_temperature_scales_the_resistance_the_corner_gives() {
    // The corner replaces 0.1 ohm per square by 0.2 at the reference of
    // 25 C; M1's tc1 of 0.003 then gives 0.2 · 1.3 at 125 C, on 8 squares.
    let directory = Directory::new("temperature");
    let mut args = vec!["--stratified", "--temperature", "125", "--spef", "out.spef"];
    args.extend(corner("cworst"));
    let summary = directory.summary("lines.json", "stackup.toml", &args);
    near(
        summary["nets"][0]["resistance_ohm"][0]["ohm"]
            .as_f64()
            .unwrap(),
        0.2 * 1.3 * 8.0,
        1e-9,
    );
    assert_eq!(summary["corner"], "cworst");
    assert!(directory
        .read("out.spef")
        .contains("// corner cworst\n// resistances at 125 C (reference 25 C)\n"));
}

#[test]
fn the_files_name_the_corner_and_without_one_are_unchanged() {
    let directory = Directory::new("names");
    let run = |extra: &[&str]| {
        let mut args = vec!["--stratified", "--spef", "o.spef", "--spice", "o.sp"];
        args.extend_from_slice(&["--json", "o.json"]);
        args.extend_from_slice(extra);
        let (code, error) = directory.pex("lines.json", "stackup.toml", &args);
        assert_eq!(code, 0, "{error}");
        ["o.spef", "o.sp", "o.json"].map(|name| directory.read(name))
    };
    let [spef, spice, json] = run(&[]);
    assert!(!spef.contains("corner"));
    assert!(!json.contains("corner"));
    // A corner that changes nothing adds its name and nothing else.
    let [at_spef, at_spice, at_json] = run(&corner("typical"));
    assert!(at_spef.contains("// corner typical\n"));
    assert_eq!(at_spef.replace("// corner typical\n", ""), spef);
    assert_eq!(at_spice, spice);
    assert_eq!(at_json.replace("  \"corner\": \"typical\",\n", ""), json);
}

#[test]
fn help_flags_are_corner_names_when_used_as_option_values() {
    let directory = Directory::new("help-names");
    directory.write(
        "corners.toml",
        "[[corners]]\nname = \"-h\"\n[[corners]]\nname = \"--help\"\n",
    );
    for name in ["-h", "--help"] {
        let mut args = vec!["--stratified", "--spef", "out.spef"];
        args.extend(corner(name));
        let summary = directory.summary("lines.json", "stackup.toml", &args);
        assert_eq!(summary["corner"], name);
        assert!(directory
            .read("out.spef")
            .contains(&format!("// corner {name}\n")));

        let help = Command::new(env!("CARGO_BIN_EXE_pex"))
            .arg(name)
            .output()
            .unwrap();
        assert!(help.status.success());
        assert!(String::from_utf8_lossy(&help.stdout).contains("USAGE:"));
    }
}

#[test]
fn a_homogeneous_dielectric_refuses_a_corner_with_dielectrics() {
    let directory = Directory::new("homogeneous");
    let mut args = vec!["--epsilon-r", "3.9", "--json", "o.json"];
    args.extend(corner("cworst"));
    let (code, error) = directory.pex("lines.json", "stackup.toml", &args);
    assert_eq!(code, 1, "{error}");
    assert!(
        error.contains("corner `cworst`") && error.contains("--stratified"),
        "{error}"
    );
    assert!(!directory.0.join("o.json").exists());
    // A corner of conductors and vias alone is applied.
    let mut args = vec!["--epsilon-r", "3.9"];
    args.extend(corner("rbest"));
    let summary = directory.summary("lines.json", "stackup.toml", &args);
    near(
        summary["nets"][0]["resistance_ohm"][0]["ohm"]
            .as_f64()
            .unwrap(),
        0.08 * 8.0,
        1e-9,
    );
}

#[test]
fn the_command_refuses_a_wrong_corner_line() {
    let directory = Directory::new("command");
    let run = |extra: &[&str]| {
        let mut args = vec!["--stratified", "--json", "o.json"];
        args.extend_from_slice(extra);
        directory.pex("lines.json", "stackup.toml", &args)
    };
    assert_eq!(run(&["--corner", "rbest"]).0, 2);
    assert_eq!(run(&["--corners", "corners.toml"]).0, 2);
    let (code, error) = run(&corner("cbest"));
    assert_eq!(code, 1);
    assert!(error.contains("no corner is named \"cbest\""), "{error}");
    let (code, error) = run(&[
        "--corners",
        "corners.toml",
        "--corner",
        "rbest",
        "--spef",
        "corners.toml",
    ]);
    assert_eq!(code, 2, "{error}");
    assert_eq!(directory.read("corners.toml"), CORNERS);
}

#[path = "corner/overrides.rs"]
mod overrides;
#[path = "corner/structure.rs"]
mod structure;
