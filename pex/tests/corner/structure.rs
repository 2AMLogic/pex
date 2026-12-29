//! Shared dielectric structures through the same CLI as native stackups.

use super::{near, Directory};
use serde_json::{json, Value};
use std::fs;

const PROCESS: &str = include_str!("../fixtures/wires-stackup.toml");

fn structure() -> Value {
    json!({
        "format_version": 1, "length_unit_m": 1e-6, "entry_face": "top",
        "layers": [
            {"name": "substrate", "eps_r": [4.0, 0], "thickness": 0.25},
            {"name": "oxide", "eps_r": [3.5, 0], "thickness": 0.25}
        ]
    })
}

fn outputs(dir: &Directory, layout: &str, stackup: &str, extra: &[&str]) -> ([String; 3], String) {
    let mut args = vec![
        "--spef", "out.spef", "--spice", "out.sp", "--json", "out.json",
    ];
    args.extend_from_slice(extra);
    let (code, stderr) = dir.pex(layout, stackup, &args);
    assert_eq!(code, 0, "{layout}, {stackup}, {extra:?}: {stderr}");
    let files = ["out.spef", "out.sp", "out.json"].map(|name| {
        let text = dir.read(name);
        fs::remove_file(dir.0.join(name)).unwrap();
        text
    });
    (files, stderr)
}

#[test]
fn native_cli_outputs_match_the_dense_and_windowed_goldens() {
    let dir = Directory::new("native-goldens");
    let golden = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/golden");
    let layout = format!("{golden}/wires.json");
    let stackup = format!("{golden}/stackup.toml");
    let mut args = vec![
        "--epsilon-r",
        "3.9",
        "--ground-plane",
        "0",
        "--max-edge",
        "1",
    ];
    for solver in ["dense", "windowed"] {
        if solver == "windowed" {
            args.extend(["--windowed", "--halo", "1.5", "--section", "2.5"]);
        }
        let (files, _) = outputs(&dir, &layout, &stackup, &args);
        for (file, ext) in files.iter().zip(["spef", "spice", "json"]) {
            let path = format!("{golden}/{solver}.{ext}");
            assert_eq!(*file, fs::read_to_string(&path).unwrap(), "{path}");
        }
    }
}

#[test]
fn all_layouts_match_native_stackups_with_finite_and_open_bottoms() {
    let dir = Directory::new("structure-layouts");
    dir.write("process.toml", PROCESS);
    let process: Value = toml::from_str(PROCESS).unwrap();
    dir.write("process.json", &process.to_string());
    let fixtures = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures");
    let map = format!("{fixtures}/wires-map.json");
    let mut native = process;
    for open in [false, true] {
        let mut file = structure();
        let (base, depth, oxide_base) = if open {
            file["layers"][0]
                .as_object_mut()
                .unwrap()
                .remove("thickness");
            (-4.0, 4.0, 0.0)
        } else {
            (0.0, 0.25, 0.25)
        };
        dir.write("structure.json", &file.to_string());
        native["dielectrics"] = json!([
            {"z_bottom_um": base, "thickness_um": depth, "epsilon_r": 4.0},
            {"z_bottom_um": oxide_base, "thickness_um": 0.25, "epsilon_r": 3.5}
        ]);
        dir.write("native.json", &native.to_string());
        for name in ["golden/wires.json", "wires.gds", "wires.oas"] {
            let layout = format!("{fixtures}/{name}");
            let mut args = vec!["--stratified", "--top-epsilon-r", "2"];
            if open {
                args.extend(["--backside", "open", "--open-epsilon-r", "3"]);
            }
            if !name.ends_with(".json") {
                args.extend([
                    "--layer-map",
                    &map,
                    "--cell",
                    "WIRES",
                    "--window",
                    "11,2.5,23,4.5",
                ]);
            }
            let expected = outputs(&dir, &layout, "native.json", &args);
            args.extend(["--structure", "structure.json"]);
            for process in ["process.toml", "process.json"] {
                if !open {
                    assert_eq!(outputs(&dir, &layout, process, &args), expected);
                }
                let mut with_depth = args.clone();
                with_depth.extend(["--substrate-depth", "4"]);
                assert_eq!(outputs(&dir, &layout, process, &with_depth), expected);
            }
        }
    }
}

#[test]
fn material_warnings_are_ordered_and_only_change_the_diagnostics() {
    let dir = Directory::new("structure-warnings");
    dir.write("process.toml", PROCESS);
    let run = |file: &Value| {
        dir.write("structure.json", &file.to_string());
        outputs(
            &dir,
            concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/fixtures/golden/wires.json"
            ),
            "process.toml",
            &[
                "--stratified",
                "--structure",
                "structure.json",
                "--temperature",
                "125",
            ],
        )
    };
    let mut file = structure();
    let ([spef, spice, json], stderr) = run(&file);
    let reference: Value = serde_json::from_str(&json).unwrap();
    assert!(stderr.contains("no_temperature_coefficient"), "{stderr}");
    assert!(stderr.contains("too_few_pins"), "{stderr}");
    for layer in file["layers"].as_array_mut().unwrap() {
        layer["material"] = json!({"key": "example"});
    }
    let ([with_spef, with_spice, with_json], with_stderr) = run(&file);
    assert_eq!(with_spef, spef);
    assert_eq!(with_spice, spice);
    let mut summary: Value = serde_json::from_str(&with_json).unwrap();
    let warnings = summary["warnings"].as_array_mut().unwrap();
    let r6 = warnings.split_off(reference["warnings"].as_array().unwrap().len());
    assert_eq!(r6.len(), 2);
    let mut expected_stderr = stderr;
    for (warning, name) in r6.iter().zip(["substrate", "oxide"]) {
        assert_eq!(warning["layer"], name);
        assert_eq!(warning["code"], "non_conducting_material");
        let message = warning["message"].as_str().unwrap();
        assert!(
            message.contains(name) && message.contains("nonconducting"),
            "{message}"
        );
        expected_stderr.push_str(&format!(
            "pex: warning: non_conducting_material: {message}\n"
        ));
    }
    assert_eq!(with_stderr, expected_stderr);
    assert_eq!(summary, reference);
}

#[test]
fn a_structure_corner_sets_the_medium_and_scales_both_sheets_and_the_cut() {
    let dir = Directory::new("structure-corner");
    // On the 1 µm mesh both strips are one cell wide. Current flows from
    // the first pin edge at x=1 to the landing centroid at x=9.5, through
    // the cut, then along M2 to the second pin edge at x=13.
    dir.write("via.json", r#"{ "dbu_um": 0.001,
        "shapes": [
          {"layer":"M1","net":"wire","outline":[[0,0],[10000,0],[10000,1000],[0,1000]]},
          {"layer":"M2","net":"wire","outline":[[9000,0],[14000,0],[14000,1000],[9000,1000]]}
        ],
        "cuts": [{"via":0,"centre":[9500,500]}],
        "pins": [
          {"name":"a","kind":"port","direction":"inout","layer":"M1","min":[0,0],"max":[1000,1000]},
          {"name":"b","kind":"port","direction":"inout","layer":"M2","min":[13000,0],"max":[14000,1000]}
        ]
    }"#);
    dir.write("structure.json", &structure().to_string());
    let mut process: Value = toml::from_str(PROCESS).unwrap();
    process["reference_temperature_c"] = json!(25);
    process["conductors"][0]["tc1"] = json!(0.003);
    process["conductors"][1]["tc1"] = json!(0.002);
    process["vias"][0]["tc1"] = json!(0.001);
    process["vias"][0]["cut_width_um"] = json!(1);
    dir.write("process.json", &process.to_string());
    dir.write(
        "corners.toml",
        r#"
        [[corners]]
        name = "slow"
        [[corners.dielectrics]]
        index = 1
        thickness_um = 0.5
        epsilon_r = 5.5
        [[corners.conductors]]
        layer = "M1"
        sheet_resistance_ohm_per_sq = 0.4
        [[corners.conductors]]
        layer = "M2"
        sheet_resistance_ohm_per_sq = 0.2
        [[corners.vias]]
        lower = "M1"
        upper = "M2"
        resistance_per_cut_ohm = 5
    "#,
    );
    let args = [
        "--stratified",
        "--temperature",
        "125",
        "--structure",
        "structure.json",
        "--corners",
        "corners.toml",
        "--corner",
        "slow",
        "--spef",
        "out.spef",
    ];
    let summary = dir.summary("via.json", "process.json", &args);
    assert_eq!(summary["corner"], "slow");
    assert_eq!(
        summary["temperature"],
        json!({"celsius": 125.0, "reference_celsius": 25.0})
    );
    assert!(dir
        .read("out.spef")
        .contains("// corner slow\n// resistances at 125 C (reference 25 C)\n"));
    let net = &summary["nets"][0];
    let resistance = &net["resistance_ohm"][0];
    assert_eq!(resistance["a"], "a");
    assert_eq!(resistance["b"], "b");
    near(
        resistance["ohm"].as_f64().unwrap(),
        8.5 * 0.4 * 1.3 + 5.0 * 1.1 + 3.5 * 0.2 * 1.2,
        1e-9,
    );

    // The thickened oxide lifts both conductors by 0.25 µm. Set the
    // final slabs and heights directly for an independent capacitance.
    let mut native = process;
    native["conductors"][0]["z_bottom_um"] = json!(0.75);
    native["conductors"][1]["z_bottom_um"] = json!(1.65);
    native["dielectrics"] = json!([
        {"z_bottom_um": 0, "thickness_um": 0.25, "epsilon_r": 4.0},
        {"z_bottom_um": 0.25, "thickness_um": 0.5, "epsilon_r": 5.5}
    ]);
    dir.write("native.json", &native.to_string());
    let expected = dir.summary("via.json", "native.json", &["--stratified"]);
    near(
        net["ground_capacitance_f"].as_f64().unwrap(),
        expected["nets"][0]["ground_capacitance_f"]
            .as_f64()
            .unwrap(),
        1e-12,
    );
}

#[test]
fn invalid_structure_inputs_preserve_every_destination() {
    let dir = Directory::new("structure-errors");
    dir.write("out.spef", "existing SPEF");
    dir.write("process.toml", PROCESS);
    let refused = |process, extra: &[&str], exit, diagnostic| {
        let mut args = vec!["--stratified", "--spef", "out.spef", "--spice", "new.sp"];
        args.extend_from_slice(extra);
        let (code, stderr) = dir.pex("lines.json", process, &args);
        assert_eq!(code, exit, "{stderr}");
        assert!(
            stderr.lines().next().unwrap().contains(diagnostic),
            "{stderr}"
        );
        assert_eq!(dir.read("out.spef"), "existing SPEF");
        assert!(!dir.0.join("new.sp").exists());
    };
    let input = ["--structure", "structure.json"];
    refused(
        "process.toml",
        &["--substrate-depth", "4"],
        2,
        "--structure",
    );
    let mut file = structure();
    file["format_version"] = json!(2);
    dir.write("structure.json", &file.to_string());
    refused("process.toml", &input, 1, "`format_version` is 2");
    file = structure();
    file["layers"][0]
        .as_object_mut()
        .unwrap()
        .remove("thickness");
    dir.write("structure.json", &file.to_string());
    refused("process.toml", &input, 1, "needs a cut-off depth");
    for depth in ["0", "-1", "NaN", "inf"] {
        refused(
            "process.toml",
            &["--structure", "structure.json", "--substrate-depth", depth],
            1,
            "cut-off depth must be finite and > 0",
        );
    }
    file = structure();
    for im in [-0.1, 0.1] {
        file["layers"][1]["eps_r"][1] = json!(im);
        dir.write("structure.json", &file.to_string());
        refused(
            "process.toml",
            &input,
            1,
            "layer `oxide`: `eps_r` must have an imaginary part of 0",
        );
    }
    file["layers"][1].as_object_mut().unwrap().remove("eps_r");
    file["layers"][1]["material"] = json!({"key": "example"});
    dir.write("structure.json", &file.to_string());
    refused(
        "process.toml",
        &input,
        1,
        "layer `oxide`: has a `material` and no `eps_r`",
    );

    let valid = structure().to_string();
    dir.write("structure.json", &valid);
    refused(
        "stackup.toml",
        &input,
        1,
        "process table must leave `dielectrics` empty",
    );
    dir.write("invalid.json", "{");
    refused("invalid.json", &input, 1, "invalid JSON stackup");
    dir.write(
        "invalid.toml",
        &PROCESS.replace("cut_width_um = 0.2", "cut_width_um = -1"),
    );
    refused("invalid.toml", &input, 1, "`cut_width_um` must be > 0");
    fs::create_dir(dir.0.join("subdir")).unwrap();
    refused(
        "process.toml",
        &[
            "--structure",
            "structure.json",
            "--json",
            "subdir/../structure.json",
        ],
        2,
        "--json and --structure name the same file",
    );
    assert_eq!(dir.read("structure.json"), valid);
}
