//! The etch bias, the cut width, the conductivity and the loss tangent of a
//! corner: the value each key gives, what is refused, and the same files
//! from the command as from a stackup written at the corner.

use super::structure::outputs;
use super::{at, stackup, Directory, LINES};
use pex::stackup::corner::{CornerError, Corners};
use pex::stackup::Stackup;
use serde_json::{json, Value};

const M1: &str = "layer = \"M1\"";
const VIA: &str = "lower = \"M1\"\nupper = \"M2\"";
const SLAB: &str = "index = 1";

/// The fixture with a value of every quantity to change.
fn nominal() -> Stackup {
    let mut nominal = stackup();
    nominal.conductors[1].etch_bias_um = 0.01;
    nominal.dielectrics[1].conductivity_s_per_m = 5.0;
    nominal.dielectrics[1].loss_tangent = 0.02;
    nominal
}

/// One corner `c` of one entry, read from TOML and, the same, from JSON.
fn both(array: &str, entry: &str) -> [Result<Corners, CornerError>; 2] {
    let text = format!("[[corners]]\nname = \"c\"\n[[corners.{array}]]\n{entry}\n");
    let value: Value = toml::from_str(&text).unwrap();
    [
        Corners::from_toml(&text),
        Corners::from_json(&value.to_string()),
    ]
}

fn applied(nominal: &Stackup, array: &str, entry: &str) -> Stackup {
    let [toml, json] = both(array, entry).map(|corners| {
        let corners = corners.unwrap_or_else(|error| panic!("{entry}: {error}"));
        corners.get("c").unwrap().apply(nominal).unwrap()
    });
    assert_eq!(toml, json, "{entry}");
    toml
}

fn bias(stackup: &mut Stackup) -> &mut f64 {
    &mut stackup.conductors[1].etch_bias_um
}

fn width(stackup: &mut Stackup) -> &mut f64 {
    &mut stackup.vias[0].cut_width_um
}

fn sigma(stackup: &mut Stackup) -> &mut f64 {
    &mut stackup.dielectrics[1].conductivity_s_per_m
}

fn tangent(stackup: &mut Stackup) -> &mut f64 {
    &mut stackup.dielectrics[1].loss_tangent
}

/// Picks the quantity a case is about.
type Field = fn(&mut Stackup) -> &mut f64;

#[test]
fn each_key_gives_its_value_and_leaves_every_other_quantity() {
    let cases: [(&str, &str, &str, Field, f64); 17] = [
        ("conductors", M1, "etch_bias_um = 0.03", bias, 0.03),
        ("conductors", M1, "etch_bias_um = -0.02", bias, -0.02),
        ("conductors", M1, "etch_bias_um = 0", bias, 0.0),
        ("conductors", M1, "etch_bias_delta_um = 0.02", bias, 0.03),
        ("conductors", M1, "etch_bias_delta_um = -0.03", bias, -0.02),
        ("conductors", M1, "etch_bias_delta_um = -0.01", bias, 0.0),
        ("vias", VIA, "cut_width_um = 0.3", width, 0.3),
        ("vias", VIA, "cut_width_scale = 0.5", width, 0.1),
        ("vias", VIA, "cut_width_scale = 1.0", width, 0.2),
        (
            "dielectrics",
            SLAB,
            "conductivity_s_per_m = 7.5",
            sigma,
            7.5,
        ),
        ("dielectrics", SLAB, "conductivity_s_per_m = 0", sigma, 0.0),
        ("dielectrics", SLAB, "conductivity_scale = 2.0", sigma, 10.0),
        ("dielectrics", SLAB, "conductivity_scale = 1", sigma, 5.0),
        ("dielectrics", SLAB, "loss_tangent = 0.05", tangent, 0.05),
        ("dielectrics", SLAB, "loss_tangent = -0.0", tangent, 0.0),
        (
            "dielectrics",
            SLAB,
            "loss_tangent_scale = 0.5",
            tangent,
            0.01,
        ),
        ("dielectrics", SLAB, "loss_tangent_scale = 1", tangent, 0.02),
    ];
    for (array, layer, change, field, value) in cases {
        let mut found = applied(&nominal(), array, &format!("{layer}\n{change}"));
        let given = *field(&mut found);
        assert!((given - value).abs() < 1e-15, "{change}: {given}");
        assert!(value != 0.0 || given.is_sign_positive(), "{change}");
        // With that one put back, the stackup is the nominal one.
        *field(&mut found) = *field(&mut nominal());
        assert_eq!(found, nominal(), "{change}");
    }
    // A scale leaves an insulating, lossless slab as it is.
    let scaled = "index = 1\nconductivity_scale = 3.0\nloss_tangent_scale = 3.0";
    assert_eq!(applied(&stackup(), "dielectrics", scaled), stackup());
}

#[test]
fn one_entry_changes_the_old_and_the_new_quantities_together() {
    let conductor = "layer = \"M1\"\nthickness_um = 0.4\nsheet_resistance_scale = 2.0\n\
                     etch_bias_um = -0.02";
    let mut expected = nominal();
    expected.conductors[1].thickness_um = 0.4;
    expected.conductors[1].sheet_resistance_ohm_per_sq = 0.2;
    expected.conductors[1].etch_bias_um = -0.02;
    assert_eq!(applied(&nominal(), "conductors", conductor), expected);

    let via = format!("{VIA}\nresistance_per_cut_ohm = 3.0\ncut_width_um = 0.25");
    let mut expected = nominal();
    expected.vias[0].resistance_per_cut_ohm = 3.0;
    expected.vias[0].cut_width_um = 0.25;
    assert_eq!(applied(&nominal(), "vias", &via), expected);
}

#[test]
fn the_loss_part_is_the_permittivity_and_the_tangent_of_the_corner() {
    // ε'' = 0.12 on ε_r = 3 loads as tan δ = 0.04.
    let text = super::STACKUP.replace("epsilon_r = 3.0", "epsilon_r = 3.0\nepsilon_r_loss = 0.12");
    let nominal = Stackup::from_toml(&text).unwrap();
    assert_eq!(nominal.dielectrics[1].loss_tangent, 0.12 / 3.0);
    let loss = |change: &str| {
        let found = applied(&nominal, "dielectrics", &format!("{SLAB}\n{change}"));
        let slab = &found.dielectrics[1];
        (slab.loss_tangent, slab.epsilon_r * slab.loss_tangent)
    };
    assert_eq!(
        loss("epsilon_r = 5.0\nloss_tangent = 0.01"),
        (0.01, 5.0 * 0.01)
    );
    let (tangent, part) = loss("epsilon_r_scale = 2.0\nloss_tangent_scale = 0.5");
    assert!((tangent - 0.02).abs() < 1e-15 && (part - 0.12).abs() < 1e-15);
    assert_eq!(loss("epsilon_r = 6.0"), (0.12 / 3.0, 6.0 * (0.12 / 3.0)));
}

#[test]
fn what_a_key_may_not_hold_is_refused_by_name() {
    let positive = "must be finite and > 0";
    let not_negative = "must be finite and >= 0";
    let cases = [
        (M1, "etch_bias_delta_um", "0.0", "finite and not zero"),
        (M1, "etch_bias_delta_um", "-0.0", "finite and not zero"),
        (VIA, "cut_width_um", "0.0", positive),
        (VIA, "cut_width_um", "-0.2", positive),
        (VIA, "cut_width_scale", "0.0", positive),
        (VIA, "cut_width_scale", "-1.0", positive),
        (SLAB, "conductivity_s_per_m", "-1.0", not_negative),
        (SLAB, "conductivity_scale", "0.0", positive),
        (SLAB, "conductivity_scale", "-1.0", positive),
        (SLAB, "loss_tangent", "-0.01", not_negative),
        (SLAB, "loss_tangent_scale", "0.0", positive),
        (SLAB, "loss_tangent_scale", "-1.0", positive),
    ];
    let array = |layer: &str| match layer {
        M1 => "conductors",
        VIA => "vias",
        _ => "dielectrics",
    };
    for (layer, key, value, rule) in cases {
        for result in both(array(layer), &format!("{layer}\n{key} = {value}")) {
            let error = result.unwrap_err();
            assert!(matches!(error, CornerError::Value { .. }), "{error}");
            let error = error.to_string();
            assert!(error.contains("corner `c`"), "{error}");
            assert!(error.contains(&format!("`{key}`")), "{error}");
            assert!(error.contains(rule), "{error}");
        }
    }
    let pairs = [
        (M1, "etch_bias_um", "etch_bias_delta_um"),
        (VIA, "cut_width_um", "cut_width_scale"),
        (SLAB, "conductivity_s_per_m", "conductivity_scale"),
        (SLAB, "loss_tangent", "loss_tangent_scale"),
    ];
    for (layer, replace, adjust) in pairs {
        for result in both(
            array(layer),
            &format!("{layer}\n{replace} = 0.1\n{adjust} = 1.0"),
        ) {
            let error = result.unwrap_err();
            assert!(
                matches!(&error, CornerError::ReplaceAndScale { replace: r, scale: s, .. }
                    if *r == replace && *s == adjust),
                "{error}"
            );
        }
        for key in [replace, adjust] {
            // What only TOML can write, and a value that is not a number.
            for value in ["nan", "inf", "-inf"] {
                let error = at_toml(array(layer), &format!("{layer}\n{key} = {value}"));
                assert!(
                    matches!(error, CornerError::Value { field, .. } if field == key),
                    "{error}"
                );
            }
            let error = at_toml(array(layer), &format!("{layer}\n{key} = \"1.0\""));
            assert!(
                matches!(error, CornerError::NonNumeric { field, .. } if field == key),
                "{error}"
            );
        }
    }
}

fn at_toml(array: &str, entry: &str) -> CornerError {
    let text = format!("[[corners]]\nname = \"c\"\n[[corners.{array}]]\n{entry}\n");
    at(&text, "c").unwrap_err()
}

#[test]
fn a_value_that_leaves_its_range_at_the_corner_is_refused() {
    let cases: [(&str, &str, &str, Field, f64, &str); 6] = [
        (
            "conductors",
            M1,
            "etch_bias_delta_um = 1e308",
            bias,
            1e308,
            "etch_bias_um",
        ),
        (
            "conductors",
            M1,
            "etch_bias_delta_um = -1e308",
            bias,
            -1e308,
            "etch_bias_um",
        ),
        (
            "vias",
            VIA,
            "cut_width_scale = 1e308",
            width,
            10.0,
            "cut_width_um",
        ),
        // Too small a width is zero, which no cut may have.
        (
            "vias",
            VIA,
            "cut_width_scale = 1e-200",
            width,
            1e-200,
            "cut_width_um",
        ),
        (
            "dielectrics",
            SLAB,
            "conductivity_scale = 1e308",
            sigma,
            10.0,
            "conductivity_s_per_m",
        ),
        (
            "dielectrics",
            SLAB,
            "loss_tangent_scale = 1e308",
            tangent,
            10.0,
            "loss_tangent",
        ),
    ];
    for (array, layer, change, field, value, name) in cases {
        let mut nominal = nominal();
        *field(&mut nominal) = value;
        for corners in both(array, &format!("{layer}\n{change}")) {
            let corners = corners.unwrap();
            let error = corners.get("c").unwrap().apply(&nominal).unwrap_err();
            assert!(
                matches!(error, CornerError::Value { field, .. } if field == name),
                "{error}"
            );
        }
    }
}

/// Files at a corner without what names the corner, which they must do.
fn unnamed([spef, spice, json]: [String; 3], corner: &str) -> [String; 3] {
    let comment = format!("// corner {corner}\n");
    let member = format!("  \"corner\": \"{corner}\",\n");
    assert!(spef.contains(&comment) && json.contains(&member));
    [spef.replace(&comment, ""), spice, json.replace(&member, "")]
}

#[test]
fn a_biased_wire_and_a_via_are_those_of_the_stackup_written_at_the_corner() {
    // Two crossing wires and a run on M1 joined by four cuts to one on M2,
    // beside another on M2. The streams draw the cuts 0.2 µm wide.
    let dir = Directory::new("lateral");
    let fixtures = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures");
    let mut process: Value =
        toml::from_str(include_str!("../fixtures/wires-stackup.toml")).unwrap();
    process["reference_temperature_c"] = json!(25);
    process["conductors"][0]["tc1"] = json!(0.003);
    process["conductors"][0]["etch_bias_um"] = json!(0.01);
    process["vias"][0]["cut_width_um"] = json!(0.25);
    process["dielectrics"] = json!([
        {"z_bottom_um": 0, "thickness_um": 0.5, "epsilon_r": 4.0},
        {"z_bottom_um": 0.5, "thickness_um": 2.0, "epsilon_r": 3.5}
    ]);
    dir.write("nominal.json", &process.to_string());
    let corner = |name, bias: Value, width: Value| {
        let mut conductor = bias;
        conductor["layer"] = json!("M1");
        let mut via = width;
        via["lower"] = json!("M1");
        via["upper"] = json!("M2");
        json!({"name": name, "conductors": [conductor], "vias": [via]})
    };
    dir.write(
        "corners.json",
        &json!({"corners": [
            corner("replaced", json!({"etch_bias_um": -0.05}), json!({"cut_width_um": 0.2})),
            corner("adjusted", json!({"etch_bias_delta_um": -0.06}), json!({"cut_width_scale": 0.8})),
        ]})
        .to_string(),
    );
    process["vias"][0]["cut_width_um"] = json!(0.2);
    dir.write("width-alone.json", &process.to_string());
    process["conductors"][0]["etch_bias_um"] = json!(-0.05);
    dir.write("by-hand.json", &process.to_string());

    let map = format!("{fixtures}/wires-map.json");
    for name in ["wires.gds", "wires.oas"] {
        let layout = format!("{fixtures}/{name}");
        let args = [
            "--stratified",
            "--max-edge",
            "1",
            "--temperature",
            "125",
            "--layer-map",
            &map,
            "--cell",
            "WIRES",
        ];
        // At the nominal width the drawn cut is no cut.
        let mut nominal = args.to_vec();
        nominal.extend(["--json", "nominal-out.json"]);
        let (code, error) = dir.pex(&layout, "nominal.json", &nominal);
        assert_eq!(code, 1, "{error}");
        assert!(error.contains("0.25"), "{error}");
        assert!(!dir.0.join("nominal-out.json").exists());

        let (by_hand, by_hand_stderr) = outputs(&dir, &layout, "by-hand.json", &args);
        for corner in ["replaced", "adjusted"] {
            let mut args = args.to_vec();
            args.extend(["--corners", "corners.json", "--corner", corner]);
            let (files, stderr) = outputs(&dir, &layout, "nominal.json", &args);
            assert_eq!(unnamed(files, corner), by_hand, "{name}, {corner}");
            assert_eq!(stderr, by_hand_stderr);
        }

        // The run has all three quantities to compare, and the bias, which
        // narrows M1, changes each.
        let summary: Value = serde_json::from_str(&by_hand[2]).unwrap();
        let (wide, _) = outputs(&dir, &layout, "width-alone.json", &args);
        let wide: Value = serde_json::from_str(&wide[2]).unwrap();
        let quantities = |summary: &Value| {
            let net = summary["nets"]
                .as_array()
                .unwrap()
                .iter()
                .find(|net| net["name"] == "P0")
                .unwrap();
            [
                net["resistance_ohm"][0]["ohm"].as_f64().unwrap(),
                net["ground_capacitance_f"].as_f64().unwrap(),
                net["coupling_capacitance_f"]["AX0"].as_f64().unwrap(),
            ]
        };
        let (narrow, wide) = (quantities(&summary), quantities(&wide));
        assert!(narrow.iter().all(|&value| value > 0.0), "{narrow:?}");
        assert!(narrow[0] > wide[0] * 1.001, "{narrow:?} {wide:?}");
        assert!(narrow[1] < wide[1] * 0.999, "{narrow:?} {wide:?}");
        assert!(narrow[2] < wide[2] * 0.999, "{narrow:?} {wide:?}");
    }
}

#[test]
fn a_material_slab_the_corner_makes_conduct_is_not_warned_of() {
    let dir = Directory::new("material-corner");
    dir.write(
        "process.toml",
        include_str!("../fixtures/wires-stackup.toml"),
    );
    dir.write(
        "structure.json",
        &json!({
            "format_version": 1, "length_unit_m": 1e-6, "entry_face": "top",
            "layers": [
                {"name": "substrate", "material": {"key": "s"}, "eps_r": [4.0, 0], "thickness": 0.25},
                {"name": "oxide", "material": {"key": "o"}, "eps_r": [3.5, 0], "thickness": 0.25}
            ]
        })
        .to_string(),
    );
    dir.write(
        "corners.toml",
        "[[corners]]\nname = \"doped\"\n\
         [[corners.dielectrics]]\nindex = 0\nconductivity_s_per_m = 10.0\n\
         [[corners.dielectrics]]\nindex = 1\nconductivity_s_per_m = 0.0\n",
    );
    dir.write("lines.json", LINES);
    let warned = |extra: &[&str]| -> Vec<(String, Option<String>)> {
        let mut args = vec!["--stratified", "--structure", "structure.json"];
        args.extend_from_slice(extra);
        let summary = dir.summary("lines.json", "process.toml", &args);
        let text = |value: &Value| value.as_str().map(str::to_owned);
        summary["warnings"]
            .as_array()
            .unwrap()
            .iter()
            .map(|warning| (text(&warning["code"]).unwrap(), text(&warning["layer"])))
            .collect()
    };
    let material = |layer: &str| ("non_conducting_material".to_owned(), Some(layer.to_owned()));
    assert_eq!(warned(&[]), [material("substrate"), material("oxide")]);
    assert_eq!(
        warned(&["--corners", "corners.toml", "--corner", "doped"]),
        [("conductivity_ignored".to_owned(), None), material("oxide")]
    );
}

#[test]
fn a_homogeneous_dielectric_takes_the_bias_and_refuses_the_loss_of_a_corner() {
    let dir = Directory::new("homogeneous-overrides");
    dir.write(
        "corners.toml",
        "[[corners]]\nname = \"lateral\"\n\
         [[corners.conductors]]\nlayer = \"M1\"\netch_bias_um = -0.1\n\
         [[corners]]\nname = \"sigma\"\n\
         [[corners.dielectrics]]\nindex = 0\nconductivity_s_per_m = 1.0\n\
         [[corners]]\nname = \"loss\"\n\
         [[corners.dielectrics]]\nindex = 0\nloss_tangent_scale = 2.0\n",
    );
    let homogeneous = "--epsilon-r 3.9 --corners corners.toml --corner";
    let run = |corner| homogeneous.split(' ').chain([corner]).collect::<Vec<_>>();
    // Each edge of the 1 µm line moves in by 0.1 µm, and so do the ends; the
    // pins, as drawn, leave 8 µm of it between them.
    let summary = dir.summary("lines.json", "stackup.toml", &run("lateral"));
    let ohm = summary["nets"][0]["resistance_ohm"][0]["ohm"]
        .as_f64()
        .unwrap();
    super::near(ohm, 0.1 * 8.0 / 0.8, 1e-9);
    for corner in ["sigma", "loss"] {
        let mut args = run(corner);
        args.extend(["--json", "refused.json"]);
        let (code, error) = dir.pex("lines.json", "stackup.toml", &args);
        assert_eq!(code, 1, "{error}");
        assert!(error.contains(&format!("corner `{corner}`")), "{error}");
        assert!(!dir.0.join("refused.json").exists());
    }
}
