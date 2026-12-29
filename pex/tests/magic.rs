//! A whole extraction, from a GDSII file to the capacitance between nets and
//! the resistance of each, beside Magic on the same file.
//!
//! `scripts/magic-reference.py` draws the layout
//! (`fixtures/magic-layout.gds`, `magic-map.json`), runs Magic and `pex` on
//! it and records both in `fixtures/magic-reference.json`, with Magic's
//! version, the technology file's open_pdks commit, the extraction
//! commands and the options of `pex`. This test runs the `pex` command
//! alone; it needs neither Magic nor the PDK. `python3
//! scripts/magic-reference.py table` prints every number of the comparison.
//!
//! Magic extracts with fitted rules, not a field solution, so agreement
//! supports plausibility and does not show accuracy, and a difference does
//! not show which of the two is wrong. The stack is not tuned to Magic.
//!
//! # Geometry and settings
//!
//! Eight nets of two pins each, in groups 10 µm apart along y: a line of
//! 10 by 0.2 µm on met1; two such lines 0.2 µm apart; a met1 and a met2
//! line crossing; a met2 line of 10 by 0.2 µm over an li1 plate of 6 by
//! 2 µm; and a net of 11 by 0.3 µm through li1, one mcon cut, met1, one
//! via and met2. The stackup is `fixtures/sky130-stackup.toml`.
//!
//! The recorded and tested `pex` run (`primary`) takes the stackup's
//! dielectric slabs over a grounded backside, **thin sheets** (`--stratified
//! --thin`), panels of at most 0.5 µm with one halving at the edges and
//! sheet cells of at most 500 nm, 410 panels in one dense solve. Thick
//! surfaces in the slabs are not used: on this stack the kernel integral of
//! a 10 µm wall does not converge (#178).
//!
//! One refinement, to panels of 0.25 µm with two halvings (1752 panels,
//! `refined`), raises a net's total capacitance by 1.7 to 2.9 %, the three
//! couplings above 20 aF by 2.9 to 4.9 % and any coupling by at most 4.9 %.
//! The resistances do not depend on the panels.
//!
//! # Differences over 10 %
//!
//! *Total capacitance, 18 to 36 % under Magic on every net but the plate:
//! the primary run has no side walls.* In a uniform dielectric of 3.9
//! over a ground plane (`uniform_thin`, `uniform_thick`), giving the metal
//! its thickness multiplies the totals by 1.50 to 1.58 for `iso`, `over`,
//! `xa` and `xb`, 1.30 for `stk` and 1.16 for `plate`. With thick surfaces
//! there, every total but those of the coupled pair is within 10.6 % of
//! Magic. That run ignores the permittivities of the stack, so it sizes the
//! effect and is not a second answer.
//!
//! *Coupled pair and crossing: not explained, filed as #179.* The pair's
//! coupling is 23 % under Magic with thin sheets and 112 % over it with
//! thick surfaces in the uniform dielectric, so the primary agreement is in
//! part a cancellation, and the pair's total moves from -19 % to +57 %. The
//! crossing is 92 % over Magic with thin sheets and 288 % over it with
//! thick surfaces.
//!
//! *Couplings below 10 aF, many reported by `pex` alone, the rest many
//! times Magic's: range.* The dense solve gives every pair of conductors a
//! coupling, at any distance; Magic's fitted rules reach only so far.
//! The closest pair that `pex` alone reports is `plate`–`stk` at 8.0 µm
//! edge to edge, followed by `over`–`stk` at 8.9 µm. The pairs
//! between `xb` and `cpa`, `cpb`, `over` and `plate`, 4.5 to 5.8 µm apart,
//! are 0.03 to 0.8 aF in Magic and 4 to 5.7 aF in `pex`. Each is below
//! 1 % of either net's total.
//!
//! # The mcon cut resistance
//!
//! The stackup takes **9.3 Ω per mcon cut**, the typical value `rcl1` of
//! SkyWater's SPICE models (google/skywater-pdk-libs-sky130_fd_pr at
//! f62031a1be9aefe902d6d54cddd6f59b57627436,
//! `models/r+c/res_typical__cap_typical.spice`; 3.91 and 18.61 Ω at the low
//! and high resistance corners). Those models write an array of `nmcon` cuts
//! as `rcl1/nmcon`, so the value is that of one cut. The table of the PDK
//! documentation (`docs/rules/rcx/resistance-values.tsv`), which the stackup
//! takes its other cut resistances from, gives 152000 mΩ for "MCON contact",
//! and the two public sources do not agree; with its 152 Ω, `stk` had 324.5 Ω,
//! 71 % over Magic (#180). The models were preferred because they are what
//! SkyWater simulates its own mcon arrays with; Magic was not the reason for
//! the number and is no measurement of the process.
//!
//! With 9.3 Ω, `stk` has 181.8 Ω, 4.1 % under Magic, of which 168.0 Ω are
//! wire, nearly all li1.
//!
//! The other resistances are 1.0 to 1.7 % under Magic: a pin of `pex` is a
//! 100 nm patch held at one potential, so current runs from inner edge to
//! inner edge, 9.8 µm on a line, where Magic's 6.1875 Ω is 9.9 µm of it.
//!
//! Two points about reading Magic. With `extresist` on, the node
//! capacitances of its SPICE file hold the couplings a second time, so
//! capacitances are taken from its `.ext` file; and 8.3.683 writes the
//! resistor of each of these two-port nets twice, so identical cards are
//! counted once.
//!
//! # What holds the numbers, and the negative control
//!
//! Every `pex` capacitance must reproduce its recorded value within 0.5 %
//! (plus 0.01 aF) and every resistance within 1e-6; and every quantity
//! must stay within the bounds on its difference from Magic in
//! [`MAGIC_BOUNDS`]. The bounds are wide: **raising met1 by 0.1 µm** (its
//! `z_bottom_um` from 1.3761 to 1.4761, nothing else) stays inside all of
//! them, and is caught by the recorded values alone: it moves couplings by
//! up to 9.4 % and capacitances to ground by up to 1.7 %. The test runs
//! that perturbation and requires both.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

/// Allowed `(pex - Magic) / Magic`: the quantity (`total`, `coupling`, `r`),
/// the net or pair, the lower and the upper bound.
const MAGIC_BOUNDS: &[(&str, &str, f64, f64)] = &[
    ("total", "cpa", -0.25, -0.12),
    ("total", "cpb", -0.25, -0.12),
    ("total", "iso", -0.35, -0.23),
    ("total", "over", -0.42, -0.29),
    ("total", "plate", -0.10, 0.02),
    ("total", "stk", -0.28, -0.15),
    ("total", "xa", -0.36, -0.24),
    ("total", "xb", -0.36, -0.24),
    ("coupling", "cpa-cpb", -0.30, -0.15),
    ("coupling", "over-plate", -0.15, 0.0),
    ("coupling", "xa-xb", 0.75, 1.10),
    ("r", "cpa", -0.02, 0.0),
    ("r", "cpb", -0.02, 0.0),
    ("r", "iso", -0.02, 0.0),
    ("r", "over", -0.02, 0.0),
    ("r", "plate", -0.03, 0.0),
    ("r", "stk", -0.06, -0.02),
    ("r", "xa", -0.02, 0.0),
    ("r", "xb", -0.02, 0.0),
];

/// Capacitances in attofarads and resistances in ohms, by net or by pair of
/// nets (`a-b`, in byte order).
#[derive(Default)]
struct Numbers {
    ground: BTreeMap<String, f64>,
    coupling: BTreeMap<String, f64>,
    resistance: BTreeMap<String, f64>,
}

impl Numbers {
    fn recorded(value: &Value) -> Self {
        let map = |key: &str| -> BTreeMap<String, f64> {
            value[key]
                .as_object()
                .unwrap()
                .iter()
                .map(|(name, v)| (name.clone(), v.as_f64().unwrap()))
                .collect()
        };
        Self {
            ground: map("ground_capacitance_af"),
            coupling: map("coupling_capacitance_af"),
            resistance: map("resistance_ohm"),
        }
    }

    /// The summary of the `pex` command; a net is the name of its pins
    /// without their `_a` or `_b`, and has one resistance, between the two,
    /// as in Magic.
    fn summary(value: &Value) -> Self {
        fn pin_net(net: &Value) -> &str {
            let measurements = net["resistance_ohm"].as_array().unwrap();
            assert_eq!(measurements.len(), 1, "one resistance measurement per net");
            let a = measurements[0]["a"].as_str().unwrap();
            let b = measurements[0]["b"].as_str().unwrap();
            let name = a.rsplit_once('_').unwrap().0;
            let mut pins = [a, b];
            pins.sort_unstable();
            assert_eq!(
                pins,
                [format!("{name}_a"), format!("{name}_b")],
                "unexpected resistance endpoints"
            );
            name
        }
        let nets: BTreeMap<_, _> = value["nets"]
            .as_array()
            .unwrap()
            .iter()
            .map(|net| (net["name"].as_str().unwrap(), net))
            .collect();
        let mut numbers = Self::default();
        for (&id, &net) in &nets {
            let name = pin_net(net);
            let farads = net["ground_capacitance_f"].as_f64().unwrap();
            assert!(
                numbers.ground.insert(name.into(), farads * 1e18).is_none(),
                "two nets between the pins of {name}"
            );
            let ohm = net["resistance_ohm"][0]["ohm"].as_f64().unwrap();
            numbers.resistance.insert(name.into(), ohm);
            for (other, farads) in net["coupling_capacitance_f"].as_object().unwrap() {
                let neighbor = nets[other.as_str()];
                let other_name = pin_net(neighbor);
                let farads = farads.as_f64().unwrap();
                assert_eq!(
                    neighbor["coupling_capacitance_f"][id].as_f64(),
                    Some(farads),
                    "nonreciprocal coupling {name} / {other_name}"
                );
                if name <= other_name {
                    numbers
                        .coupling
                        .insert(format!("{name}-{other_name}"), farads * 1e18);
                }
            }
        }
        numbers
    }

    fn get(&self, quantity: &str, name: &str) -> f64 {
        match quantity {
            "total" => {
                self.ground[name]
                    + self
                        .coupling
                        .iter()
                        .filter(|(pair, _)| pair.split('-').any(|net| net == name))
                        .map(|(_, value)| value)
                        .sum::<f64>()
            }
            "coupling" => self.coupling[name],
            "r" => self.resistance[name],
            _ => unreachable!(),
        }
    }

    /// The entries that do not reproduce `recorded`.
    fn departures(&self, recorded: &Self) -> Vec<String> {
        let mut found = Vec::new();
        for (kind, ours, theirs, relative, absolute) in [
            ("ground", &self.ground, &recorded.ground, 5e-3, 0.01),
            ("coupling", &self.coupling, &recorded.coupling, 5e-3, 0.01),
            ("r", &self.resistance, &recorded.resistance, 1e-6, 0.0),
        ] {
            assert_eq!(
                ours.keys().collect::<Vec<_>>(),
                theirs.keys().collect::<Vec<_>>(),
                "{kind}"
            );
            for (name, &value) in ours {
                let expected: f64 = theirs[name];
                if (value - expected).abs() > relative * expected.abs() + absolute {
                    found.push(format!("{kind} {name}: {value} for {expected}"));
                }
            }
        }
        found
    }

    /// The bounds of [`MAGIC_BOUNDS`] that do not hold against `magic`.
    fn outside(&self, magic: &Self) -> Vec<String> {
        MAGIC_BOUNDS
            .iter()
            .filter_map(|&(quantity, name, low, high)| {
                let difference = self.get(quantity, name) / magic.get(quantity, name) - 1.0;
                (!(low..=high).contains(&difference))
                    .then(|| format!("{quantity} {name}: {difference:+.3} outside [{low}, {high}]"))
            })
            .collect()
    }
}

fn two_net_summary(forward: Value, reverse: Value) -> Value {
    serde_json::json!({"nets": [
        {"name": "n1", "resistance_ohm": [{"a": "cpa_a", "b": "cpa_b", "ohm": 1.0}],
         "ground_capacitance_f": 0.0, "coupling_capacitance_f": forward},
        {"name": "n2", "resistance_ohm": [{"a": "cpb_a", "b": "cpb_b", "ohm": 1.0}],
         "ground_capacitance_f": 0.0, "coupling_capacitance_f": reverse}
    ]})
}

#[test]
#[should_panic(expected = "nonreciprocal coupling")]
fn one_sided_coupling_fails_the_comparison() {
    Numbers::summary(&two_net_summary(
        serde_json::json!({}),
        serde_json::json!({"n1": 1e-18}),
    ));
}

#[test]
#[should_panic(expected = "nonreciprocal coupling")]
fn unequal_couplings_fail_the_comparison() {
    Numbers::summary(&two_net_summary(
        serde_json::json!({"n2": 2e-18}),
        serde_json::json!({"n1": 1e-18}),
    ));
}

#[test]
#[should_panic(expected = "unexpected resistance endpoints")]
fn a_resistance_to_another_nets_pin_fails_the_comparison() {
    let mut summary = two_net_summary(serde_json::json!({}), serde_json::json!({}));
    summary["nets"][0]["resistance_ohm"][0]["b"] = "cpb_b".into();
    Numbers::summary(&summary);
}

#[test]
#[should_panic(expected = "one resistance measurement")]
fn a_second_resistance_of_a_net_fails_the_comparison() {
    let mut summary = two_net_summary(serde_json::json!({}), serde_json::json!({}));
    let measurements = summary["nets"][0]["resistance_ohm"].as_array_mut().unwrap();
    measurements.push(measurements[0].clone());
    Numbers::summary(&summary);
}

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(name)
}

fn reference() -> Value {
    serde_json::from_str(&fs::read_to_string(fixture("magic-reference.json")).unwrap()).unwrap()
}

/// Runs the `pex` command with the recorded options of the primary run.
fn extract(stackup: &Path, label: &str) -> Numbers {
    let reference = reference();
    let options = reference["pex"]["runs"]["primary"]["options"]
        .as_str()
        .unwrap();
    let summary =
        std::env::temp_dir().join(format!("pex-magic-{}-{label}.json", std::process::id()));
    let output = Command::new(env!("CARGO_BIN_EXE_pex"))
        .arg("--layout")
        .arg(fixture("magic-layout.gds"))
        .arg("--layer-map")
        .arg(fixture("magic-map.json"))
        .arg("--stackup")
        .arg(stackup)
        .arg("--json")
        .arg(&summary)
        .args(options.split_whitespace())
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = fs::read_to_string(&summary).unwrap();
    fs::remove_file(&summary).unwrap();
    Numbers::summary(&serde_json::from_str(&text).unwrap())
}

#[test]
fn pex_holds_to_the_committed_comparison_with_magic() {
    let reference = reference();
    let recorded = Numbers::recorded(&reference["pex"]["runs"]["primary"]);
    let magic = Numbers::recorded(&reference["magic"]);
    let numbers = extract(&fixture("sky130-stackup.toml"), "committed");
    assert_eq!(numbers.departures(&recorded), Vec::<String>::new());
    assert_eq!(numbers.outside(&magic), Vec::<String>::new());
}

#[test]
fn raising_met1_is_caught_by_the_recorded_values() {
    let text = fs::read_to_string(fixture("sky130-stackup.toml")).unwrap();
    let (from, to) = (
        "name = \"met1\"\ngds_layer = 68\ngds_datatype = 20\nz_bottom_um = 1.3761\n",
        "name = \"met1\"\ngds_layer = 68\ngds_datatype = 20\nz_bottom_um = 1.4761\n",
    );
    assert_eq!(text.matches(from).count(), 1);
    let stackup = std::env::temp_dir().join(format!("pex-magic-{}-met1.toml", std::process::id()));
    fs::write(&stackup, text.replace(from, to)).unwrap();
    let numbers = extract(&stackup, "raised");
    fs::remove_file(&stackup).unwrap();

    let reference = reference();
    let recorded = Numbers::recorded(&reference["pex"]["runs"]["primary"]);
    let departures = numbers.departures(&recorded);
    println!("{}", departures.join("\n"));
    let largest = recorded
        .coupling
        .iter()
        .map(|(pair, value)| (numbers.coupling[pair] / value - 1.0).abs())
        .fold(0.0, f64::max);
    println!("largest change of a coupling: {largest:.3}");
    assert!(!departures.is_empty());
    assert!(largest > 0.05);
    // The bounds against Magic alone do not see it.
    let magic = Numbers::recorded(&reference["magic"]);
    assert_eq!(numbers.outside(&magic), Vec::<String>::new());
}
