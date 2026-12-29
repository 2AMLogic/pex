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
//! surfaces in the slabs are not used here: refining them on eight 10 µm
//! nets until they converge takes far too long.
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
//! *Coupled pair and crossing: the thin sheets and the permittivities
//! explain `pex`, not Magic.* The pair's coupling is 23 % under Magic with
//! thin sheets and 112 % over it with thick surfaces in the uniform
//! dielectric, so the primary agreement is in part a cancellation, and the
//! pair's total moves from -19 % to +57 %. The crossing is 92 % over Magic
//! with thin sheets and 288 % over it with thick surfaces. Both couplings
//! are compared with a thick-wall reference in the next section.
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
//! # The two disputed couplings against a reference
//!
//! **The geometry is cut down**: each case is its two nets alone, with the
//! lines 1 µm long instead of 10 µm (`fixtures/magic-pair.gds`,
//! `magic-crossing.gds`, same widths, gap, layers and pins). A 10 µm thick
//! solve in the slabs is too slow to refine. Magic and `pex` are both run on
//! these files.
//!
//! **Reference**: `pex` with thick walls in the slabs of the stack, over the
//! grounded substrate, default integral tolerance. The meshes, as largest
//! panel (µm) / halvings at the edges, are 0.5/0, then 0.25/0 to 0.25/5.
//! The first three (20, 56, 176 panels) are solved both in the slabs and in
//! a uniform dielectric of 3.9; the ratio of the two couplings differs by at
//! most 0.05 % between them. All seven are solved in the uniform dielectric.
//! The reference is that ratio on the 176-panel mesh times the limit of the
//! uniform series, extrapolated from its levels up to 0.25/4 (1184 panels).
//! The error is twice the extrapolated step plus the spread of the ratio,
//! times the limit. The 0.25/5 level (1712 panels) is left out of the
//! extrapolation and falls between its last level and its limit.
//!
//! | coupling, aF | pair `cpa-cpb` | crossing `xa-xb` |
//! |---|---|---|
//! | reference | 128.4 ± 0.4 | 73.2 ± 0.2 |
//! | Magic | 48.9 (-62 %) | 29.4 (-60 %) |
//! | `pex`, thick, uniform 3.9, finest | 112.5 (-12 %) | 64.1 (-12 %) |
//! | `pex`, thin sheets in the slabs, refined | 35.9 (-72 %) | 20.3 (-72 %) |
//! | `pex`, thin sheets in the slabs, primary | 32.0 (-75 %) | 18.5 (-75 %) |
//!
//! | difference of `pex` from the reference, aF | pair | crossing |
//! |---|---|---|
//! | no side walls (refined thin sheets - reference) | -92.5 | -53.0 |
//! | coarse thin mesh (primary - refined thin) | -3.9 | -1.8 |
//! | permittivities replaced by 3.9 (uniform, finest - reference) | -15.9 | -9.1 |
//!
//! For `pex`, then, the metal thickness is most of the answer and the
//! permittivities of the stack a further 12 %. The reference is not a
//! measurement: it has the stack's simplifications (flat films, square
//! metal corners, no conformal dielectric), which its error does not cover.
//!
//! **Magic's difference, -79.5 aF on the pair and -43.8 aF on the crossing,
//! is unexplained.** It is far beyond the reference error. The one known
//! difference in model is that Magic applies fitted rules instead of solving
//! the field, and how much of the gap comes from the form of the rules, their
//! fitted values or the stack behind them was not determined. A hand estimate points the same way
//! for the pair: its two facing side walls alone, as a plane capacitor of
//! 1 by 0.36 µm, 0.2 µm apart, in εᵣ 4.5, hold 71.7 aF, above Magic's 48.9.
//! Magic's technology file was not read, so what its rules assume there is
//! not known. Its pair coupling is 48.89 aF per µm at 1, 2, 5 and 10 µm; its
//! crossing coupling is 29.4, 39.9, 46.9 and 49.2 aF at those lengths.
//!
//! Reproduce with
//! `PDK_ROOT=$HOME/.ciel python3 scripts/magic-reference.py short --work <empty dir>`
//! after `cargo build --release -p pex`, and print every level with
//! `python3 scripts/magic-reference.py short-table`. The test recomputes the
//! reference from the recorded series, and repeats the primary run, the
//! coarsest thick one and one uniform one of each case. The length series of
//! Magic is not recorded in the fixture.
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
    run_pex(
        "magic-layout.gds",
        "magic-map.json",
        stackup,
        options,
        label,
    )
}

/// Runs the `pex` command on a committed layout.
fn run_pex(layout: &str, map: &str, stackup: &Path, options: &str, label: &str) -> Numbers {
    let summary =
        std::env::temp_dir().join(format!("pex-magic-{}-{label}.json", std::process::id()));
    let output = Command::new(env!("CARGO_BIN_EXE_pex"))
        .arg("--layout")
        .arg(fixture(layout))
        .arg("--layer-map")
        .arg(fixture(map))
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

/// Meshes solved in a uniform dielectric (`uniform_0` …), and how many of
/// them, from the coarsest, also in the slabs of the stack (`thick_0` …).
const UNIFORM_LEVELS: usize = 7;
const THICK_LEVELS: usize = 3;

/// Bounds on `(x - reference) / reference`.
type Bounds = (f64, f64);

/// The cut-down cases: the name, the disputed pair, and the bounds of its
/// coupling for Magic, the primary run (thin sheets), the refined thin
/// sheets and the finest thick solve in the uniform dielectric.
const SHORT: [(&str, &str, [Bounds; 4]); 2] = [
    (
        "pair",
        "cpa-cpb",
        [
            (-0.63, -0.61),
            (-0.76, -0.74),
            (-0.73, -0.71),
            (-0.13, -0.12),
        ],
    ),
    (
        "crossing",
        "xa-xb",
        [
            (-0.61, -0.59),
            (-0.76, -0.74),
            (-0.73, -0.71),
            (-0.13, -0.12),
        ],
    ),
];

fn coupling(run: &Value, pair: &str) -> f64 {
    run["coupling_capacitance_af"][pair].as_f64().unwrap()
}

/// The limit of a series from its last two changes, taken as geometric.
fn extrapolate(values: &[f64]) -> f64 {
    let n = values.len();
    let (first, last) = (values[n - 2] - values[n - 3], values[n - 1] - values[n - 2]);
    let ratio = last / first;
    assert!(ratio > 0.0 && ratio < 0.75, "no convergence: {values:?}");
    values[n - 1] + last * ratio / (1.0 - ratio)
}

#[test]
fn the_recorded_reference_follows_from_its_refinement_series() {
    let reference = reference();
    for (name, pair, bounds) in SHORT {
        let case = &reference["short"][name];
        let runs = &case["pex"]["runs"];
        let at = |run: String| coupling(&runs[run], pair);
        let uniform: Vec<f64> = (0..UNIFORM_LEVELS)
            .map(|i| at(format!("uniform_{i}")))
            .collect();
        let ratios: Vec<f64> = (0..THICK_LEVELS)
            .map(|i| at(format!("thick_{i}")) / uniform[i])
            .collect();
        let spread = ratios.iter().copied().fold(f64::MIN, f64::max)
            - ratios.iter().copied().fold(f64::MAX, f64::min);
        assert!(spread < 1e-3, "{name}: {ratios:?}");

        let used = &uniform[..UNIFORM_LEVELS - 1];
        let limit = extrapolate(used);
        let left = (limit - used[used.len() - 1]).abs();
        let value = ratios[THICK_LEVELS - 1] * limit;
        let error = 2.0 * ratios[THICK_LEVELS - 1] * left + limit * spread;
        for (key, expected) in [("value_af", value), ("error_af", error)] {
            let recorded = case["reference"][key].as_f64().unwrap();
            assert!((recorded - expected).abs() < 1e-9 * value, "{name} {key}");
        }
        assert!(error < 0.01 * value, "{name}: {error} of {value}");

        // Controls of the extrapolation: the finer level left out of it lies
        // within its last step, and one level fewer gives the same limit.
        assert!((uniform[UNIFORM_LEVELS - 1] - limit).abs() < left);
        assert!((extrapolate(&used[..used.len() - 1]) - limit).abs() < left);

        let finest_uniform = &runs[format!("uniform_{}", UNIFORM_LEVELS - 1)];
        for (run, (low, high)) in [
            &case["magic"],
            &runs["primary"],
            &runs["thin"],
            finest_uniform,
        ]
        .into_iter()
        .zip(bounds)
        {
            let difference = coupling(run, pair) / value - 1.0;
            println!("{name}: {difference:+.3}");
            assert!((low..=high).contains(&difference), "{name}: {difference}");
            // Each difference is well beyond the reference error.
            assert!((coupling(run, pair) - value).abs() > 5.0 * error);
        }
    }

    // The hand estimate of the pair: the facing side walls alone, as a plane
    // capacitor of 1 by 0.36 um, 0.2 um apart, in the permittivity of 4.5.
    let walls_af = 8.854_187_8e-12 * 4.5 * 1e-6 * 0.36e-6 / 0.2e-6 * 1e18;
    let pair = &reference["short"]["pair"];
    assert!(coupling(&pair["magic"], "cpa-cpb") < walls_af);
    assert!(walls_af < pair["reference"]["value_af"].as_f64().unwrap());
}

#[test]
fn pex_holds_to_the_cut_down_cases() {
    let reference = reference();
    for (name, _, _) in SHORT {
        for run in ["primary", "thick_0", "uniform_2"] {
            let recorded = &reference["short"][name]["pex"]["runs"][run];
            let numbers = run_pex(
                &format!("magic-{name}.gds"),
                &format!("magic-{name}-map.json"),
                &fixture("sky130-stackup.toml"),
                recorded["options"].as_str().unwrap(),
                &format!("{name}-{run}"),
            );
            assert_eq!(
                numbers.departures(&Numbers::recorded(recorded)),
                Vec::<String>::new(),
                "{name} {run}"
            );
        }
    }
}
