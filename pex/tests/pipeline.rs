//! Acceptance tests for `pex::pipeline`, the layout model to a reduced RC
//! network with its SPEF file, its SPICE subcircuit and its JSON summary,
//! and for the `pex` command that drives it.
//!
//! Every length is a micrometre, drawn in a database unit of 1 nm. The
//! capacitances are in farads, the resistances in ohms and the currents in
//! amperes. The model is two nets across two layers: `in`, a run on `M1`
//! joined through a cut to a run on `M2`, and `out`, a run on `M2` beside
//! it that it couples to; `in` has the port `in` and the pin `A` of the
//! instance `U1`, and `out` the pin `Z` of `U1` and the port `out`. The
//! medium is a dielectric of 3.9 over a ground plane, the surfaces are of
//! finite thickness, the panels and the cells are at most 1 µm.
//!
//! Every direct-current matrix here is a Schur complement of the nodal
//! conductance matrix of a network over its internal nodes, built from the
//! elements by this file's own code and solved by [`solve_dense`], so that
//! the oracles stay independent of the library: the pins of a net draw what
//! the reduction keeps and what the summary reports, before and after it.
//! With ngspice on `PATH`, the written subcircuit is run: the port
//! currents at a low frequency are those of the direct-current solves, and
//! with every port at one volt the current is that of the total
//! capacitance to ground. With `openroad` on `PATH`, OpenSTA reads the
//! written SPEF file through `read_spef` and annotates every net; the
//! capture of the run is committed, as `pex/tests/spef.rs` does. Both
//! checks skip where the program is absent. To refresh the committed
//! capture with the `openroad` on `PATH`, set `PEX_PIPELINE_SPEF_CAPTURE` to
//! a file path and run the OpenSTA test with `--nocapture`.
//!
//! The capacitance is solved densely below 8192 panels and window by
//! window above them. A bus of lines, every one a net with two ports, is
//! extracted both ways: a small one in every run, and one of 8000 panels,
//! just below the limit, in a release run, since its dense solve takes
//! minutes unoptimized. So does a bus of 24,576 panels through the
//! windowed path. `cargo test --release -p pex --test pipeline -- \
//! --ignored --nocapture` runs the two and prints their times; `/usr/bin/time
//! -v` around it gives the peak memory of each path.

use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

mod common;

#[path = "common/network.rs"]
mod network;
#[path = "common/openroad.rs"]
mod openroad;

use common::{ngspice_on_path, ngspice_raw, parse_raw};
use network::{capacitance, check_invariants, conductance, index, solve_dense};
use openroad::{liberty, openroad_output, openroad_version, LEF};
use pex::capacitance::{
    mesh as cut_panels, solve_windowed, Boundary, Medium, SolveControl, SurfaceConvention,
    WindowControl,
};
use pex::layout::{Cut, Direction, Layout, Pin, PinKind, Shape};
use pex::pipeline::{
    Code, Dielectric, Error, Extraction, NetSummary, Options, Solve, Summary, Temperature, Warning,
    DEFAULT_HALO_UM, DEFAULT_SECTION_UM, DEFAULT_THREADS,
};
use pex::reduce::{Kind, Network};
use pex::resistance::Point;
use pex::stackup::{ConductorLayer, LayerKind, Stackup, TemperatureError, ViaLayer};

const DBU_UM: f64 = 0.001;
const EPSILON_R: f64 = 3.9;
const LIMIT: usize = 8192;

// The fixtures.

fn dbu(um: f64) -> i64 {
    (um / DBU_UM).round() as i64
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point> {
    vec![
        Point::new(dbu(x0), dbu(y0)),
        Point::new(dbu(x1), dbu(y0)),
        Point::new(dbu(x1), dbu(y1)),
        Point::new(dbu(x0), dbu(y1)),
    ]
}

fn conductor(name: &str, gds_layer: u32, z: f64, sheet: f64, bias: f64) -> ConductorLayer {
    ConductorLayer {
        name: name.into(),
        gds_layer,
        gds_datatype: 20,
        z_bottom_um: z,
        thickness_um: 0.3,
        sheet_resistance_ohm_per_sq: sheet,
        etch_bias_um: bias,
        tc1_per_k: None,
        tc2_per_k2: None,
    }
}

/// The stackup with a reference temperature of 25 °C and a linear
/// coefficient on every layer, different from layer to layer: M1 0.003,
/// M2 0.002 and the via 0.001 per kelvin, so that at 125 °C, 100 K on,
/// they scale by 1.3, 1.2 and 1.1.
fn coefficient_stackup(bias: f64) -> Stackup {
    let mut stackup = stackup(bias);
    stackup.reference_temperature_c = Some(25.0);
    stackup.conductors[0].tc1_per_k = Some(0.003);
    stackup.conductors[1].tc1_per_k = Some(0.002);
    stackup.vias[0].tc1_per_k = Some(0.001);
    stackup
}

/// `M1` at 0.5 µm of 0.1 ohm per square, `M2` at 1.3 µm of 0.05, a via
/// layer of 2 ohm and 1 µm a cut, every conductor etched by `bias`.
fn stackup(bias: f64) -> Stackup {
    Stackup {
        dielectrics: vec![],
        conductors: vec![
            conductor("M1", 68, 0.5, 0.1, bias),
            conductor("M2", 69, 1.3, 0.05, bias),
        ],
        vias: vec![ViaLayer {
            lower: "M1".into(),
            upper: "M2".into(),
            resistance_per_cut_ohm: 2.0,
            cut_width_um: 1.0,
            tc1_per_k: None,
            tc2_per_k2: None,
        }],
        reference_temperature_c: None,
    }
}

fn shape(layer: &str, net: Option<&str>, outline: Vec<Point>) -> Shape {
    Shape {
        layer: layer.into(),
        floating: false,
        net: net.map(str::to_owned),
        outline,
        holes: Vec::new(),
    }
}

fn cut(x: f64, y: f64) -> Cut {
    Cut {
        via: 0,
        centre: Point::new(dbu(x), dbu(y)),
    }
}

/// A pin whose patch is the square micrometre at `(x, y)`.
fn pin(name: &str, kind: PinKind, direction: Direction, layer: &str, x: f64, y: f64) -> Pin {
    Pin {
        name: name.into(),
        kind,
        direction,
        layer: layer.into(),
        min: Point::new(dbu(x), dbu(y)),
        max: Point::new(dbu(x + 1.0), dbu(y + 1.0)),
    }
}

fn port(name: &str, direction: Direction, layer: &str, x: f64, y: f64) -> Pin {
    pin(name, PinKind::Port, direction, layer, x, y)
}

fn instance(name: &str, path: &[&str], direction: Direction, layer: &str, x: f64, y: f64) -> Pin {
    pin(
        name,
        PinKind::Instance {
            path: path.iter().map(|level| (*level).to_string()).collect(),
        },
        direction,
        layer,
        x,
        y,
    )
}

fn layout(shapes: Vec<Shape>, cuts: Vec<Cut>, pins: Vec<Pin>) -> Layout {
    Layout {
        dbu_um: DBU_UM,
        shapes,
        cuts,
        pins,
    }
}

/// The model: `in` on `M1` from 0 to 10 µm and on `M2` from 8 to 20 µm,
/// joined by a cut at 9 µm; `out` on `M2` from 12 to 22 µm, 2 µm above
/// the run of `in`, so that the two couple.
fn two_nets() -> Layout {
    layout(
        vec![
            shape("M1", Some("in"), rect(0.0, 0.0, 10.0, 2.0)),
            shape("M2", Some("in"), rect(8.0, 0.0, 20.0, 2.0)),
            shape("M2", Some("out"), rect(12.0, 4.0, 22.0, 6.0)),
        ],
        vec![cut(9.0, 1.0)],
        vec![
            port("in", Direction::Input, "M1", 0.5, 0.5),
            instance("A", &["U1"], Direction::Input, "M2", 18.5, 0.5),
            instance("Z", &["U1"], Direction::Output, "M2", 12.5, 4.5),
            port("out", Direction::Output, "M2", 20.5, 4.5),
        ],
    )
}

/// A bus of `count` lines on `M1` along `x`, `length` micrometres long and
/// `width` wide, the `i`th from the bottom at `i · pitch` micrometres, each
/// the net `n{i:03}` with the ports `a{i:03}` and `b{i:03}` on the quarter
/// micrometre at either end of its line, so that every conductor is a net.
fn bus(count: usize, length: f64, width: f64, pitch: f64) -> Layout {
    let mut shapes = Vec::with_capacity(count);
    let mut pins = Vec::with_capacity(2 * count);
    for i in 0..count {
        let y = i as f64 * pitch;
        shapes.push(shape(
            "M1",
            Some(&format!("n{i:03}")),
            rect(0.0, y, length, y + width),
        ));
        for (side, x) in [("a", 0.0), ("b", length - 0.25)] {
            pins.push(Pin {
                name: format!("{side}{i:03}"),
                kind: PinKind::Port,
                direction: Direction::InOut,
                layer: "M1".into(),
                min: Point::new(dbu(x), dbu(y)),
                max: Point::new(dbu(x + 0.25), dbu(y + width)),
            });
        }
    }
    layout(shapes, vec![], pins)
}

/// The model in the JSON form the command reads.
const JSON: &str = r#"{ "dbu_um": 0.001,
    "shapes": [
      { "layer": "M1", "net": "in",  "outline": [[0, 0], [10000, 0], [10000, 2000], [0, 2000]] },
      { "layer": "M2", "net": "in",  "outline": [[8000, 0], [20000, 0], [20000, 2000], [8000, 2000]] },
      { "layer": "M2", "net": "out", "outline": [[12000, 4000], [22000, 4000], [22000, 6000], [12000, 6000]] }
    ],
    "cuts": [ { "via": 0, "centre": [9000, 1000] } ],
    "pins": [
      { "name": "in",  "kind": "port",     "direction": "input",  "layer": "M1",
        "min": [500, 500],     "max": [1500, 1500] },
      { "name": "A",   "kind": "instance", "path": ["U1"], "direction": "input",
        "layer": "M2", "min": [18500, 500], "max": [19500, 1500] },
      { "name": "Z",   "kind": "instance", "path": ["U1"], "direction": "output",
        "layer": "M2", "min": [12500, 4500], "max": [13500, 5500] },
      { "name": "out", "kind": "port",     "direction": "output", "layer": "M2",
        "min": [20500, 4500], "max": [21500, 5500] }
    ]
  }"#;

const STACKUP_JSON: &str = r#"{ "dielectrics": [], "conductors": [
      { "name": "M1", "gds_layer": 68, "gds_datatype": 20, "z_bottom_um": 0.5,
        "thickness_um": 0.3, "sheet_resistance_ohm_per_sq": 0.1, "etch_bias_um": 0.0 },
      { "name": "M2", "gds_layer": 69, "gds_datatype": 20, "z_bottom_um": 1.3,
        "thickness_um": 0.3, "sheet_resistance_ohm_per_sq": 0.05, "etch_bias_um": 0.0 }
    ],
    "vias": [ { "lower": "M1", "upper": "M2", "resistance_per_cut_ohm": 2.0, "cut_width_um": 1.0 } ]
  }"#;

/// Finite-thickness surfaces, panels and cells of at most 1 µm, the design
/// `top`, no reduction.
fn options() -> Options {
    Options {
        panels: pex::capacitance::MeshControl {
            max_edge_um: 1.0,
            edge_grading: 0,
        },
        sheets: pex::resistance::MeshControl {
            max_cell: 1000.0,
            regions: Vec::new(),
        },
        ..Options::default()
    }
}

fn dielectric() -> Dielectric {
    Dielectric::Homogeneous(Medium {
        epsilon_r: EPSILON_R,
        boundary: Boundary::GroundPlane { z_um: 0.0 },
    })
}

fn run(layout: &Layout, options: &Options) -> Extraction {
    pex::pipeline::extract(layout, &stackup(0.0), &dielectric(), options).unwrap()
}

/// The model extracted, unreduced.
fn model() -> Extraction {
    run(&two_nets(), &options())
}

// The oracles.

/// The direct-current conductance matrix among the `pins` of `network`,
/// by node index: the Schur complement of its nodal conductance matrix
/// over every other node, ground neither a pin nor eliminated.
fn schur(network: &Network, ports: &[usize]) -> Vec<Vec<f64>> {
    let g = conductance(network);
    let internal: Vec<usize> = (0..network.nodes().len())
        .filter(|k| !ports.contains(k))
        .collect();
    let matrix: Vec<Vec<f64>> = internal
        .iter()
        .map(|&i| internal.iter().map(|&j| g[i][j]).collect())
        .collect();
    let mut result = vec![vec![0.0; ports.len()]; ports.len()];
    for (c, &p) in ports.iter().enumerate() {
        let rhs: Vec<f64> = internal.iter().map(|&i| g[i][p]).collect();
        let x = solve_dense(&matrix, &rhs);
        for (r, &q) in ports.iter().enumerate() {
            result[r][c] = g[q][p]
                - internal
                    .iter()
                    .zip(&x)
                    .map(|(&i, &v)| g[q][i] * v)
                    .sum::<f64>();
        }
    }
    result
}

/// The indices of the `names` in `network`.
fn pin_indices(network: &Network, names: &[&str]) -> Vec<usize> {
    names.iter().map(|name| index(network, name)).collect()
}

/// The largest absolute entry of `matrix`.
fn largest(matrix: &[Vec<f64>]) -> f64 {
    matrix.iter().flatten().fold(0.0, |m, v| m.max(v.abs()))
}

/// Checks a network against the invariants within `1e-12` of its largest
/// element of each kind.
fn check(network: &Network) {
    let scale = |conductance: bool| {
        network
            .elements()
            .iter()
            .filter(|e| {
                matches!(
                    (conductance, e.kind),
                    (true, Kind::Conductance(_)) | (false, Kind::Capacitance(_))
                )
            })
            .map(|e| e.kind.value())
            .fold(0.0, f64::max)
    };
    check_invariants(network, 1e-12 * scale(true), 1e-12 * scale(false));
}

fn close(actual: f64, expected: f64, relative: f64) -> bool {
    (actual - expected).abs() <= relative * expected.abs().max(f64::MIN_POSITIVE)
}

/// The net of the summary by name.
fn net<'a>(summary: &'a Summary, name: &str) -> &'a NetSummary {
    summary
        .nets
        .iter()
        .find(|net| net.name == name)
        .expect("the net")
}

/// The total capacitance of `net` as a SPEF file totals a block: its
/// capacitance to ground and, at its full value, to each other net.
fn total(net: &NetSummary) -> f64 {
    net.ground_capacitance_f + net.coupling_capacitance_f.values().sum::<f64>()
}

/// The summary `found` against the summary `reference` of the same nets,
/// each in the order of its nets: the largest relative difference of a
/// net's total capacitance, and of a coupling over the geometric mean of
/// the reference totals of its two nets, the normalization of the tables of
/// `pex::capacitance::windowed`. A coupling one summary lacks is zero.
fn differences(reference: &Summary, found: &Summary) -> (f64, f64) {
    fn by_name(summary: &Summary) -> BTreeMap<&str, &NetSummary> {
        summary
            .nets
            .iter()
            .map(|net| (net.name.as_str(), net))
            .collect()
    }
    let (reference, found) = (by_name(reference), by_name(found));
    assert!(reference.keys().eq(found.keys()));
    let coupling =
        |net: &NetSummary, to: &str| net.coupling_capacitance_f.get(to).copied().unwrap_or(0.0);
    let mut worst = (0.0f64, 0.0f64);
    for (name, other) in &reference {
        let net = found[name];
        worst.0 = worst
            .0
            .max((total(net) - total(other)).abs() / total(other));
        let others: HashSet<&str> = net
            .coupling_capacitance_f
            .keys()
            .chain(other.coupling_capacitance_f.keys())
            .map(String::as_str)
            .collect();
        for to in others {
            let scale = (total(other) * total(reference[to])).sqrt();
            worst.1 = worst
                .1
                .max((coupling(net, to) - coupling(other, to)).abs() / scale);
        }
    }
    worst
}

/// The blocks of a SPEF file by net name: the `*D_NET` total in femtofarads
/// and the counts of its `*CONN`, `*CAP` and `*RES` records.
fn blocks(spef: &str) -> BTreeMap<String, (f64, usize, usize, usize)> {
    let mut blocks = BTreeMap::new();
    let mut name = String::new();
    let mut section = "";
    for line in spef.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.is_empty() {
            continue;
        }
        match t[0] {
            "*D_NET" => {
                name = t[1].to_owned();
                blocks.insert(name.clone(), (t[2].parse().unwrap(), 0, 0, 0));
                section = "";
            }
            "*CONN" | "*CAP" | "*RES" => section = t[0],
            "*END" => section = "",
            "*P" | "*I" => {
                let block = blocks.get_mut(&name).unwrap();
                block.1 += 1;
                assert_eq!(section, "*CONN", "{line}");
            }
            _ if section.is_empty() => {}
            _ => {
                let block = blocks.get_mut(&name).unwrap();
                match section {
                    "*CAP" => block.2 += 1,
                    "*RES" => block.3 += 1,
                    _ => panic!("{line}"),
                }
            }
        }
    }
    blocks
}

/// The ports of the written subcircuit, in the order of its `.subckt` card.
fn ports(spice: &str) -> Vec<String> {
    spice
        .lines()
        .find(|line| line.starts_with(".subckt "))
        .expect("a .subckt card")
        .split_whitespace()
        .skip(2)
        .map(str::to_owned)
        .collect()
}

/// A deck of `subckt`, the written subcircuit, with a voltage source from
/// each port to ground at its element of `volts`, whose currents through the
/// sources are written to `raw` by an AC analysis over the decade from
/// `frequency`; its first point is at `frequency`.
fn deck(subckt: &str, ports: &[String], volts: &[f64], frequency: f64, raw: &Path) -> String {
    let mut deck = String::from("* pex::pipeline acceptance test\n");
    deck.push_str(subckt);
    for (p, (port, volt)) in ports.iter().zip(volts).enumerate() {
        deck.push_str(&format!("Vp{p} {port} 0 DC 0 AC {volt} 0\n"));
    }
    deck.push_str(&format!("XDUT {} dut\n", ports.join(" ")));
    deck.push_str(&format!(
        ".ac dec 10 {frequency} {}\n.control\nrun\nset filetype=ascii\nwrite {}",
        10.0 * frequency,
        raw.display()
    ));
    for p in 0..ports.len() {
        deck.push_str(&format!(" i(vp{p})"));
    }
    deck.push_str("\n.endc\n.end\n");
    deck
}

/// The currents entering the ports of `subckt` in ngspice, as `[real,
/// imaginary]`, at one `frequency`.
fn ngspice_currents(
    subckt: &str,
    ports: &[String],
    volts: &[f64],
    frequency: f64,
) -> Vec<[f64; 2]> {
    let text = ngspice_raw(|raw| deck(subckt, ports, volts, frequency, raw));
    assert!(text.contains("Flags: complex\n"), "{text}");
    let points = parse_raw(&text).points;
    assert!(!points.is_empty(), "{text}");
    assert!(close(points[0][0][0], frequency, 1e-12), "{text}");
    // The first point is the one at the frequency. A sweep of one point
    // alone writes no row in every ngspice, so the deck sweeps a decade.
    // ngspice reports the current through a source
    // from its positive to its negative node, so the current entering the
    // port is its negative.
    points[0][1..].iter().map(|[re, im]| [-re, -im]).collect()
}

// The tests.

#[test]
fn a_two_net_two_layer_model_with_a_cut_is_extracted() {
    let extracted = model();
    let summary = &extracted.summary;
    assert_eq!(Layout::from_json(JSON).unwrap(), two_nets());
    assert_eq!(Stackup::from_json(STACKUP_JSON).unwrap(), stackup(0.0));
    assert_eq!(
        (summary.net_count, summary.port_count, summary.panels),
        (2, 4, 204)
    );
    assert!(summary.warnings.is_empty(), "{:?}", summary.warnings);
    assert_eq!(
        summary.reduction.nodes_after,
        summary.reduction.nodes_before
    );
    assert_eq!(
        summary
            .nets
            .iter()
            .map(|net| net.name.as_str())
            .collect::<Vec<_>>(),
        ["in", "out"]
    );
    let (r#in, out) = (net(summary, "in"), net(summary, "out"));
    assert_eq!(r#in.pins, ["in", "U1:A"]);
    assert_eq!(out.pins, ["U1:Z", "out"]);
    // The run of `in` crosses the cut: its 2 ohm are in its resistance,
    // with 8 µm of M1 and 10 µm of M2, 2 µm wide, on either side.
    let r = r#in.resistance_ohm[0].ohm;
    assert_eq!(
        (
            r#in.resistance_ohm[0].a.as_str(),
            r#in.resistance_ohm[0].b.as_str()
        ),
        ("in", "U1:A")
    );
    assert!((2.2..2.8).contains(&r), "{r} ohm");
    assert!((0.1..0.3).contains(&out.resistance_ohm[0].ohm));
    // The nets couple: `out` lies above the run of `in` on M2.
    assert_eq!(r#in.coupling_capacitance_f.len(), 1);
    assert!(r#in.coupling_capacitance_f["out"] > 0.0);
    // The coupling is in the map of each net, at its full value.
    assert_eq!(
        out.coupling_capacitance_f["in"],
        r#in.coupling_capacitance_f["out"]
    );
    assert!(r#in.ground_capacitance_f > 0.0 && out.ground_capacitance_f > 0.0);
    // The network is the summary's: its nodes are on the nets, its pins kept.
    let network = &extracted.network;
    assert_eq!(network.nodes().len(), r#in.nodes + out.nodes);
    let kept: Vec<&str> = network
        .nodes()
        .iter()
        .filter(|node| node.keep)
        .map(|node| node.name.as_str())
        .collect();
    assert_eq!(kept, ["in", "U1:A", "U1:Z", "out"]);

    // The SPEF file: one block per net, a connection per pin with its
    // kind and direction, and each total the capacitances of its net.
    let spef = extracted.spef().unwrap();
    assert!(spef.contains("*D_NET in "), "{spef}");
    for line in ["*P in I", "*I U1:A I", "*I U1:Z O", "*P out O"] {
        assert!(spef.lines().any(|l| l == line), "no {line:?} in:\n{spef}");
    }
    let blocks = blocks(&spef);
    assert_eq!(blocks.len(), 2);
    for n in &summary.nets {
        let (total_ff, conns, _, _) = blocks[&n.name];
        assert_eq!(conns, n.pins.len(), "{}", n.name);
        assert!(close(total_ff, total(n) * 1e15, 1e-12), "{}", n.name);
    }
    // Every element of the network is a record: the resistances and the
    // capacitances to ground of one net, a coupling in the block of each.
    let (ground, coupling, resistors) =
        network
            .elements()
            .iter()
            .fold((0, 0, 0), |(g, c, r), element| {
                match (&element.b, element.kind) {
                    (None, Kind::Capacitance(_)) => (g + 1, c, r),
                    (Some(_), Kind::Capacitance(_)) => (g, c + 1, r),
                    (_, Kind::Conductance(_)) => (g, c, r + 1),
                }
            });
    let records: (usize, usize, usize) = blocks
        .values()
        .fold((0, 0, 0), |(a, b, c), (_, x, y, z)| (a + x, b + y, c + z));
    assert_eq!(records, (4, ground + 2 * coupling, resistors));

    // The SPICE subcircuit has the pins as its ports and a card per element.
    let spice = extracted.spice("dut").unwrap();
    assert_eq!(ports(&spice), ["in", "U1_A", "U1_Z", "out"]);
    let cards = spice
        .lines()
        .filter(|line| line.starts_with('R') || line.starts_with('C'))
        .count();
    assert_eq!(cards, network.elements().len());

    // The JSON summary names the design, the nets and their pins.
    let json = extracted.json().unwrap();
    assert!(
        json.starts_with("{\n  \"schema\": \"pex-layout-extraction\",\n"),
        "{json}"
    );
    assert!(
        json.ends_with("}\n") && json.contains("\"port_count\": 4,"),
        "{json}"
    );
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert_eq!(
        value["nets"][0]["coupling_capacitance_f"]["out"].as_f64(),
        Some(r#in.coupling_capacitance_f["out"])
    );
    assert_eq!(value["nets"][1]["resistance_ohm"][0]["b"], "out");
}

#[test]
fn the_network_holds_the_invariants_and_its_dc_behaviour_before_and_after_reduction() {
    let full = model();
    let mut reduced = options();
    reduced.threshold_s = 1e-16;
    let reduced = run(&two_nets(), &reduced);
    assert!(reduced.summary.reduction.nodes_after < full.summary.reduction.nodes_before);
    assert!(reduced.summary.reduction.nodes_after >= 4);
    assert_eq!(
        reduced.summary.reduction.nodes_before,
        full.summary.reduction.nodes_before
    );
    for extracted in [&full, &reduced] {
        check(&extracted.network);
    }
    // Every pin is a kept node in both, and the summary's node counts are
    // the network's.
    for extracted in [&full, &reduced] {
        for n in &extracted.summary.nets {
            let count = extracted
                .network
                .nodes()
                .iter()
                .filter(|node| {
                    node.name.starts_with(&format!("{}:", n.name)) || n.pins.contains(&node.name)
                })
                .count();
            assert_eq!(count, n.nodes, "{}", n.name);
        }
    }
    // At direct current the pins of each net draw the same before and
    // after, the other net floating as it only couples; and the summary's
    // resistance is that of the network, the inverse of the conductance
    // between the two pins of a floating net.
    let names = ["in", "U1:A", "U1:Z", "out"];
    let before = schur(&full.network, &pin_indices(&full.network, &names));
    let after = schur(&reduced.network, &pin_indices(&reduced.network, &names));
    let scale = largest(&before);
    for r in 0..4 {
        for c in 0..4 {
            assert!(
                close(after[r][c], before[r][c], 1e-9),
                "({r}, {c}): {} against {}",
                after[r][c],
                before[r][c]
            );
        }
    }
    for (net, indexes) in [
        (net(&full.summary, "in"), [0, 1]),
        (net(&full.summary, "out"), [2, 3]),
    ] {
        let g = |m: &[Vec<f64>], r: usize, c: usize| m[indexes[r]][indexes[c]];
        for m in [&before, &after] {
            assert!(close(g(m, 0, 1), -g(m, 0, 0), 1e-9), "a floating pair");
            let r = 1.0 / g(m, 0, 0);
            assert!(
                close(r, net.resistance_ohm[0].ohm, 1e-9),
                "{r} against {}",
                net.resistance_ohm[0].ohm
            );
        }
    }
    // No direct-current path joins the two nets or reaches ground: the
    // rows of the pins of one net sum to nothing, and the entries between
    // the nets are nothing.
    for (r, row) in before.iter().enumerate() {
        assert!(row.iter().sum::<f64>().abs() <= 1e-9 * scale, "{r}");
    }
    assert!([before[0][2], before[0][3], before[1][2], before[1][3]]
        .iter()
        .all(|v| v.abs() <= 1e-9 * scale));
    // The capacitance matrix of each network sums, over its entries, to
    // the capacitance to ground of the summary, before and after.
    let c_before = capacitance(&full.network);
    let c_after = capacitance(&reduced.network);
    let sum = |m: &[Vec<f64>]| m.iter().flatten().sum::<f64>();
    let ground = |e: &Extraction| {
        e.summary
            .nets
            .iter()
            .map(|n| n.ground_capacitance_f)
            .sum::<f64>()
    };
    assert!(
        close(sum(&c_before), ground(&full), 1e-12),
        "{} against {}",
        sum(&c_before),
        ground(&full)
    );
    assert!(close(sum(&c_after), ground(&reduced), 1e-12));
    assert!(close(sum(&c_after), sum(&c_before), 1e-9));
}

#[test]
fn a_net_with_no_pin_is_a_warning_not_a_loss() {
    let input = layout(
        vec![
            shape("M1", Some("in"), rect(0.0, 0.0, 10.0, 2.0)),
            shape("M2", Some("plane"), rect(-10.0, -10.0, 30.0, 20.0)),
        ],
        vec![],
        vec![
            port("in", Direction::Input, "M1", 0.5, 0.5),
            port("out", Direction::Output, "M1", 8.5, 0.5),
        ],
    );
    let extracted = run(&input, &options());
    let summary = &extracted.summary;
    assert_eq!((summary.net_count, summary.port_count), (1, 2));
    assert_eq!(summary.nets[0].name, "in");
    assert_eq!(
        summary.warnings,
        vec![Warning::TooFewPins {
            net: "plane".into(),
            pins: 0
        }]
    );
    assert_eq!(summary.warnings[0].code(), Code::TooFewPins);
    assert!(summary.warnings[0]
        .to_string()
        .contains("net `plane` has 0 pins"));
    let spef = extracted.spef().unwrap();
    let file = blocks(&spef);
    assert_eq!(file.keys().map(String::as_str).collect::<Vec<_>>(), ["in"]);
    assert_eq!(ports(&extracted.spice("dut").unwrap()), ["in", "out"]);
    let json = extracted.json().unwrap();
    assert!(json.contains(r#""code": "too_few_pins""#), "{json}");
    assert!(json.contains(r#""net": "plane""#), "{json}");
    // A layout of such nets alone gives files with no net and no port.
    let alone = layout(
        vec![shape("M1", Some("plane"), rect(0.0, 0.0, 6.0, 2.0))],
        vec![],
        vec![],
    );
    let extracted = run(&alone, &options());
    assert_eq!(extracted.network.nodes().len(), 0);
    assert_eq!(
        (extracted.summary.net_count, extracted.summary.port_count),
        (0, 0)
    );
    assert_eq!(extracted.summary.warnings.len(), 1);
    assert_eq!(blocks(&extracted.spef().unwrap()).len(), 0);
    assert!(extracted
        .spice("dut")
        .unwrap()
        .contains(".subckt dut\n.ends dut\n"));
}

/// The model of [`two_nets`] with `tip`, a stub on `M2` of one port beside
/// `out`, and `plane`, metal on `M1` under them with no pin. With
/// `pinned` false `tip` has no pin either.
fn stubbed(pinned: bool) -> Layout {
    let mut input = two_nets();
    input.shapes.extend([
        shape("M2", Some("tip"), rect(12.0, 8.0, 20.0, 10.0)),
        shape("M1", Some("plane"), rect(12.0, 3.0, 22.0, 9.0)),
    ]);
    if pinned {
        input
            .pins
            .push(port("tip", Direction::InOut, "M2", 12.5, 8.5));
    }
    input
}

#[test]
fn a_net_with_one_pin_is_extracted_into_every_file() {
    let extracted = run(&stubbed(true), &options());
    let summary = &extracted.summary;
    assert_eq!(summary.net_count, 3);
    assert_eq!(
        summary.warnings,
        vec![Warning::TooFewPins {
            net: "plane".into(),
            pins: 0
        }]
    );
    check(&extracted.network);
    let tip = net(summary, "tip");
    assert_eq!(tip.pins, ["tip"]);
    assert!(tip.resistance_ohm.is_empty());
    assert!(tip.nodes > 1, "a distributed network: {}", tip.nodes);
    assert!(tip.ground_capacitance_f > 0.0);
    // Each coupling is alike in the maps of both nets.
    for other in ["in", "out"] {
        let there = tip.coupling_capacitance_f[other];
        assert!(there > 0.0);
        assert_eq!(there, net(summary, other).coupling_capacitance_f["tip"]);
    }
    let spef = extracted.spef().unwrap();
    let (total_ff, connections, capacitors, resistors) = blocks(&spef)["tip"];
    assert!(close(total_ff, total(tip) * 1e15, 1e-6), "{total_ff}");
    assert_eq!(connections, 1);
    assert!(capacitors > 0 && resistors > 0, "{spef}");
    assert!(ports(&extracted.spice("dut").unwrap()).contains(&"tip".to_string()));
    let json = extracted.json().unwrap();
    assert!(json.contains(r#""name": "tip""#), "{json}");

    // Without its pin, what the neighbours had to `tip` is to ground.
    let without = run(&stubbed(false), &options());
    assert_eq!(without.summary.net_count, 2);
    for other in ["in", "out"] {
        let (now, then) = (net(summary, other), net(&without.summary, other));
        assert!(close(
            then.ground_capacitance_f,
            now.ground_capacitance_f + now.coupling_capacitance_f["tip"],
            1e-9
        ));
        assert!(close(total(now), total(then), 1e-9));
    }

    // The pin stays under a reduction, and so does the capacitance.
    let mut reduced = options();
    reduced.threshold_s = 1.0;
    let reduced = run(&stubbed(true), &reduced);
    check(&reduced.network);
    let short = net(&reduced.summary, "tip");
    assert_eq!((short.nodes, short.pins.len()), (1, 1));
    assert!(close(total(short), total(tip), 1e-9));
    reduced.spef().unwrap();
    reduced.spice("dut").unwrap();
}

#[test]
fn the_capacitances_of_a_one_pin_layout_are_the_solved_matrix_on_both_paths() {
    let input = stubbed(true);
    let stackup = stackup(0.0);
    let nets = input.resolve(&stackup).unwrap();
    let medium = Medium {
        epsilon_r: EPSILON_R,
        boundary: Boundary::GroundPlane { z_um: 0.0 },
    };
    for windowed in [false, true] {
        let mut options = options();
        options.windowed = windowed;
        options.windows.halo_um = 2.0;
        options.windows.section_um = 4.0;
        let extracted = run(&input, &options);
        let panels = cut_panels(&nets.geometry(options.surface), &options.panels).unwrap();
        let (conductors, matrix) = if windowed {
            let solve = solve_windowed(&panels, &medium, &options.windows, &options.solve).unwrap();
            (solve.conductors, solve.matrix)
        } else {
            let solve = pex::capacitance::solve(&panels, &medium, &options.solve).unwrap();
            (solve.conductors, solve.matrix)
        };
        let at = |name: &str| conductors.iter().position(|c| c == name).unwrap();
        let largest = (0..matrix.len()).map(|k| matrix[k][k]).fold(0.0, f64::max);
        let near = |a: f64, b: f64| (a - b).abs() <= 1e-9 * largest;
        let names = ["in", "out", "tip"];
        for name in names {
            let found = net(&extracted.summary, name);
            // `plane`, held quiet, counts as ground.
            let ground: f64 = names.iter().map(|other| matrix[at(name)][at(other)]).sum();
            assert!(
                near(found.ground_capacitance_f, ground),
                "{name}: {windowed}"
            );
            for other in names.into_iter().filter(|&other| other != name) {
                let coupling = found
                    .coupling_capacitance_f
                    .get(other)
                    .copied()
                    .unwrap_or(0.0);
                assert!(
                    near(coupling, -matrix[at(name)][at(other)]),
                    "{name} to {other}: {windowed}"
                );
            }
        }
    }
}

#[test]
fn a_layout_whose_only_net_has_one_pin_gives_that_net_and_port() {
    // A wire with a pin at one end, and metal that is all under its pin.
    for (length, resistive) in [(6.0, true), (1.0, false)] {
        let alone = layout(
            vec![shape("M1", Some("stub"), rect(0.0, 0.0, length, 1.0))],
            vec![],
            vec![port("tip", Direction::InOut, "M1", 0.0, 0.0)],
        );
        let extracted = run(&alone, &options());
        check(&extracted.network);
        assert_eq!(
            (extracted.summary.net_count, extracted.summary.port_count),
            (1, 1)
        );
        assert!(extracted.summary.warnings.is_empty());
        let (total_ff, connections, capacitors, resistors) =
            blocks(&extracted.spef().unwrap())["stub"];
        assert!(total_ff > 0.0 && capacitors > 0);
        assert_eq!(connections, 1);
        assert_eq!(resistors > 0, resistive);
        assert_eq!(ports(&extracted.spice("dut").unwrap()), ["tip"]);
        extracted.json().unwrap();
    }
}

#[test]
fn a_one_pin_net_in_two_pieces_is_refused_as_any_net_is() {
    let apart = layout(
        vec![
            shape("M1", Some("stub"), rect(0.0, 0.0, 6.0, 2.0)),
            shape("M1", Some("stub"), rect(0.0, 4.0, 6.0, 6.0)),
        ],
        vec![],
        vec![port("tip", Direction::InOut, "M1", 0.5, 0.5)],
    );
    let found = pex::pipeline::extract(&apart, &stackup(0.0), &dielectric(), &options());
    assert!(matches!(
        found,
        Err(Error::Resistance(
            pex::resistance::Error::UnjoinedLayer { .. }
        ))
    ));
}

/// The square of 10 by 10 µm on `M1`, the net `q`, with the ports `a` and
/// `b` in opposite corners.
fn square() -> Layout {
    layout(
        vec![shape("M1", Some("q"), rect(0.0, 0.0, 10.0, 10.0))],
        vec![],
        vec![
            port("a", Direction::Input, "M1", 0.5, 0.5),
            port("b", Direction::Output, "M1", 8.5, 8.5),
        ],
    )
}

#[test]
fn a_mesh_over_the_dense_limit_takes_the_windowed_path() {
    let square = square();
    let mut options = options();
    options.surface = SurfaceConvention::ThinSheet;
    options.panels.max_edge_um = 0.1;
    assert_eq!(
        options.windows,
        WindowControl {
            halo_um: DEFAULT_HALO_UM,
            section_um: DEFAULT_SECTION_UM,
            threads: DEFAULT_THREADS,
        }
    );
    assert_eq!((DEFAULT_HALO_UM, DEFAULT_SECTION_UM), (5.0, 10.0));
    // One thread by default: the calling thread alone, which starts none.
    assert_eq!(DEFAULT_THREADS, 1);
    let too_large = Error::WindowTooLarge {
        conductor: "q".into(),
        panels: 10_000,
        limit: LIMIT,
    };
    // 10,000 panels, above the dense limit. One tile of the default
    // section holds the whole square and its default halo takes every
    // panel, so its window is the mesh: a typed error, and the same for an
    // infinite halo.
    assert_eq!(
        pex::pipeline::extract(&square, &stackup(0.0), &dielectric(), &options).unwrap_err(),
        too_large
    );
    options.windows = WindowControl {
        halo_um: f64::INFINITY,
        section_um: f64::INFINITY,
        threads: 1,
    };
    assert_eq!(
        pex::pipeline::extract(&square, &stackup(0.0), &dielectric(), &options).unwrap_err(),
        too_large
    );
    // Sections of half a micrometre, each in a window of a tenth around
    // it: the square extracts, by the windowed path.
    options.windows = WindowControl {
        halo_um: 0.1,
        section_um: 0.5,
        threads: 1,
    };
    let extracted = run(&square, &options);
    assert_eq!(extracted.summary.panels, 10_000);
    let Solve::Windowed(windows) = &extracted.summary.solve else {
        panic!("the windowed path, not {:?}", extracted.summary.solve);
    };
    assert_eq!((windows.halo_um, windows.section_um), (0.1, 0.5));
    // Twenty tiles of half a micrometre a side, and the window of a tile
    // away from the edge holds its five columns of panels and two more on
    // either side, less the four panels past its corners; no window holds
    // the whole mesh.
    assert_eq!(windows.windows, 400);
    assert_eq!(windows.largest_window, 9 * 9 - 4);
    assert!(!windows.complete);
    assert!(windows.dropped.is_empty() && windows.asymmetry.is_none());
    check(&extracted.network);
    let json = extracted.json().unwrap();
    assert!(
        json.contains(
            r#"    "path": "windowed",
    "halo_um": 0.1,
    "section_um": 0.5,
    "windows": 400,
    "largest_window": 77,
    "complete": false,
    "dropped": [],
    "asymmetry": null
  }"#
        ),
        "{json}"
    );
    assert!(json.contains(r#""schema_version": 2,"#), "{json}");
    // In panels of half a micrometre, 400, the same square is under the
    // limit: solved densely, and windowed when asked.
    options.panels.max_edge_um = 0.5;
    let dense = run(&square, &options);
    assert_eq!(dense.summary.panels, 400);
    assert_eq!(dense.summary.solve, Solve::Dense);
    assert!(dense.json().unwrap().contains(
        r#""solve": {
    "path": "dense"
  },"#
    ));
    options.windowed = true;
    options.windows.halo_um = f64::INFINITY;
    options.windows.section_um = f64::INFINITY;
    let windowed = run(&square, &options);
    let Solve::Windowed(windows) = &windowed.summary.solve else {
        panic!("the windowed path");
    };
    // One section, whose window is the whole mesh; the JSON writes an
    // infinite control as null.
    assert!(windows.complete);
    assert_eq!(windows.windows, 1);
    let json = windowed.json().unwrap();
    assert!(
        json.contains("\"halo_um\": null") && json.contains("\"section_um\": null"),
        "{json}"
    );
    // The whole conductor in one section makes its window the whole mesh,
    // whatever the halo: the network is the dense one within the roundoff
    // of another order of the panels.
    let (totals, couplings) = differences(&dense.summary, &windowed.summary);
    assert_eq!((totals, couplings), (0.0, 0.0));
}

/// Tolerance of the windowed path against the dense one on the small bus,
/// over the totals of the nets and over the couplings: the measured values
/// are printed and lie below.
const BUS_TOLERANCE: (f64, f64) = (1e-2, 2e-2);

#[test]
fn the_windowed_path_below_the_limit_agrees_with_the_dense_one() {
    // Twenty lines of 10 µm by 0.5 µm at a pitch of 1 µm, thin sheets in
    // cells of 0.5 µm: 400 panels.
    let lines = bus(20, 10.0, 0.5, 1.0);
    let mut options = options();
    options.surface = SurfaceConvention::ThinSheet;
    options.panels.max_edge_um = 0.5;
    options.sheets.max_cell = 500.0;
    let dense = run(&lines, &options);
    assert_eq!((dense.summary.panels, dense.summary.net_count), (400, 20));
    assert_eq!(dense.summary.solve, Solve::Dense);
    // The same bus by the windowed path: a halo of 1.5 µm takes the two
    // lines on either side, in sections of 2.5 µm.
    options.windowed = true;
    options.windows = WindowControl {
        halo_um: 1.5,
        section_um: 2.5,
        threads: 1,
    };
    let windowed = run(&lines, &options);
    let Solve::Windowed(windows) = &windowed.summary.solve else {
        panic!("the windowed path");
    };
    assert_eq!(windows.windows, 80);
    assert!(!windows.complete);
    // The pairs three lines apart or more, 153 of the 190, are dropped,
    // lower name first and in byte order.
    let expected: Vec<[String; 2]> = (0..20)
        .flat_map(|i| (i + 3..20).map(move |j| [format!("n{i:03}"), format!("n{j:03}")]))
        .collect();
    assert!(windows.dropped.iter().eq(expected
        .iter()
        .map(|pair| [pair[0].as_str(), pair[1].as_str()])));
    let asymmetry = windows.asymmetry.as_ref().expect("two estimates");
    assert!(asymmetry.nets[0] < asymmetry.nets[1]);
    assert!(asymmetry.relative > 0.0);
    // A dropped pair has no coupling on either net; the others couple
    // alike from both sides.
    for entry in &windowed.summary.nets {
        assert!(entry.coupling_capacitance_f.len() <= 4, "{}", entry.name);
        for (other, coupling) in &entry.coupling_capacitance_f {
            assert_eq!(
                net(&windowed.summary, other).coupling_capacitance_f[&entry.name],
                *coupling
            );
        }
    }
    check(&windowed.network);
    let (totals, couplings) = differences(&dense.summary, &windowed.summary);
    eprintln!(
        "bus of 20 lines: against the dense path, totals {totals:e}, couplings {couplings:e}"
    );
    assert!(totals <= BUS_TOLERANCE.0, "totals {totals:e}");
    assert!(couplings <= BUS_TOLERANCE.1, "couplings {couplings:e}");
    // The bytes are the same across runs and under reordered input.
    let (spef, spice, json) = (
        windowed.spef().unwrap(),
        windowed.spice("dut").unwrap(),
        windowed.json().unwrap(),
    );
    assert_eq!(run(&lines, &options).json().unwrap(), json);
    let mut reversed = lines.clone();
    reversed.shapes.reverse();
    reversed.pins.reverse();
    let other = run(&reversed, &options);
    assert_eq!(other.spef().unwrap(), spef);
    assert_eq!(other.spice("dut").unwrap(), spice);
    assert_eq!(other.json().unwrap(), json);
    // The JSON names the two nets of the asymmetry and its three figures.
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    let report = &value["solve"];
    assert_eq!(
        (
            report["path"].as_str(),
            report["windows"].as_u64(),
            report["complete"].as_bool(),
            report["dropped"].as_array().unwrap().len(),
        ),
        (Some("windowed"), Some(80), Some(false), 153)
    );
    assert_eq!(report["dropped"], serde_json::json!(expected));
    let figures = &report["asymmetry"];
    assert_eq!(
        figures["nets"].as_array().unwrap(),
        &asymmetry
            .nets
            .iter()
            .map(|net| serde_json::Value::String(net.clone()))
            .collect::<Vec<_>>()
    );
    assert_eq!(
        (
            figures["from_first"].as_f64(),
            figures["from_second"].as_f64(),
            figures["relative"].as_f64()
        ),
        (
            Some(asymmetry.from_first),
            Some(asymmetry.from_second),
            Some(asymmetry.relative)
        )
    );
}

#[test]
#[ignore = "a dense solve of 8000 panels takes minutes unoptimized: cargo test --release -p pex --test pipeline -- --ignored --nocapture"]
fn a_layout_just_below_the_limit_agrees_both_ways() {
    // 250 lines of 4 µm by 0.5 µm at a pitch of 1 µm, thin sheets in
    // cells of 0.25 µm: 8000 panels, just below the dense limit.
    let lines = bus(250, 4.0, 0.5, 1.0);
    let mut options = Options {
        surface: SurfaceConvention::ThinSheet,
        panels: pex::capacitance::MeshControl {
            max_edge_um: 0.25,
            edge_grading: 0,
        },
        sheets: pex::resistance::MeshControl {
            max_cell: 500.0,
            regions: Vec::new(),
        },
        ..Options::default()
    };
    let started = Instant::now();
    let dense = run(&lines, &options);
    let dense_time = started.elapsed().as_secs_f64();
    assert_eq!(dense.summary.panels, 8000);
    assert_eq!(dense.summary.solve, Solve::Dense);
    // A halo of 2.5 µm, the gap between lines three apart, takes the two
    // lines on either side whole and the near row of the third: no window
    // holds the whole bus.
    options.windowed = true;
    options.windows = WindowControl {
        halo_um: 2.5,
        section_um: f64::INFINITY,
        threads: 1,
    };
    let started = Instant::now();
    let windowed = run(&lines, &options);
    let windowed_time = started.elapsed().as_secs_f64();
    let Solve::Windowed(windows) = &windowed.summary.solve else {
        panic!("the windowed path");
    };
    eprintln!(
        "250 lines of 8000 panels: dense path {dense_time:.1} s, windowed path {windowed_time:.1} \
         s in {} windows of at most {} panels",
        windows.windows, windows.largest_window
    );
    assert_eq!(windows.windows, 250);
    assert_eq!(windows.largest_window, 5 * 32 + 2 * 16);
    assert!(!windows.complete);
    // The pairs four lines apart or more are dropped: 30,381 of the
    // 31,125, the quadratic the summary lists by name.
    assert_eq!(windows.dropped.len(), 250 * 249 / 2 - (249 + 248 + 247));
    assert!(windows.dropped.iter().all(|[a, b]| a < b));
    assert!(windows.asymmetry.is_some());
    check(&windowed.network);
    let (totals, couplings) = differences(&dense.summary, &windowed.summary);
    eprintln!("against the dense path: totals {totals:e}, couplings {couplings:e}");
    assert!(totals <= BUS_TOLERANCE.0, "totals {totals:e}");
    assert!(couplings <= BUS_TOLERANCE.1, "couplings {couplings:e}");
}

#[test]
#[ignore = "the windowed solve of 24,576 panels takes a minute unoptimized: cargo test --release -p pex --test pipeline -- --ignored --nocapture"]
fn a_mesh_of_24576_panels_extracts_through_the_windowed_path() {
    // 192 lines of 16 µm by 0.5 µm at a pitch of 1 µm, thin sheets in
    // cells of 0.25 µm: 24,576 panels, every line a net with two ports.
    let lines = bus(192, 16.0, 0.5, 1.0);
    let windows = WindowControl {
        halo_um: 1.0,
        section_um: 4.0,
        threads: 1,
    };
    let options = Options {
        surface: SurfaceConvention::ThinSheet,
        panels: pex::capacitance::MeshControl {
            max_edge_um: 0.25,
            edge_grading: 0,
        },
        sheets: pex::resistance::MeshControl {
            max_cell: 1000.0,
            regions: Vec::new(),
        },
        windows,
        ..Options::default()
    };
    assert!(!options.windowed && options.threshold_s == 0.0);
    let started = Instant::now();
    let extracted = run(&lines, &options);
    eprintln!(
        "192 lines of 24576 panels: windowed path {:.1} s",
        started.elapsed().as_secs_f64()
    );
    let summary = &extracted.summary;
    assert_eq!(summary.panels, 24_576);
    assert_eq!((summary.net_count, summary.port_count), (192, 384));
    let Solve::Windowed(report) = &summary.solve else {
        panic!("the windowed path");
    };
    // Four sections a line, each in a window of 26 columns of its line and
    // of 46 panels of each line within the micrometre, cut between panels
    // where the halo passes.
    assert_eq!(report.windows, 192 * 4);
    assert_eq!(report.largest_window, 52 + 2 * 46);
    assert!(!report.complete);
    assert!(report.asymmetry.is_some());
    // The capacitances are non-negative, and each coupling is on both of
    // its nets at the same value.
    let network = &extracted.network;
    check(network);
    for element in network.elements() {
        if let Kind::Capacitance(farads) = element.kind {
            assert!(farads >= 0.0, "{element:?}");
        }
    }
    for entry in &summary.nets {
        assert!(entry.ground_capacitance_f > 0.0);
        assert!(entry
            .coupling_capacitance_f
            .values()
            .all(|coupling| *coupling > 0.0));
        for (other, coupling) in &entry.coupling_capacitance_f {
            assert_eq!(
                net(summary, other).coupling_capacitance_f[&entry.name],
                *coupling
            );
        }
    }
    // Each net's ground and couplings sum to the diagonal of the windowed
    // matrix, solved again here on the same mesh with the same controls.
    let stackup = stackup(0.0);
    let nets = lines.resolve(&stackup).unwrap();
    let panels = cut_panels(
        &nets.geometry(options.surface),
        &pex::capacitance::MeshControl {
            max_edge_um: 0.25,
            edge_grading: 0,
        },
    )
    .unwrap();
    let started = Instant::now();
    let solve = solve_windowed(
        &panels,
        &Medium {
            epsilon_r: EPSILON_R,
            boundary: Boundary::GroundPlane { z_um: 0.0 },
        },
        &windows,
        &options.solve,
    )
    .unwrap();
    eprintln!("the matrix alone: {:.1} s", started.elapsed().as_secs_f64());
    assert_eq!(solve.windows, report.windows);
    let largest = solve
        .matrix
        .iter()
        .enumerate()
        .map(|(k, row)| row[k])
        .fold(0.0, f64::max);
    let mut worst = 0.0f64;
    for net in &summary.nets {
        let k = solve
            .conductors
            .iter()
            .position(|c| c == &net.name)
            .unwrap();
        let found = total(net);
        worst = worst.max((found - solve.matrix[k][k]).abs());
        assert!(
            (found - solve.matrix[k][k]).abs() <= 1e-9 * largest,
            "{}: {found:e} F against {} F",
            net.name,
            solve.matrix[k][k]
        );
    }
    eprintln!("the totals against the matrix diagonal: {worst:e} F");
    // Only neighbouring lines coupled: 191 pairs, each on both of its nets.
    assert_eq!(
        summary
            .nets
            .iter()
            .map(|net| net.coupling_capacitance_f.len())
            .sum::<usize>(),
        2 * 191
    );
}

/// The high-water mark of the process's resident memory in MB, from the
/// `VmHWM` line of `/proc/self/status` on Linux; `None` elsewhere.
fn peak_memory_mb() -> Option<u64> {
    let status = fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find(|line| line.starts_with("VmHWM:"))?;
    let kb: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb / 1024)
}

#[test]
#[ignore = "the windowed solve of 24,576 panels takes a minute unoptimized, four times here: cargo test --release -p pex --test pipeline -- --ignored --nocapture threads"]
fn the_768_windows_are_timed_on_1_2_4_and_8_threads() {
    // The bus of 192 lines of 16 µm by 0.5 µm at a pitch of 1 µm, thin
    // sheets in cells of 0.25 µm: 24,576 panels, 768 windows of at most
    // 144 panels at a halo of 1 µm in sections of 4 µm. At 1, 2, 4 and 8
    // threads: the windowed solve alone, the whole extraction, and the
    // peak memory of the process so far, which is that of the largest
    // count run before. The figures are in the documentation of
    // `pex::capacitance::windowed`, with the host they were measured on.
    let lines = bus(192, 16.0, 0.5, 1.0);
    let panels = pex::capacitance::MeshControl {
        max_edge_um: 0.25,
        edge_grading: 0,
    };
    let stackup = stackup(0.0);
    let nets = lines.resolve(&stackup).unwrap();
    let mesh = cut_panels(&nets.geometry(SurfaceConvention::ThinSheet), &panels).unwrap();
    assert_eq!(mesh.panels.len(), 24_576);
    let medium = Medium {
        epsilon_r: EPSILON_R,
        boundary: Boundary::GroundPlane { z_um: 0.0 },
    };
    let control = SolveControl::default();
    let mut one: Option<(pex::capacitance::Windowed, [String; 3])> = None;
    for threads in [1, 2, 4, 8] {
        let windows = WindowControl {
            halo_um: 1.0,
            section_um: 4.0,
            threads,
        };
        let started = Instant::now();
        let solve = solve_windowed(&mesh, &medium, &windows, &control).unwrap();
        let solve_time = started.elapsed().as_secs_f64();
        assert_eq!(solve.windows, 768);
        let options = Options {
            surface: SurfaceConvention::ThinSheet,
            panels: pex::capacitance::MeshControl {
                max_edge_um: 0.25,
                edge_grading: 0,
            },
            sheets: pex::resistance::MeshControl {
                max_cell: 1000.0,
                regions: Vec::new(),
            },
            windows,
            ..Options::default()
        };
        let started = Instant::now();
        let extracted = run(&lines, &options);
        let whole_time = started.elapsed().as_secs_f64();
        let files = [
            extracted.spef().unwrap(),
            extracted.spice("dut").unwrap(),
            extracted.json().unwrap(),
        ];
        eprintln!(
            "{threads} thread{}: windowed solve {solve_time:.1} s, whole extraction {whole_time:.1} s, \
             peak {} MB so far",
            if threads == 1 { "" } else { "s" },
            peak_memory_mb().map_or_else(|| "?".to_owned(), |mb| mb.to_string())
        );
        // Every count: the solve and the three files of one thread.
        if let Some((first, first_files)) = &one {
            assert_eq!(solve.matrix, first.matrix, "{threads} threads");
            assert_eq!(solve.asymmetry, first.asymmetry);
            assert_eq!(solve.dropped, first.dropped);
            assert_eq!(solve.cut_floating, first.cut_floating);
            assert_eq!(files, *first_files, "{threads} threads");
        } else {
            one = Some((solve, files));
        }
    }
}

#[test]
fn the_etch_bias_reaches_the_sheets_and_the_panels() {
    // A 10 by 2 µm wire beside a victim 2 µm above it, each with two
    // ports, every layer etched by 0.02 µm, 20 units a side.
    let drawn = |etch: i64| {
        let grown = |x0: i64, y0: i64, x1: i64, y1: i64| {
            vec![
                Point::new(x0 - etch, y0 - etch),
                Point::new(x1 + etch, y0 - etch),
                Point::new(x1 + etch, y1 + etch),
                Point::new(x0 - etch, y1 + etch),
            ]
        };
        layout(
            vec![
                shape("M1", Some("w"), grown(0, 0, 10_000, 2000)),
                shape("M1", Some("v"), grown(0, 4000, 10_000, 6000)),
            ],
            vec![],
            vec![
                port("l", Direction::Input, "M1", 0.5, 0.5),
                port("r", Direction::Output, "M1", 8.5, 0.5),
                port("vl", Direction::Input, "M1", 0.5, 4.5),
                port("vr", Direction::Output, "M1", 8.5, 4.5),
            ],
        )
    };
    let extract = |layout: &Layout, bias: f64| {
        pex::pipeline::extract(layout, &stackup(bias), &dielectric(), &options()).unwrap()
    };
    // The resistance of each net between its pins, and the capacitance of
    // each to ground and between the two.
    let figures = |extracted: &Extraction| {
        let w = net(&extracted.summary, "w");
        let v = net(&extracted.summary, "v");
        (
            [w.resistance_ohm[0].ohm, v.resistance_ohm[0].ohm],
            [
                w.ground_capacitance_f,
                v.ground_capacitance_f,
                w.coupling_capacitance_f["v"],
            ],
        )
    };
    // The etched wire extracts as the wire drawn at its final size on a
    // layer of no bias: resistance and capacitance alike.
    let (biased, reference) = (extract(&drawn(0), 0.02), extract(&drawn(20), 0.0));
    let (r_biased, c_biased) = figures(&biased);
    let (r_reference, c_reference) = figures(&reference);
    for (a, b) in r_biased.iter().zip(&r_reference) {
        assert!(close(*a, *b, 1e-9), "{a} against {b}");
    }
    for (a, b) in c_biased.iter().zip(&c_reference) {
        assert!(close(*a, *b, 1e-12), "{a:e} against {b:e}");
    }
    // The bias ignored, the wire as drawn; reversed, the wire shrunk. The
    // wire grows: it resists less, holds more to ground and, the gap to
    // its neighbour closing, couples more.
    let (ignored, shrunk) = (extract(&drawn(0), 0.0), extract(&drawn(0), -0.02));
    let (r_ignored, c_ignored) = figures(&ignored);
    let (r_shrunk, c_shrunk) = figures(&shrunk);
    assert!(r_biased[0] < r_ignored[0] && r_ignored[0] < r_shrunk[0]);
    assert!(c_biased[0] > c_ignored[0] && c_ignored[0] > c_shrunk[0]);
    assert!(c_biased[2] > c_ignored[2] && c_ignored[2] > c_shrunk[2]);
}

/// The layer a node of the network of the model lies on: the middle of
/// the name of an unknown, `<net>:<layer>:<k>`, or the layer of its pin.
fn layer_of(node: &str) -> &str {
    match node {
        "in" => "M1",
        "U1:A" | "U1:Z" | "out" => "M2",
        unknown => unknown.split(':').nth(1).expect("an unknown of a net"),
    }
}

#[test]
fn a_temperature_scales_every_resistance_and_nothing_else() {
    let cold = model();
    assert_eq!(cold.summary.temperature, None);
    let mut hot_options = options();
    hot_options.temperature_c = Some(125.0);
    let hot = pex::pipeline::extract(
        &two_nets(),
        &coefficient_stackup(0.0),
        &dielectric(),
        &hot_options,
    )
    .unwrap();
    assert!(
        hot.summary.warnings.is_empty(),
        "{:?}",
        hot.summary.warnings
    );
    assert_eq!(
        hot.summary.temperature,
        Some(Temperature {
            celsius: 125.0,
            reference_celsius: Some(25.0)
        })
    );

    // The one-layer wire `out`, on M2 alone: every resistor of its mesh
    // scales alike, so its resistance is 1.2 times the cold one.
    let (cold_out, hot_out) = (net(&cold.summary, "out"), net(&hot.summary, "out"));
    assert!(
        close(
            hot_out.resistance_ohm[0].ohm,
            1.2 * cold_out.resistance_ohm[0].ohm,
            1e-12
        ),
        "{} against 1.2 x {}",
        hot_out.resistance_ohm[0].ohm,
        cold_out.resistance_ohm[0].ohm
    );
    // The two-layer path `in`: sheet by sheet, every resistor between two
    // nodes on M1 is 1.3 times the cold one, on M2 1.2 times, and the one
    // between the layers, the cut, 1.1 times. The three differ, so a cut
    // left as written or scaled as a sheet fails here.
    let (cold_in, hot_in) = (net(&cold.summary, "in"), net(&hot.summary, "in"));
    assert!(hot_in.resistance_ohm[0].ohm > cold_in.resistance_ohm[0].ohm);
    assert_eq!(cold.network.elements().len(), hot.network.elements().len());
    let mut cuts = 0;
    for (cold_element, hot_element) in cold.network.elements().iter().zip(hot.network.elements()) {
        let (a, b) = (cold_element.a.as_str(), cold_element.b.as_deref());
        assert_eq!((a, b), (hot_element.a.as_str(), hot_element.b.as_deref()));
        match (&cold_element.kind, &hot_element.kind) {
            (Kind::Capacitance(cold_c), Kind::Capacitance(hot_c)) => {
                // The capacitance does not change with the temperature.
                assert_eq!(cold_c.to_bits(), hot_c.to_bits(), "{a}");
            }
            (Kind::Conductance(cold_g), Kind::Conductance(hot_g)) => {
                let b = b.expect("a resistor of a net joins two nodes");
                let factor = match (layer_of(a), layer_of(b)) {
                    ("M1", "M2") | ("M2", "M1") => {
                        cuts += 1;
                        1.1
                    }
                    ("M1", "M1") => 1.3,
                    ("M2", "M2") => 1.2,
                    (a, b) => panic!("{a} and {b}"),
                };
                assert!(
                    close(1.0 / hot_g, factor / cold_g, 1e-12),
                    "{a} to {b}: {} against {} x {}",
                    1.0 / hot_g,
                    factor,
                    1.0 / cold_g
                );
            }
            kinds => panic!("{kinds:?}"),
        }
    }
    assert!(cuts > 0, "the cut of the model joins its layers");
    // The summary's capacitances are those of the cold extraction.
    for (c, h) in cold.summary.nets.iter().zip(&hot.summary.nets) {
        assert_eq!(
            c.ground_capacitance_f.to_bits(),
            h.ground_capacitance_f.to_bits()
        );
        assert_eq!(
            c.coupling_capacitance_f.len(),
            h.coupling_capacitance_f.len()
        );
        for (to, v) in &c.coupling_capacitance_f {
            assert_eq!(
                v.to_bits(),
                h.coupling_capacitance_f[to].to_bits(),
                "{}",
                c.name
            );
        }
    }

    // The same extraction as a stackup written at 125 °C: M1 at 0.13 ohm
    // per square, M2 at 0.06 and the cut at 2.2 ohm, hand values, give the
    // same files, the comment of the SPEF file and the temperature of the
    // summary excepted.
    let written = coefficient_stackup(0.0).at_temperature(125.0).unwrap();
    assert!((written.conductors[0].sheet_resistance_ohm_per_sq - 0.13).abs() < 1e-15);
    assert!((written.conductors[1].sheet_resistance_ohm_per_sq - 0.06).abs() < 1e-15);
    assert!((written.vias[0].resistance_per_cut_ohm - 2.2).abs() < 1e-14);
    // The nets resolved against the stackup at the temperature carry the
    // scaled values into the reports of a resistance extraction too.
    let sheets = two_nets()
        .resolve(&written)
        .unwrap()
        .conductors(0, true)
        .unwrap();
    let layers: Vec<(&str, &pex::resistance::Conductor)> = sheets
        .layers
        .iter()
        .map(|(name, conductor)| (name.as_str(), conductor))
        .collect();
    let network = pex::resistance::extract_multilayer(
        &layers,
        &sheets.cuts,
        DBU_UM,
        &options().sheets,
        &options().solver,
    )
    .unwrap();
    let report = pex::spice::write_report(
        &pex::spice::Multilayer::new(&network, &layers, &sheets.cuts, DBU_UM),
        "in",
    )
    .unwrap();
    assert!(
        report.contains("\"sheet_resistance_ohm_per_square\": 0.13")
            && report.contains("\"sheet_resistance_ohm_per_square\": 0.06")
            && report.contains("\"resistance_ohm\": 2.2"),
        "{report}"
    );
    let prescaled =
        pex::pipeline::extract(&two_nets(), &written, &dielectric(), &options()).unwrap();
    let comment = "// resistances at 125 C (reference 25 C)\n";
    let spef = hot.spef().unwrap();
    assert_eq!(spef.match_indices("//").count(), 1);
    assert!(
        spef.contains(&format!("*L_UNIT 1 HENRY\n{comment}\n*D_NET in ")),
        "{spef}"
    );
    assert_eq!(spef.replace(comment, ""), prescaled.spef().unwrap());
    assert_eq!(hot.spice("dut").unwrap(), prescaled.spice("dut").unwrap());
    let json = hot.json().unwrap();
    assert!(
        json.contains(
            "\"temperature\": {\n    \"celsius\": 125.0,\n    \"reference_celsius\": \
             25.0\n  },\n"
        ),
        "{json}"
    );
    let without = |json: &str| {
        let mut value: serde_json::Value = serde_json::from_str(json).unwrap();
        value.as_object_mut().unwrap().remove("temperature");
        value
    };
    assert_eq!(without(&json), without(&prescaled.json().unwrap()));
    // The cold files carry neither.
    assert!(!cold.json().unwrap().contains("temperature"));
    assert!(!cold.spef().unwrap().contains("//"));
    // At the reference temperature, the files are the cold files but for
    // the comment and the member.
    let mut reference = options();
    reference.temperature_c = Some(25.0);
    let at_reference = pex::pipeline::extract(
        &two_nets(),
        &coefficient_stackup(0.0),
        &dielectric(),
        &reference,
    )
    .unwrap();
    assert_eq!(
        at_reference
            .spef()
            .unwrap()
            .replace("// resistances at 25 C (reference 25 C)\n", ""),
        cold.spef().unwrap()
    );
    assert_eq!(
        at_reference.spice("dut").unwrap(),
        cold.spice("dut").unwrap()
    );
    assert_eq!(
        at_reference.summary.temperature,
        Some(Temperature {
            celsius: 25.0,
            reference_celsius: Some(25.0)
        })
    );

    // OpenSTA reads the file with its comment.
    if openroad_version().is_some() {
        let output = openroad_output(
            &[
                ("tech.lef", LEF),
                ("buf.lib", &liberty()),
                ("top.v", VERILOG),
                ("top.spef", &spef),
            ],
            TCL,
        );
        assert!(
            !(output.contains("[WARNING") || output.contains("[ERROR")),
            "OpenSTA reported:\n{output}"
        );
    }
}

#[test]
fn a_layer_without_a_coefficient_is_warned_of_under_a_temperature() {
    // Only M1 carries a coefficient: the via layer and M2 are named, in
    // the order of the stackup, and their resistance is as written.
    let mut partial = stackup(0.0);
    partial.reference_temperature_c = Some(25.0);
    partial.conductors[0].tc1_per_k = Some(0.003);
    let mut hot = options();
    hot.temperature_c = Some(125.0);
    let extracted = pex::pipeline::extract(&two_nets(), &partial, &dielectric(), &hot).unwrap();
    assert_eq!(
        extracted.summary.warnings,
        [
            Warning::NoTemperatureCoefficient {
                kind: LayerKind::Conductor,
                layer: "M2".into()
            },
            Warning::NoTemperatureCoefficient {
                kind: LayerKind::Via,
                layer: "M1-M2".into()
            },
        ]
    );
    assert_eq!(
        extracted
            .summary
            .warnings
            .iter()
            .map(Warning::code)
            .collect::<Vec<_>>(),
        [
            Code::NoTemperatureCoefficient,
            Code::NoTemperatureCoefficient
        ]
    );
    assert_eq!(
        extracted.summary.warnings[0].to_string(),
        "conductor layer `M2` carries no temperature coefficient: its resistance is as written \
         at the temperature of the extraction"
    );
    assert_eq!(
        extracted.summary.warnings[1].to_string(),
        "via layer `M1-M2` carries no temperature coefficient: its resistance is as written at \
         the temperature of the extraction"
    );
    let json = extracted.json().unwrap();
    assert!(
        json.contains(
            "{\n      \"code\": \"no_temperature_coefficient\",\n      \"layer\": \"M2\",\n"
        ),
        "{json}"
    );
    assert!(json.contains("\"layer\": \"M1-M2\""), "{json}");
    // `out`, on M2 alone, resists as in an extraction without a
    // temperature; `in` has the 1.3 of M1 in it and more than that alone.
    let cold = pex::pipeline::extract(&two_nets(), &partial, &dielectric(), &options()).unwrap();
    assert!(cold.summary.warnings.is_empty());
    assert!(!cold.json().unwrap().contains("no_temperature_coefficient"));
    assert_eq!(
        net(&extracted.summary, "out").resistance_ohm[0]
            .ohm
            .to_bits(),
        net(&cold.summary, "out").resistance_ohm[0].ohm.to_bits()
    );
    let (hot_in, cold_in) = (
        net(&extracted.summary, "in").resistance_ohm[0].ohm,
        net(&cold.summary, "in").resistance_ohm[0].ohm,
    );
    assert!(
        hot_in > cold_in && hot_in < 1.3 * cold_in,
        "{hot_in} against {cold_in}"
    );
}

#[test]
fn a_temperature_refuses_a_coefficient_without_a_reference_and_a_bad_factor() {
    let mut hot = options();
    hot.temperature_c = Some(125.0);
    let mut no_reference = coefficient_stackup(0.0);
    no_reference.reference_temperature_c = None;
    assert_eq!(
        pex::pipeline::extract(&two_nets(), &no_reference, &dielectric(), &hot).unwrap_err(),
        Error::Temperature(TemperatureError::NoReferenceTemperature {
            kind: LayerKind::Conductor,
            layer: "M1".into()
        })
    );
    // Without any coefficient, no reference is needed: every layer is
    // warned of, and the temperature is recorded without one.
    let mut plain = hot.clone();
    plain.temperature_c = Some(f64::NAN);
    let nan = pex::pipeline::extract(&two_nets(), &stackup(0.0), &dielectric(), &plain);
    assert!(matches!(
        nan,
        Err(Error::Temperature(TemperatureError::NonFinite(value))) if value.is_nan()
    ));
    let all_plain =
        pex::pipeline::extract(&two_nets(), &stackup(0.0), &dielectric(), &hot).unwrap();
    assert_eq!(
        all_plain.summary.temperature,
        Some(Temperature {
            celsius: 125.0,
            reference_celsius: None
        })
    );
    assert_eq!(all_plain.summary.warnings.len(), 3);
    assert!(all_plain
        .json()
        .unwrap()
        .contains("\"temperature\": {\n    \"celsius\": 125.0\n  },"));
    assert!(all_plain
        .spef()
        .unwrap()
        .contains("*L_UNIT 1 HENRY\n// resistances at 125 C\n\n"));
    // A factor that is not positive, naming the via layer.
    let mut bad = coefficient_stackup(0.0);
    bad.vias[0].tc1_per_k = Some(-0.01);
    assert_eq!(
        pex::pipeline::extract(&two_nets(), &bad, &dielectric(), &hot).unwrap_err(),
        Error::Temperature(TemperatureError::Factor {
            kind: LayerKind::Via,
            layer: "M1-M2".into(),
            temperature_c: 125.0,
            factor: 0.0,
        })
    );
}

#[test]
fn a_stackup_with_coefficients_gives_the_bytes_it_gave_without_a_temperature() {
    // The layout of `pex/tests/fixtures/golden/` with every layer carrying
    // a coefficient and a reference temperature: the three files of each
    // path byte for byte as the `pex` command wrote them without either.
    let directory = format!("{}/tests/fixtures/golden", env!("CARGO_MANIFEST_DIR"));
    let read = |name: &str| {
        fs::read_to_string(format!("{directory}/{name}")).unwrap_or_else(|error| {
            panic!("golden {name} is unreadable: {error}; is it tracked by git?")
        })
    };
    let layout = Layout::from_json(&read("wires.json")).unwrap();
    let mut stackup = Stackup::from_toml(&read("stackup.toml")).unwrap();
    stackup.reference_temperature_c = Some(25.0);
    for (k, layer) in stackup.conductors.iter_mut().enumerate() {
        layer.tc1_per_k = Some(0.003 + 0.001 * k as f64);
        layer.tc2_per_k2 = Some(1e-6);
    }
    stackup.vias[0].tc1_per_k = Some(0.0005);
    for (path, windowed) in [("dense", false), ("windowed", true)] {
        let options = Options {
            surface: SurfaceConvention::ThinSheet,
            panels: pex::capacitance::MeshControl {
                max_edge_um: 1.0,
                edge_grading: 0,
            },
            sheets: pex::resistance::MeshControl {
                max_cell: 1000.0,
                regions: Vec::new(),
            },
            windowed,
            windows: WindowControl {
                halo_um: 1.5,
                section_um: 2.5,
                threads: DEFAULT_THREADS,
            },
            ..Options::default()
        };
        let extraction = pex::pipeline::extract(
            &layout,
            &stackup,
            &Dielectric::Homogeneous(Medium {
                epsilon_r: EPSILON_R,
                boundary: Boundary::GroundPlane { z_um: 0.0 },
            }),
            &options,
        )
        .unwrap();
        assert_eq!(extraction.summary.temperature, None);
        assert!(extraction.json().unwrap().find("temperature").is_none());
        assert_eq!(
            extraction.spef().unwrap(),
            read(&format!("{path}.spef")),
            "{path} spef"
        );
        assert_eq!(
            extraction.spice("extracted_rc").unwrap(),
            read(&format!("{path}.spice")),
            "{path} spice"
        );
        assert_eq!(
            extraction.json().unwrap(),
            read(&format!("{path}.json")),
            "{path} json"
        );
    }
}

#[test]
fn a_pin_named_like_an_unknown_and_a_bad_threshold_are_refused() {
    let mut netted = two_nets();
    netted.pins[0].name = "in:M1:0".into();
    assert_eq!(
        pex::pipeline::extract(&netted, &stackup(0.0), &dielectric(), &options()).unwrap_err(),
        Error::PinNamesACell {
            pin: "in:M1:0".into()
        }
    );
    // Another net's unknown, and a name that only looks like one.
    netted.pins[0].name = "out:M2:7".into();
    assert!(matches!(
        pex::pipeline::extract(&netted, &stackup(0.0), &dielectric(), &options()).unwrap_err(),
        Error::PinNamesACell { .. }
    ));
    netted.pins[0].name = "in:M1:x".into();
    netted.pins[3].name = "in:M3:0".into();
    assert!(pex::pipeline::extract(&netted, &stackup(0.0), &dielectric(), &options()).is_ok());
    // The node name is checked, not the pin's own name: the pin `0` of an
    // instance under a path that spells a net and a layer is refused, and a
    // pin whose own name spells an unknown is not, as its node lies under
    // the path of its instance.
    netted.pins[0] = instance("0", &["in:M1"], Direction::Input, "M1", 0.5, 0.5);
    assert_eq!(
        pex::pipeline::extract(&netted, &stackup(0.0), &dielectric(), &options()).unwrap_err(),
        Error::PinNamesACell {
            pin: "in:M1:0".into()
        }
    );
    netted.pins[0] = instance("in:M1:0", &["U1"], Direction::Input, "M1", 0.5, 0.5);
    assert!(pex::pipeline::extract(&netted, &stackup(0.0), &dielectric(), &options()).is_ok());
    // A short, and a threshold that is not a number.
    let mut nan = options();
    nan.threshold_s = f64::NAN;
    assert!(matches!(
        pex::pipeline::extract(&two_nets(), &stackup(0.0), &dielectric(), &nan).unwrap_err(),
        Error::Reduce(pex::reduce::Error::InvalidThreshold(threshold)) if threshold.is_nan()
    ));
    let shorted = layout(
        vec![
            shape("M1", Some("a"), rect(0.0, 0.0, 10.0, 2.0)),
            shape("M1", Some("b"), rect(5.0, 0.0, 15.0, 2.0)),
        ],
        vec![],
        vec![],
    );
    assert!(matches!(
        pex::pipeline::extract(&shorted, &stackup(0.0), &dielectric(), &options()).unwrap_err(),
        Error::Layout(pex::layout::Error::Short { .. })
    ));
}

#[test]
fn the_bytes_are_the_same_across_runs_and_input_orders() {
    let first = model();
    let (spef, spice, json) = (
        first.spef().unwrap(),
        first.spice("dut").unwrap(),
        first.json().unwrap(),
    );
    for _ in 0..2 {
        let again = model();
        assert_eq!(again.spef().unwrap(), spef);
        assert_eq!(again.spice("dut").unwrap(), spice);
        assert_eq!(again.json().unwrap(), json);
    }
    let mut reversed = two_nets();
    reversed.shapes.reverse();
    reversed.pins.reverse();
    reversed.cuts.reverse();
    let other = run(&reversed, &options());
    assert_eq!(other.spef().unwrap(), spef);
    assert_eq!(other.spice("dut").unwrap(), spice);
    assert_eq!(other.json().unwrap(), json);
    assert!(!spef.contains('\r') && !spice.contains('\r'));
    // A reduction is as stable.
    let mut reduced = options();
    reduced.threshold_s = 1e-16;
    let a = run(&two_nets(), &reduced);
    let b = run(&reversed, &reduced);
    assert_eq!(a.spef().unwrap(), b.spef().unwrap());
    assert_eq!(a.json().unwrap(), b.json().unwrap());
    assert_eq!(
        a.summary.reduction.eliminated.len(),
        a.summary.reduction.nodes_before - a.summary.reduction.nodes_after
    );
}

#[test]
fn ngspice_runs_the_written_subcircuit() {
    if !ngspice_on_path() {
        eprintln!("skipped: ngspice is not on PATH");
        return;
    }
    let mut reduced = options();
    reduced.threshold_s = 1e-16;
    for extracted in [model(), run(&two_nets(), &reduced)] {
        let spice = extracted.spice("dut").unwrap();
        let ports = ports(&spice);
        let network = &extracted.network;
        // The ports are SPICE node names; the matrix is by network node.
        let nodes: Vec<String> = network
            .nodes()
            .iter()
            .map(|node| node.name.clone())
            .collect();
        let spice_nodes = pex::spice::node_names(&nodes).unwrap();
        let indexes: Vec<usize> = ports
            .iter()
            .map(|port| {
                spice_nodes
                    .iter()
                    .position(|node| node == port)
                    .expect("the port")
            })
            .collect();
        let g = schur(network, &indexes);
        let scale = largest(&g);
        // Each port at one volt and the others at zero: at 1 Hz the real
        // part of every port current is its column of the direct-current
        // matrix within 1e-9 of the largest entry.
        let mut worst = 0.0f64;
        for (excited, column) in g.iter().enumerate() {
            let volts: Vec<f64> = (0..ports.len()).map(|p| f64::from(p == excited)).collect();
            let currents = ngspice_currents(&spice, &ports, &volts, 1.0);
            for (p, [re, im]) in currents.iter().enumerate() {
                worst = worst.max((re - column[p]).abs() / scale);
                assert!(
                    (re - column[p]).abs() <= 1e-9 * scale,
                    "port {p}, port {excited} at 1 V: {re} against {}",
                    column[p]
                );
                assert!(
                    im.abs() <= 1e-9 * scale,
                    "port {p}: {im} A of a low frequency"
                );
            }
        }
        eprintln!(
            "{} nodes: the port currents at 1 Hz are the direct-current matrix within {worst:e}",
            network.nodes().len()
        );
        // Every port at one volt: every node of the network is at one volt
        // too, so the current is that of the capacitance to ground alone,
        // the sum of the capacitance matrix, at any frequency.
        let frequency = 1e6;
        let volts = vec![1.0; ports.len()];
        let currents = ngspice_currents(&spice, &ports, &volts, frequency);
        let total: f64 = currents
            .iter()
            .map(|[_, im]| im / (std::f64::consts::TAU * frequency))
            .sum();
        let expected: f64 = capacitance(network).iter().flatten().sum();
        assert!(
            close(total, expected, 1e-9),
            "{total:e} F against {expected:e} F"
        );
        let summary: f64 = extracted
            .summary
            .nets
            .iter()
            .map(|n| n.ground_capacitance_f)
            .sum();
        assert!(close(total, summary, 1e-9));
        eprintln!(
            "{} nodes: with every port at 1 V the current is {total:e} F to ground, the \
             network's {expected:e} F",
            network.nodes().len()
        );
        assert!(currents.iter().all(|[re, _]| re.abs() <= 1e-9 * scale));
    }
}

/// The Verilog of the OpenSTA design: the port `in` through the buffer
/// `U1` to the port `out`, the nets `in` and `out` of the SPEF file.
const VERILOG: &str =
    "module top (in, out);\n  input in;\n  output out;\n  BUF U1 (.A(in), .Z(out));\nendmodule\n";

/// The Tcl script of the OpenSTA design: link the design, read the SPEF
/// file, and report each net.
const TCL: &str = "read_lef tech.lef\n\
read_liberty buf.lib\n\
read_verilog top.v\n\
link_design top\n\
read_spef top.spef\n\
report_net -digits 6 in\n\
report_net -digits 6 out\n";

/// Checks the output of an OpenSTA run: no warning or error, a version on
/// the first line, and the wire capacitance of every net within `1e-6`
/// relative of the total of its block.
fn check_capture(capture: &str, summary: &Summary) {
    let mut lines = capture.lines();
    let version = lines.next().expect("a version on the first line");
    assert!(!version.is_empty() && !version.contains(' '), "no version");
    assert_eq!(
        capture
            .lines()
            .filter(|line| line.contains("Wire capacitance"))
            .count(),
        summary.nets.len(),
        "{capture}"
    );
    for line in lines {
        assert!(
            !(line.contains("[WARNING") || line.contains("[ERROR")),
            "OpenSTA reported:\n{capture}"
        );
    }
    let lines: Vec<&str> = capture.lines().collect();
    for n in &summary.nets {
        let start = lines
            .iter()
            .position(|line| *line == format!("Net {}", n.name))
            .unwrap_or_else(|| panic!("no report for net {} in:\n{capture}", n.name));
        let wire = lines[start + 1..]
            .iter()
            .find_map(|line| line.trim().strip_prefix("Wire capacitance: "))
            .unwrap_or_else(|| panic!("no wire capacitance for {} in:\n{capture}", n.name));
        let actual: f64 = wire.parse().unwrap();
        let expected = total(n) * 1e15;
        assert!(
            (actual - expected).abs() <= 1e-6 * expected,
            "net {}: OpenSTA reads {actual} for {expected}",
            n.name
        );
    }
}

#[test]
fn the_committed_opensta_capture_is_clean() {
    let extracted = model();
    check_capture(
        include_str!("fixtures/opensta-pipeline-spef.txt"),
        &extracted.summary,
    );
}

#[test]
fn opensta_annotates_every_net_of_the_spef_file() {
    let Some(version) = openroad_version() else {
        eprintln!("skipped: openroad is not on PATH");
        return;
    };
    let extracted = model();
    let spef = extracted.spef().unwrap();
    let output = openroad_output(
        &[
            ("tech.lef", LEF),
            ("buf.lib", &liberty()),
            ("top.v", VERILOG),
            ("top.spef", &spef),
        ],
        TCL,
    );
    let capture = format!("{version}\n{output}");
    check_capture(&capture, &extracted.summary);
    if let Some(path) = std::env::var_os("PEX_PIPELINE_SPEF_CAPTURE") {
        fs::write(path, &capture).unwrap();
    }
    let committed = include_str!("fixtures/opensta-pipeline-spef.txt");
    let committed_version = committed.lines().next().unwrap();
    if version == committed_version {
        assert_eq!(capture, committed);
    } else {
        eprintln!("openroad {version} is not the committed {committed_version}: the live capture is not compared");
    }
}

#[test]
fn opensta_reads_one_pin_nets_without_a_warning() {
    let Some(version) = openroad_version() else {
        eprintln!("skipped: openroad is not on PATH");
        return;
    };
    // `g` ends at a gate input, `tip` at a port, one pin each.
    let mut input = two_nets();
    input.shapes.extend([
        shape("M2", Some("g"), rect(12.0, 8.0, 20.0, 10.0)),
        shape("M2", Some("tip"), rect(12.0, 12.0, 20.0, 14.0)),
    ]);
    input.pins.extend([
        instance("A", &["U2"], Direction::Input, "M2", 12.5, 8.5),
        port("tip", Direction::Input, "M2", 12.5, 12.5),
    ]);
    let extracted = run(&input, &options());
    assert_eq!(extracted.summary.net_count, 4);
    let spef = extracted.spef().unwrap();
    let verilog = "module top (in, out, tip);\n  input in;\n  input tip;\n  output out;\n  \
                   wire g;\n  BUF U1 (.A(in), .Z(out));\n  BUF U2 (.A(g), .Z());\nendmodule\n";
    let tcl = format!("{TCL}report_net -digits 6 g\nreport_net -digits 6 tip\n");
    let output = openroad_output(
        &[
            ("tech.lef", LEF),
            ("buf.lib", &liberty()),
            ("top.v", verilog),
            ("top.spef", &spef),
        ],
        &tcl,
    );
    check_capture(&format!("{version}\n{output}"), &extracted.summary);
}

// The command.

/// A private directory under the system temporary directory, holding the
/// model and the stackup in their JSON forms, removed when dropped.
struct Directory(PathBuf);

impl Directory {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("pex-cli-{}-{name}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("layout.json"), JSON).unwrap();
        fs::write(dir.join("stackup.json"), STACKUP_JSON).unwrap();
        fs::write(dir.join("stackup.toml"), stackup_toml()).unwrap();
        fs::write(dir.join("stratified.json"), stratified_stackup()).unwrap();
        fs::write(dir.join("stackup.txt"), STACKUP_JSON).unwrap();
        Self(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    fn exists(&self, name: &str) -> bool {
        self.path(name).exists()
    }

    /// Runs the command with `args` in the directory and returns its
    /// status and its standard error.
    fn pex(&self, args: &[&str]) -> (bool, String) {
        let output = Command::new(env!("CARGO_BIN_EXE_pex"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap();
        (
            output.status.success(),
            String::from_utf8_lossy(&output.stderr).into_owned(),
        )
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

/// The names of the staging files left in the directory.
fn staging_files(dir: &Directory) -> Vec<String> {
    fs::read_dir(&dir.0)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.ends_with(".tmp"))
        .collect()
}

fn stackup_toml() -> String {
    r#"dielectrics = []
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
z_bottom_um = 1.3
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 0.05
etch_bias_um = 0.0
"#
    .to_string()
        + "[[vias]]\nlower = \"M1\"\nupper = \"M2\"\nresistance_per_cut_ohm = 2.0\ncut_width_um = 1.0\n"
}

/// `STACKUP_JSON` with a reference temperature of 25 °C and `tc1` on M1,
/// on M2 and on the via, as [`coefficient_stackup`].
fn coefficient_stackup_json() -> String {
    STACKUP_JSON
        .replacen(
            "{ \"dielectrics\": [],",
            "{ \"reference_temperature_c\": 25.0, \"dielectrics\": [],",
            1,
        )
        .replace(
            "\"sheet_resistance_ohm_per_sq\": 0.1,",
            "\"sheet_resistance_ohm_per_sq\": 0.1, \"tc1\": 0.003,",
        )
        .replace(
            "\"sheet_resistance_ohm_per_sq\": 0.05,",
            "\"sheet_resistance_ohm_per_sq\": 0.05, \"tc1\": 0.002,",
        )
        .replace(
            "\"resistance_per_cut_ohm\": 2.0,",
            "\"resistance_per_cut_ohm\": 2.0, \"tc1\": 0.001,",
        )
}

#[test]
fn the_command_scales_at_a_temperature_and_names_what_it_cannot() {
    let dir = Directory::new("temperature");
    assert_eq!(
        Stackup::from_json(&coefficient_stackup_json()).unwrap(),
        coefficient_stackup(0.0)
    );
    fs::write(dir.path("coefficients.json"), coefficient_stackup_json()).unwrap();
    fs::write(
        dir.path("m1-only.json"),
        STACKUP_JSON
            .replacen(
                "{ \"dielectrics\": [],",
                "{ \"reference_temperature_c\": 25.0, \"dielectrics\": [],",
                1,
            )
            .replace(
                "\"sheet_resistance_ohm_per_sq\": 0.1,",
                "\"sheet_resistance_ohm_per_sq\": 0.1, \"tc1\": 0.003,",
            ),
    )
    .unwrap();
    fs::write(
        dir.path("no-reference.json"),
        coefficient_stackup_json().replace("\"reference_temperature_c\": 25.0, ", ""),
    )
    .unwrap();
    let run = |stackup: &str, more: &[&str]| {
        let mut args = vec![
            "--layout",
            "layout.json",
            "--stackup",
            stackup,
            "--spef",
            "out.spef",
            "--spice",
            "out.spice",
            "--json",
            "out.json",
            "--epsilon-r",
            "3.9",
            "--ground-plane",
            "0",
            "--max-edge",
            "1",
            "--max-cell",
            "1000",
        ];
        args.extend(more);
        dir.pex(&args)
    };
    let read = |name: &str| fs::read_to_string(dir.path(name)).ok();
    let plain = model();
    // At 125 °C: the files of the library's extraction at that temperature.
    let (ok, stderr) = run("coefficients.json", &["--temperature", "125"]);
    assert!(ok, "{stderr}");
    assert!(stderr.is_empty(), "{stderr}");
    let mut hot = options();
    hot.temperature_c = Some(125.0);
    let extracted =
        pex::pipeline::extract(&two_nets(), &coefficient_stackup(0.0), &dielectric(), &hot)
            .unwrap();
    assert_eq!(read("out.spef").unwrap(), extracted.spef().unwrap());
    assert_eq!(
        read("out.spice").unwrap(),
        extracted.spice("extracted_rc").unwrap()
    );
    assert_eq!(read("out.json").unwrap(), extracted.json().unwrap());
    assert!(read("out.json")
        .unwrap()
        .contains("\"temperature\": {\n    \"celsius\": 125.0,"));
    assert!(read("out.spef")
        .unwrap()
        .contains("// resistances at 125 C (reference 25 C)\n"));
    // Without `--temperature`, a stackup with coefficients gives the files
    // of one without, byte for byte.
    let (ok, stderr) = run("coefficients.json", &[]);
    assert!(ok && stderr.is_empty(), "{stderr}");
    assert_eq!(read("out.json").unwrap(), plain.json().unwrap());
    assert_eq!(read("out.spef").unwrap(), plain.spef().unwrap());
    assert!(!read("out.spef").unwrap().contains("//"));
    // A layer without a coefficient is named on the standard error, and
    // the files are written.
    let (ok, stderr) = run("m1-only.json", &["--temperature", "125"]);
    assert!(ok, "{stderr}");
    assert!(
        stderr.contains("pex: warning: no_temperature_coefficient: conductor layer `M2` carries no temperature coefficient") && stderr.contains("pex: warning: no_temperature_coefficient: via layer `M1-M2` carries no temperature coefficient"),
        "{stderr}"
    );
    assert_eq!(stderr.lines().count(), 2, "{stderr}");
    assert!(read("out.json")
        .unwrap()
        .contains("\"code\": \"no_temperature_coefficient\""));
    // A coefficient with no reference temperature, and a temperature that
    // is not a number, are refused and write nothing.
    let _ = fs::remove_file(dir.path("out.json"));
    let (ok, stderr) = run("no-reference.json", &["--temperature", "125"]);
    assert!(!ok && stderr.contains("conductor layer `M1` carries a temperature coefficient and the stackup gives no `reference_temperature_c`"), "{stderr}");
    assert!(!dir.exists("out.json"));
    let (ok, stderr) = run("coefficients.json", &["--temperature", "nan"]);
    assert!(
        !ok && stderr.contains("the temperature must be finite, got NaN"),
        "{stderr}"
    );
    let (ok, stderr) = run("coefficients.json", &["--temperature", "hot"]);
    assert!(
        !ok && stderr.contains("--temperature needs a number") && stderr.contains("USAGE"),
        "{stderr}"
    );
    assert!(!dir.exists("out.json"));
    assert!(staging_files(&dir).is_empty());
}

#[test]
fn the_command_writes_spef_spice_and_json_from_one_command() {
    let dir = Directory::new("outputs");
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "out.spef",
        "--spice",
        "out.spice",
        "--json",
        "out.json",
        "--epsilon-r",
        "3.9",
        "--ground-plane",
        "0",
        "--max-edge",
        "1",
        "--max-cell",
        "1000",
        "--subckt",
        "dut",
    ]);
    assert!(ok, "{stderr}");
    let extracted = model();
    assert_eq!(
        fs::read_to_string(dir.path("out.spef")).unwrap(),
        extracted.spef().unwrap()
    );
    assert_eq!(
        fs::read_to_string(dir.path("out.spice")).unwrap(),
        extracted.spice("dut").unwrap()
    );
    assert_eq!(
        fs::read_to_string(dir.path("out.json")).unwrap(),
        extracted.json().unwrap()
    );
    // The stackup in TOML, the slabs of a stackup as the dielectric, and
    // a reduction are all options of the same command.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.toml",
        "--json",
        "toml.json",
        "--epsilon-r",
        "3.9",
        "--ground-plane",
        "0",
        "--max-edge",
        "1",
        "--max-cell",
        "1000",
    ]);
    assert!(ok, "{stderr}");
    assert_eq!(
        fs::read_to_string(dir.path("toml.json")).unwrap(),
        extracted.json().unwrap()
    );
    // The slabs of a stackup as the dielectric, in thin sheets so that the
    // stratified solve is quick, with a reduction and another design name.
    let stratified = |more: &[&str], spef: &str| {
        let mut args = vec![
            "--layout",
            "layout.json",
            "--stackup",
            "stratified.json",
            "--spef",
            spef,
            "--stratified",
            "--thin",
            "--max-edge",
            "2.5",
            "--max-cell",
            "1000",
        ];
        args.extend(more);
        dir.pex(&args)
    };
    let (ok, stderr) = stratified(&["--threshold", "1e-16", "--design", "chip"], "slabs.spef");
    assert!(ok, "{stderr}");
    let slabs = fs::read_to_string(dir.path("slabs.spef")).unwrap();
    assert!(slabs.contains("*DESIGN \"chip\""), "{slabs}");
    assert_ne!(slabs, extracted.spef().unwrap());
    // An open backside of another permittivity under another half space.
    let (ok, stderr) = stratified(
        &[
            "--backside",
            "open",
            "--open-epsilon-r",
            "2.0",
            "--top-epsilon-r",
            "2.0",
        ],
        "open.spef",
    );
    assert!(ok, "{stderr}");
    assert_ne!(fs::read_to_string(dir.path("open.spef")).unwrap(), slabs);
    let (ok, stderr) = stratified(&["--backside", "side"], "side.spef");
    assert!(
        !ok && stderr.contains("--backside is open or ground"),
        "{stderr}"
    );
    assert!(!dir.exists("side.spef"));
    // A wrong command line is refused before anything is read.
    let (_, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "x",
        "--epsilon-r",
        "3.9",
        "--stratified",
    ]);
    assert!(
        stderr.contains("two dielectrics") && stderr.contains("USAGE"),
        "{stderr}"
    );
    let (ok, stderr) = dir.pex(&["--layout", "layout.json", "--spef", "x"]);
    assert!(!ok && stderr.contains("--stackup is needed"), "{stderr}");
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.txt",
        "--spef",
        "x",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(
        !ok && stderr.contains("neither a .json nor a .toml"),
        "{stderr}"
    );
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "x",
        "--epsilon-r",
        "3.9",
        "--max-edge",
        "wide",
    ]);
    assert!(!ok && stderr.contains("needs a number"), "{stderr}");
    let (ok, _) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(!ok);
    assert!(!dir.exists("x"));
}

fn stratified_stackup() -> String {
    r#"{ "dielectrics": [
        { "z_bottom_um": 0.0, "thickness_um": 3.0, "epsilon_r": 3.9 },
        { "z_bottom_um": 3.0, "thickness_um": 2.0, "epsilon_r": 7.0 }
      ],
      "conductors": [
        { "name": "M1", "gds_layer": 68, "gds_datatype": 20, "z_bottom_um": 0.5,
          "thickness_um": 0.3, "sheet_resistance_ohm_per_sq": 0.1, "etch_bias_um": 0.0 },
        { "name": "M2", "gds_layer": 69, "gds_datatype": 20, "z_bottom_um": 1.3,
          "thickness_um": 0.3, "sheet_resistance_ohm_per_sq": 0.05, "etch_bias_um": 0.0 }
      ],
      "vias": [ { "lower": "M1", "upper": "M2", "resistance_per_cut_ohm": 2.0, "cut_width_um": 1.0 } ]
    }"#
    .to_string()
}

/// The square of 10 by 10 µm, the net `q` with the ports `a` and `b`, in
/// the JSON form the command reads.
const SQUARE_JSON: &str = r#"{ "dbu_um": 0.001,
    "shapes": [ { "layer": "M1", "net": "q", "outline": [[0, 0], [10000, 0], [10000, 10000], [0, 10000]] } ],
    "cuts": [],
    "pins": [
      { "name": "a", "kind": "port", "direction": "input", "layer": "M1", "min": [500, 500], "max": [1500, 1500] },
      { "name": "b", "kind": "port", "direction": "output", "layer": "M1", "min": [8500, 8500], "max": [9500, 9500] }
    ] }"#;

#[test]
fn the_command_extracts_an_over_limit_layout_by_the_windowed_path() {
    let dir = Directory::new("windowed");
    fs::write(dir.path("square.json"), SQUARE_JSON).unwrap();
    // The square in 10,000 thin panels over a ground plane.
    let square = |more: &[&str]| {
        let mut args = vec![
            "--layout",
            "square.json",
            "--stackup",
            "stackup.json",
            "--epsilon-r",
            "3.9",
            "--ground-plane",
            "0",
            "--thin",
            "--max-edge",
            "0.1",
        ];
        args.extend_from_slice(more);
        dir.pex(&args)
    };
    // Sections of half a micrometre in windows of a tenth: the three
    // files are written, and the summary says the windowed path.
    let (ok, stderr) = square(&[
        "--spef",
        "out.spef",
        "--spice",
        "out.spice",
        "--json",
        "out.json",
        "--halo",
        "0.1",
        "--section",
        "0.5",
    ]);
    assert!(ok, "{stderr}");
    let json = fs::read_to_string(dir.path("out.json")).unwrap();
    assert!(
        json.contains(r#""path": "windowed"#)
            && json.contains(r#""halo_um": 0.1"#)
            && json.contains(r#""section_um": 0.5"#)
            && json.contains(r#""windows": 400"#)
            && json.contains(r#""largest_window": 77"#)
            && json.contains(r#""complete": false"#),
        "{json}"
    );
    let spef = fs::read_to_string(dir.path("out.spef")).unwrap();
    assert!(
        spef.contains("*D_NET q ") && spef.contains("*P a I"),
        "{spef}"
    );
    assert_eq!(
        ports(&fs::read_to_string(dir.path("out.spice")).unwrap()),
        ["a", "b"]
    );
    // On four threads the three files are the same bytes.
    let (ok, stderr) = square(&[
        "--spef",
        "four.spef",
        "--spice",
        "four.spice",
        "--json",
        "four.json",
        "--halo",
        "0.1",
        "--section",
        "0.5",
        "--threads",
        "4",
    ]);
    assert!(ok, "{stderr}");
    for which in ["spef", "spice", "json"] {
        assert_eq!(
            fs::read_to_string(dir.path(&format!("four.{which}"))).unwrap(),
            fs::read_to_string(dir.path(&format!("out.{which}"))).unwrap(),
            "{which}"
        );
    }
    // Below the limit, in panels of half a micrometre, the path is dense,
    // and windowed under --windowed with the controls given.
    let (_, stderr) = square(&["--json", "dense.json", "--max-edge", "0.5"]);
    assert!(stderr.is_empty(), "{stderr}");
    let dense = fs::read_to_string(dir.path("dense.json")).unwrap();
    assert!(dense.contains(r#""path": "dense"#), "{dense}");
    let (ok, stderr) = square(&[
        "--json",
        "forced.json",
        "--max-edge",
        "0.5",
        "--windowed",
        "--halo",
        "0.5",
        "--section",
        "2.5",
    ]);
    assert!(ok, "{stderr}");
    let forced = fs::read_to_string(dir.path("forced.json")).unwrap();
    assert!(
        forced.contains(r#""path": "windowed"#)
            && forced.contains(r#""windows": 16"#)
            && forced.contains(r#""complete": false"#),
        "{forced}"
    );
    assert_ne!(forced, dense);
    // The model of two nets, windowed with a finite halo, is the same file
    // from the command and from the library.
    let mut options = options();
    options.windowed = true;
    options.windows = WindowControl {
        halo_um: 1.5,
        section_um: 2.5,
        threads: 1,
    };
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--json",
        "model.json",
        "--epsilon-r",
        "3.9",
        "--ground-plane",
        "0",
        "--max-edge",
        "1",
        "--max-cell",
        "1000",
        "--windowed",
        "--halo",
        "1.5",
        "--section",
        "2.5",
    ]);
    assert!(ok, "{stderr}");
    assert_eq!(
        fs::read_to_string(dir.path("model.json")).unwrap(),
        run(&two_nets(), &options).json().unwrap()
    );
    // A halo that is negative, a section that is not positive and a value
    // that is not a number are refused, and nothing is written.
    for (args, message) in [
        (
            &["--json", "x.json", "--halo", "-1"][..],
            "halo_um must not be negative",
        ),
        (
            &["--json", "x.json", "--halo", "0.1", "--section", "0"][..],
            "section_um must be positive",
        ),
        (
            &["--json", "x.json", "--halo", "wide"][..],
            "--halo needs a number",
        ),
        (
            &["--json", "x.json", "--section", "wide"][..],
            "--section needs a number",
        ),
        // A thread count that is not a whole number of one or more.
        (
            &["--json", "x.json", "--threads", "0"][..],
            "--threads needs a whole number of 1 or more, got \"0\"",
        ),
        (
            &["--json", "x.json", "--threads", "-2"][..],
            "--threads needs a whole number of 1 or more",
        ),
        (
            &["--json", "x.json", "--threads", "1.5"][..],
            "--threads needs a whole number of 1 or more",
        ),
        (
            &["--json", "x.json", "--threads", "many"][..],
            "--threads needs a whole number of 1 or more",
        ),
        (
            &["--json", "x.json", "--threads"][..],
            "--threads needs a value",
        ),
    ] {
        let (ok, stderr) = square(args);
        assert!(!ok && stderr.contains(message), "{stderr}");
        assert!(!dir.exists("x.json"));
    }
}

#[test]
fn a_command_over_the_dense_limit_fails_and_writes_nothing() {
    let dir = Directory::new("dense");
    fs::write(dir.path("square.json"), SQUARE_JSON).unwrap();
    // 10,000 thin panels, above the dense limit. Under the default
    // controls the one section holds the whole square and its halo every
    // panel, so its window is the mesh: refused, and nothing is written.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "square.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "out.spef",
        "--spice",
        "out.spice",
        "--json",
        "out.json",
        "--epsilon-r",
        "3.9",
        "--thin",
        "--max-edge",
        "0.1",
    ]);
    assert!(!ok, "{stderr}");
    assert!(
        stderr.contains(
            "the window of conductor `q` holds 10000 panels, above the limit of 8192 of one \
             dense solve: shorten the section or the halo, or coarsen the panels"
        ),
        "{stderr}"
    );
    assert!(!dir.exists("out.spef") && !dir.exists("out.spice") && !dir.exists("out.json"));
    // An infinite halo takes the whole mesh in every window.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "square.json",
        "--stackup",
        "stackup.json",
        "--json",
        "out.json",
        "--epsilon-r",
        "3.9",
        "--thin",
        "--max-edge",
        "0.1",
        "--halo",
        "inf",
        "--section",
        "inf",
    ]);
    assert!(!ok && stderr.contains("holds 10000 panels"), "{stderr}");
    assert!(!dir.exists("out.json"));
    // A refused layout leaves nothing behind either.
    fs::write(dir.path("short.json"), r#"{ "dbu_um": 0.001,
            "shapes": [ { "layer": "M1", "net": "a", "outline": [[0, 0], [10000, 0], [10000, 2000], [0, 2000]] },
                        { "layer": "M1", "net": "b", "outline": [[5000, 0], [15000, 0], [15000, 2000], [5000, 2000]] } ],
            "cuts": [], "pins": [] }"#).unwrap();
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "short.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "out.spef",
        "--json",
        "out.json",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(!ok && stderr.contains("a short"), "{stderr}");
    assert!(!dir.exists("out.spef") && !dir.exists("out.json"));
    // A destination that cannot be written leaves every file as it was:
    // the file staged before it is not published, an existing file of that
    // name stays, and no staging file is left behind.
    fs::write(dir.path("existing.spef"), "old\n").unwrap();
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "existing.spef",
        "--spice",
        "no-dir/out.spice",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(!ok && stderr.contains("cannot write"), "{stderr}");
    assert_eq!(
        fs::read_to_string(dir.path("existing.spef")).unwrap(),
        "old\n"
    );
    assert!(!dir.exists("no-dir/out.spice"));
    let leftovers = staging_files(&dir);
    assert!(leftovers.is_empty(), "{leftovers:?}");
    // A directory is staged beside but not renamed over, so the fault comes
    // after the outputs before it have been replaced: they are put back, a
    // new one is removed, and no staging file is left behind.
    fs::create_dir(dir.path("out.dir")).unwrap();
    for outputs in [
        ["existing.spef", "new.spice", "out.dir"],
        ["out.dir", "new.spice", "existing.spef"],
        ["existing.spef", "out.dir", "new.spice"],
    ] {
        let mut args = vec![
            "--layout",
            "layout.json",
            "--stackup",
            "stackup.json",
            "--epsilon-r",
            "3.9",
        ];
        // The files are published in the order SPEF, SPICE, JSON.
        for (flag, path) in ["--spef", "--spice", "--json"].into_iter().zip(outputs) {
            args.extend([flag, path]);
        }
        let (ok, stderr) = dir.pex(&args);
        assert!(!ok && stderr.contains("cannot write out.dir"), "{stderr}");
        assert_eq!(
            fs::read_to_string(dir.path("existing.spef")).unwrap(),
            "old\n"
        );
        assert!(!dir.exists("new.spice"));
        assert_eq!(fs::read_dir(dir.path("out.dir")).unwrap().count(), 0);
        let leftovers = staging_files(&dir);
        assert!(leftovers.is_empty(), "{leftovers:?}");
    }
    // A run that succeeds replaces the file and keeps no copy of it.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "existing.spef",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(ok, "{stderr}");
    assert!(fs::read_to_string(dir.path("existing.spef"))
        .unwrap()
        .starts_with("*SPEF"));
    let leftovers = staging_files(&dir);
    assert!(leftovers.is_empty(), "{leftovers:?}");
    // Two outputs, or an output and an input, are not one file.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "same",
        "--json",
        "./same",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(!ok && stderr.contains("name the same file"), "{stderr}");
    assert!(!dir.exists("same"));
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "layout.json",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(!ok && stderr.contains("name the same file"), "{stderr}");
    assert_eq!(fs::read_to_string(dir.path("layout.json")).unwrap(), JSON);
}

/// The model without the port `out`: the net `out` keeps its one instance
/// pin.
const ONE_PIN_JSON: &str = r#"{ "dbu_um": 0.001,
    "shapes": [
      { "layer": "M1", "net": "in",  "outline": [[0, 0], [10000, 0], [10000, 2000], [0, 2000]] },
      { "layer": "M2", "net": "in",  "outline": [[8000, 0], [20000, 0], [20000, 2000], [8000, 2000]] },
      { "layer": "M2", "net": "out", "outline": [[12000, 4000], [22000, 4000], [22000, 6000], [12000, 6000]] }
    ],
    "cuts": [ { "via": 0, "centre": [9000, 1000] } ],
    "pins": [
      { "name": "in",  "kind": "port",     "direction": "input",  "layer": "M1",
        "min": [500, 500],     "max": [1500, 1500] },
      { "name": "A",   "kind": "instance", "path": ["U1"], "direction": "input",
        "layer": "M2", "min": [18500, 500], "max": [19500, 1500] },
      { "name": "Z",   "kind": "instance", "path": ["U1"], "direction": "output",
        "layer": "M2", "min": [12500, 4500], "max": [13500, 5500] }
    ]
  }"#;

#[test]
fn the_command_names_a_net_it_leaves_out_on_stderr() {
    let dir = Directory::new("warning");
    // The net `out` with no pin at all.
    let no_pin = ONE_PIN_JSON.replace(
        r#",
      { "name": "Z",   "kind": "instance", "path": ["U1"], "direction": "output",
        "layer": "M2", "min": [12500, 4500], "max": [13500, 5500] }"#,
        "",
    );
    assert_ne!(no_pin, ONE_PIN_JSON);
    fs::write(dir.path("no_pin.json"), no_pin).unwrap();
    fs::write(dir.path("one_pin.json"), ONE_PIN_JSON).unwrap();
    // A SPEF file alone: no JSON summary carries the warning, so the
    // command prints it, and the net is in no block.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "no_pin.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "out.spef",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(ok, "{stderr}");
    assert!(
        stderr.contains("pex: warning: too_few_pins: net `out` has 0 pins and no network"),
        "{stderr}"
    );
    let spef = fs::read_to_string(dir.path("out.spef")).unwrap();
    assert!(
        spef.contains("*D_NET in ") && !spef.contains("*D_NET out "),
        "{spef}"
    );
    // A SPICE subcircuit alone names it the same way.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "no_pin.json",
        "--stackup",
        "stackup.json",
        "--spice",
        "out.spice",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(ok, "{stderr}");
    assert!(stderr.contains("too_few_pins: net `out`"), "{stderr}");
    // A net with one pin is in the file, with no warning.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "one_pin.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "one.spef",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(ok && stderr.is_empty(), "{stderr}");
    let spef = fs::read_to_string(dir.path("one.spef")).unwrap();
    assert!(spef.contains("*D_NET out "), "{spef}");
    // A layout with every net extracted prints no warning.
    let (ok, stderr) = dir.pex(&[
        "--layout",
        "layout.json",
        "--stackup",
        "stackup.json",
        "--spef",
        "all.spef",
        "--epsilon-r",
        "3.9",
    ]);
    assert!(ok && stderr.is_empty(), "{stderr}");
}
