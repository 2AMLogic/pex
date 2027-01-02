//! The narrowband extraction of `pex --stratified --frequency`: metal
//! resistances, `C_eff` and substrate conductances at one frequency.
//!
//! The fixture: two 10 by 1 µm wires `a` and `b` of 0.4 µm thick M1
//! (0.1 ohm per square) 1 µm apart, resting *on* 4 µm of 10 S/m silicon
//! (ε_r 11.9) over a grounded backside, under 3 µm of oxide (ε_r 3.9) and
//! air. Two ports on each wire, 1 µm cells, panels of at most 1 µm, thick
//! surfaces, the default solver settings. Beside them a wire with no pin,
//! held at zero volts, and a floating one.
//!
//! Metal on the silicon surface is what makes the pair branch-realizable:
//! above a grounded substrate both wires induce charge of one sign on it,
//! `Re Y_ab > 0`, and the branch between them would be negative.
//!
//! At 10 GHz, tolerances relative to the largest entry: the nets shorted
//! against the conductor-level `G` and `C_eff`, 1e-7; TICER's direct
//! currents at 1e-12 s, 1e-9; ngspice against the complex nodal reference,
//! 1e-8 (measured 2.0e-14). Each net has 9.4e-5 to 1.03e-4 S to ground and
//! 3.36e-5 S to the other.
//!
//! `cargo test -p pex --test narrowband -- --nocapture` prints the figures.

mod common;

use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::fs;
use std::path::Path;
use std::process::Command;

use common::{ngspice_on_path, ngspice_raw, parse_raw};
use pex::capacitance::{
    mesh, solve_admittance, Admittance, Backside, Boundary, Medium, SolveControl, StratifiedMedium,
};
use pex::layout::{Direction, Layout, Pin, PinKind, Shape};
use pex::pipeline::{
    extract, Code, Dielectric, Error, Extraction, Options, Solve, CONDUCTANCE_STAGE,
};
use pex::reduce::{Element, Kind, Network};
use pex::resistance::Point;
use pex::stackup::corner::Corners;
use pex::stackup::{ConductorLayer, DielectricLayer, Stackup};
use pex::verify;

const FREQUENCY_HZ: f64 = 1e10;
const SIGMA_S_PER_M: f64 = 10.0;

/// The fixture's stack, with the conductors' bottom face at `z_um`.
fn stackup(z_um: f64, sigma: f64) -> Stackup {
    let slab = |z_bottom_um, thickness_um, epsilon_r, conductivity_s_per_m| DielectricLayer {
        z_bottom_um,
        thickness_um,
        epsilon_r,
        conductivity_s_per_m,
        loss_tangent: 0.0,
    };
    Stackup {
        dielectrics: vec![slab(-4.0, 4.0, 11.9, sigma), slab(0.0, 3.0, 3.9, 0.0)],
        conductors: vec![ConductorLayer {
            name: "M1".into(),
            gds_layer: 68,
            gds_datatype: 20,
            z_bottom_um: z_um,
            thickness_um: 0.4,
            sheet_resistance_ohm_per_sq: 0.1,
            etch_bias_um: 0.0,
            tc1_per_k: None,
            tc2_per_k2: None,
        }],
        vias: vec![],
        reference_temperature_c: None,
    }
}

fn wire(net: Option<&str>, y_um: f64, floating: bool) -> Shape {
    let (y0, y1) = ((y_um * 1000.0) as i64, (y_um * 1000.0) as i64 + 1000);
    Shape {
        layer: "M1".into(),
        floating,
        net: net.map(Into::into),
        outline: vec![
            Point::new(0, y0),
            Point::new(10_000, y0),
            Point::new(10_000, y1),
            Point::new(0, y1),
        ],
        holes: vec![],
    }
}

fn port(name: &str, x: i64, y: i64) -> Pin {
    Pin {
        name: name.into(),
        kind: PinKind::Port,
        direction: Direction::InOut,
        layer: "M1".into(),
        min: Point::new(x, y),
        max: Point::new(x + 1000, y + 1000),
    }
}

/// The nets `a` and `b`, a held wire with no pin and a floating one.
fn layout() -> Layout {
    Layout {
        dbu_um: 0.001,
        shapes: vec![
            wire(Some("a"), 0.0, false),
            wire(Some("b"), 2.0, false),
            wire(None, 4.0, false),
            wire(None, -2.0, true),
        ],
        cuts: vec![],
        pins: vec![
            port("a0", 0, 0),
            port("a1", 9000, 0),
            port("b0", 0, 2000),
            port("b1", 9000, 2000),
        ],
    }
}

fn options(frequency_hz: Option<f64>) -> Options {
    let mut options = Options {
        frequency_hz,
        ..Options::default()
    };
    options.panels.max_edge_um = 1.0;
    options.sheets.max_cell = 1000.0;
    options
}

fn stratified(stackup: &Stackup) -> Dielectric {
    Dielectric::Stratified(StratifiedMedium::new(stackup, 1.0, Backside::Ground).unwrap())
}

fn run(layout: &Layout, stackup: &Stackup, options: &Options) -> Result<Extraction, Error> {
    extract(layout, stackup, &stratified(stackup), options)
}

fn narrowband(frequency_hz: f64) -> Extraction {
    let stack = stackup(0.0, SIGMA_S_PER_M);
    run(&layout(), &stack, &options(Some(frequency_hz))).unwrap()
}

/// The conductor-level solve of the fixture on the pipeline's own mesh.
fn conductor_level(frequency_hz: f64) -> Admittance {
    let stack = stackup(0.0, SIGMA_S_PER_M);
    let options = options(None);
    let layout = layout();
    let nets = layout.resolve(&stack).unwrap();
    let mut geometry = nets.geometry(options.surface);
    for net in nets.nets().iter().filter(|net| net.floating) {
        geometry.floating.insert(net.name.clone());
    }
    let panels = mesh(&geometry, &options.panels).unwrap();
    let medium = StratifiedMedium::new(&stack, 1.0, Backside::Ground).unwrap();
    solve_admittance(&panels, &medium, frequency_hz, &SolveControl::default()).unwrap()
}

/// The nodal matrix of the conductances, or of the capacitances, of
/// `network`, ground at zero volts and left out.
fn nodal(network: &Network, conductance: bool) -> Vec<Vec<f64>> {
    let index: BTreeMap<&str, usize> = network
        .nodes()
        .iter()
        .enumerate()
        .map(|(k, node)| (node.name.as_str(), k))
        .collect();
    let mut matrix = vec![vec![0.0; index.len()]; index.len()];
    for element in network.elements() {
        let value = match element.kind {
            Kind::Conductance(value) if conductance => value,
            Kind::Capacitance(value) if !conductance => value,
            _ => continue,
        };
        let a = index[element.a.as_str()];
        matrix[a][a] += value;
        if let Some(b) = &element.b {
            let b = index[b.as_str()];
            matrix[b][b] += value;
            matrix[a][b] -= value;
            matrix[b][a] -= value;
        }
    }
    matrix
}

/// `matrix` with the reference node appended, so every row sums to zero.
fn with_reference(matrix: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut full: Vec<Vec<f64>> = matrix.to_vec();
    for row in &mut full {
        row.push(-row.iter().sum::<f64>());
    }
    let last: Vec<f64> = (0..=matrix.len())
        .map(|j| -full.iter().map(|row| row[j]).sum::<f64>())
        .collect();
    full.push(last);
    full
}

fn largest(matrix: &[Vec<f64>]) -> f64 {
    matrix.iter().flatten().fold(0.0, |m, v| m.max(v.abs()))
}

fn close(a: f64, b: f64, rtol: f64) -> bool {
    (a - b).abs() <= rtol * a.abs().max(b.abs())
}

/// The net of a node, `<net>:<layer>:<k>` or a pin named after its net.
fn net_of(node: &str) -> usize {
    usize::from(node.starts_with('b'))
}

/// The rows and columns of the nets `a` and `b` in a conductor matrix.
fn nets_of(y: &Admittance, matrix: &[Vec<f64>]) -> [[f64; 2]; 2] {
    let at = |name: &str| y.conductors.iter().position(|c| c == name).unwrap();
    let rows = [at("a"), at("b")];
    rows.map(|r| rows.map(|c| matrix[r][c]))
}

#[test]
fn shorting_each_net_recovers_the_conductor_admittance() {
    let extraction = narrowband(FREQUENCY_HZ);
    let network = &extraction.network;
    let y = conductor_level(FREQUENCY_HZ);
    // The two nets and the held wire have rows; the floating one has none.
    assert_eq!(y.conductors.len(), 3);
    assert_eq!(extraction.summary.floating.conductors, 1);
    let groups: Vec<usize> = network.nodes().iter().map(|n| net_of(&n.name)).collect();
    for (conductance, matrix) in [(true, &y.conductance), (false, &y.capacitance)] {
        let expected = nets_of(&y, matrix);
        // Both branch kinds are there to be recovered.
        assert!(expected[0][0] > 0.0 && expected[0][1] < 0.0, "{expected:?}");
        assert!(expected[0][0] + expected[0][1] > 0.0, "{expected:?}");
        let expected: Vec<Vec<f64>> = expected.iter().map(|row| row.to_vec()).collect();
        let scale = largest(&expected);
        for volts in [[1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, -1.0]] {
            // Every node of a net at that net's voltage, its rows summed:
            // `Pᵀ M P v` of the nodal matrix against the conductor matrix.
            let mut actual = [0.0; 2];
            for (row, &g) in nodal(network, conductance).iter().zip(&groups) {
                actual[g] += row
                    .iter()
                    .zip(&groups)
                    .map(|(m, &j)| m * volts[j])
                    .sum::<f64>();
            }
            for (actual, row) in actual.iter().zip(&expected) {
                let want = row[0] * volts[0] + row[1] * volts[1];
                assert!(
                    (actual - want).abs() <= 1e-7 * scale,
                    "conductance {conductance}, {volts:?}: {actual:e}, expected {want:e}"
                );
            }
        }
    }
}

#[test]
fn the_summary_totals_are_the_substrate_alone() {
    let extraction = narrowband(FREQUENCY_HZ);
    let y = conductor_level(FREQUENCY_HZ);
    let g = nets_of(&y, &y.conductance);
    let summary = &extraction.summary;
    let narrowband = summary.narrowband.as_ref().unwrap();
    assert_eq!(narrowband.frequency_hz, FREQUENCY_HZ);
    assert_eq!(narrowband.conductance_stage, Some(CONDUCTANCE_STAGE));
    for (i, (net, other)) in summary.nets.iter().zip(["b", "a"]).enumerate() {
        let totals = net.substrate_conductance.as_ref().unwrap();
        let coupling = -g[i][1 - i];
        assert!(
            close(totals.coupling_s[other], coupling, 1e-7),
            "{totals:?}"
        );
        assert!(
            close(totals.ground_s, g[i][i] - coupling, 1e-7),
            "{totals:?}"
        );
        eprintln!(
            "net {}: {:e} S to ground, {coupling:e} S to {other}",
            net.name, totals.ground_s
        );
    }
    // A hundred times the metal resistance changes no substrate total.
    let mut resistive = stackup(0.0, SIGMA_S_PER_M);
    resistive.conductors[0].sheet_resistance_ohm_per_sq *= 100.0;
    let other = run(&layout(), &resistive, &options(Some(FREQUENCY_HZ))).unwrap();
    for (a, b) in summary.nets.iter().zip(&other.summary.nets) {
        assert_eq!(a.substrate_conductance, b.substrate_conductance);
        assert!(close(
            b.resistance_ohm[0].ohm,
            100.0 * a.resistance_ohm[0].ohm,
            1e-9
        ));
    }
    // Reduced, the totals are still those of the extracted network.
    let mut reduced = options(Some(FREQUENCY_HZ));
    reduced.threshold_s = 1e-12;
    let stack = stackup(0.0, SIGMA_S_PER_M);
    let reduced = run(&layout(), &stack, &reduced).unwrap();
    assert!(reduced.summary.reduction.nodes_after < reduced.summary.reduction.nodes_before);
    for (a, b) in summary.nets.iter().zip(&reduced.summary.nets) {
        assert_eq!(a.substrate_conductance, b.substrate_conductance);
    }
    let json = extraction.json().unwrap();
    for member in [
        r#""frequency_hz": 10000000000.0"#,
        r#""conductance_stage": "extracted_before_reduction""#,
        r#""ground_s""#,
        r#""coupling_s""#,
    ] {
        assert!(json.contains(member), "{member}: {json}");
    }
}

/// Reciprocal and passive, with no negative branch, every row and the
/// reference conserving current.
fn assert_physical(network: &Network) {
    for element in network.elements() {
        assert!(element.kind.value().is_finite() && element.kind.value() > 0.0);
    }
    let g = nodal(network, true);
    let full_g = with_reference(&g);
    verify::conductance(&full_g, 1e-9 * largest(&full_g)).unwrap();
    let c = nodal(network, false);
    verify::capacitance(&c, 1e-9 * largest(&c)).unwrap();
}

#[test]
fn the_network_is_passive_and_ticer_keeps_its_direct_current_behaviour() {
    let full = narrowband(FREQUENCY_HZ);
    let mut reducing = options(Some(FREQUENCY_HZ));
    reducing.threshold_s = 1e-12;
    let stack = stackup(0.0, SIGMA_S_PER_M);
    let reduced = run(&layout(), &stack, &reducing).unwrap();
    let report = &reduced.summary.reduction;
    assert!(report.nodes_after < report.nodes_before, "{report:?}");
    for extraction in [&full, &reduced] {
        assert_physical(&extraction.network);
    }
    // The direct currents among the retained nodes are those of the
    // unreduced network with the eliminated nodes floating.
    let index: BTreeMap<&str, usize> = full
        .network
        .nodes()
        .iter()
        .enumerate()
        .map(|(k, node)| (node.name.as_str(), k))
        .collect();
    let kept: Vec<usize> = reduced
        .network
        .nodes()
        .iter()
        .map(|node| index[node.name.as_str()])
        .collect();
    let complex: Vec<Vec<[f64; 2]>> = nodal(&full.network, true)
        .iter()
        .map(|row| row.iter().map(|&g| [g, 0.0]).collect())
        .collect();
    let expected = schur(complex, &kept);
    let found = nodal(&reduced.network, true);
    let scale = largest(&found);
    for (row, want) in found.iter().zip(&expected) {
        for (&got, want) in row.iter().zip(want) {
            assert!((got - want[0]).abs() <= 1e-9 * scale, "{got} {want:?}");
        }
    }
}

fn div(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    let s = b[0] * b[0] + b[1] * b[1];
    [
        (a[0] * b[0] + a[1] * b[1]) / s,
        (a[1] * b[0] - a[0] * b[1]) / s,
    ]
}

fn mul(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]
}

/// The Schur complement of the complex nodal `matrix` onto `kept`, every
/// other node eliminated.
fn schur(mut matrix: Vec<Vec<[f64; 2]>>, kept: &[usize]) -> Vec<Vec<[f64; 2]>> {
    let n = matrix.len();
    for k in (0..n).filter(|k| !kept.contains(k)) {
        let pivot_row = matrix[k].clone();
        for (i, row) in matrix.iter_mut().enumerate() {
            let factor = div(row[k], pivot_row[k]);
            if i == k || factor == [0.0, 0.0] {
                continue;
            }
            for (entry, &pivot) in row.iter_mut().zip(&pivot_row) {
                let product = mul(factor, pivot);
                *entry = [entry[0] - product[0], entry[1] - product[1]];
            }
        }
        for row in &mut matrix {
            row[k] = [0.0, 0.0];
        }
        matrix[k].fill([0.0, 0.0]);
    }
    kept.iter()
        .map(|&i| kept.iter().map(|&j| matrix[i][j]).collect())
        .collect()
}

#[test]
fn ngspice_ac_currents_match_the_complex_nodal_reference() {
    if !ngspice_on_path() {
        eprintln!("skipped: ngspice is not on PATH");
        return;
    }
    let extraction = narrowband(FREQUENCY_HZ);
    let network = &extraction.network;
    let omega = TAU * FREQUENCY_HZ;
    let (g, c) = (nodal(network, true), nodal(network, false));
    let matrix = g
        .iter()
        .zip(&c)
        .map(|(g, c)| g.iter().zip(c).map(|(&g, &c)| [g, omega * c]).collect())
        .collect();
    let ports = ["a0", "a1", "b0", "b1"];
    let kept: Vec<usize> = ports
        .iter()
        .map(|port| {
            network
                .nodes()
                .iter()
                .position(|n| n.name == *port)
                .unwrap()
        })
        .collect();
    let expected = schur(matrix, &kept);
    let spice = extraction.spice("dut").unwrap();
    let mut worst = 0.0f64;
    for driven in 0..ports.len() {
        let text = ngspice_raw(|raw: &Path| {
            let mut deck = String::from("* narrowband network\n");
            deck.push_str(&spice);
            for (p, port) in ports.iter().enumerate() {
                let volt = u8::from(p == driven);
                deck.push_str(&format!("Vp{p} {port} 0 DC 0 AC {volt} 0\n"));
            }
            deck.push_str(&format!("XDUT {} dut\n", ports.join(" ")));
            deck.push_str(&format!(
                ".ac dec 10 {FREQUENCY_HZ} {}\n.control\nrun\nset filetype=ascii\nwrite {} \
                 i(vp0) i(vp1) i(vp2) i(vp3)\n.endc\n.end\n",
                10.0 * FREQUENCY_HZ,
                raw.display()
            ));
            deck
        });
        let point = &parse_raw(&text).points[0];
        assert!(close(point[0][0], FREQUENCY_HZ, 1e-12), "{text}");
        let scale = expected
            .iter()
            .fold(0.0f64, |m, row| m.max(row[driven][0].hypot(row[driven][1])));
        for (p, row) in expected.iter().enumerate() {
            // ngspice reports the current out of the port.
            let [re, im] = point[1 + p].map(|v| -v);
            let error = (re - row[driven][0]).hypot(im - row[driven][1]) / scale;
            worst = worst.max(error);
            assert!(error <= 1e-8, "port {p}, port {driven} driven: {error:e}");
        }
    }
    eprintln!("ngspice against the complex nodal reference: {worst:e}");
}

/// Every element of the network, its ends by name and its value by bits.
fn branches(extraction: &Extraction) -> (Vec<String>, Vec<(Element, u64)>) {
    let network = &extraction.network;
    (
        network.nodes().iter().map(|n| n.name.clone()).collect(),
        network
            .elements()
            .into_iter()
            .map(|e| {
                let bits = e.kind.value().to_bits();
                (e, bits)
            })
            .collect(),
    )
}

#[test]
fn zero_frequency_and_insulating_slabs_are_the_electrostatic_extraction() {
    let conducting = stackup(0.0, SIGMA_S_PER_M);
    let insulating = stackup(0.0, 0.0);
    let reference = run(&layout(), &insulating, &options(None)).unwrap();
    assert!(reference.summary.narrowband.is_none());
    assert!(!reference.json().unwrap().contains("narrowband"));
    // Conduction is ignored with a warning and changes nothing else.
    for frequency in [None, Some(0.0)] {
        let found = run(&layout(), &conducting, &options(frequency)).unwrap();
        assert_eq!(branches(&found), branches(&reference));
        let codes: Vec<Code> = found.summary.warnings.iter().map(|w| w.code()).collect();
        assert_eq!(codes, [Code::TooFewPins, Code::ConductivityIgnored]);
        assert!(found.json().unwrap().contains(r#""conductivity_ignored""#));
        assert_eq!(found.spef().unwrap(), reference.spef().unwrap());
        assert!(found.summary.nets[0].substrate_conductance.is_none());
    }
    // A positive frequency over insulators, dense and windowed.
    for windowed in [false, true] {
        let mut electrostatic = options(None);
        electrostatic.windowed = windowed;
        let mut asked = options(Some(FREQUENCY_HZ));
        asked.windowed = windowed;
        let electrostatic = run(&layout(), &insulating, &electrostatic).unwrap();
        let found = run(&layout(), &insulating, &asked).unwrap();
        assert_eq!(branches(&found), branches(&electrostatic));
        assert_eq!(found.spef().unwrap(), electrostatic.spef().unwrap());
        assert_eq!(found.summary.warnings, electrostatic.summary.warnings);
        assert_eq!(matches!(found.summary.solve, Solve::Windowed(_)), windowed);
        let narrowband = found.summary.narrowband.unwrap();
        assert_eq!(narrowband.conductance_stage, None);
        assert!(!found.summary.nets.is_empty());
        for net in &found.summary.nets {
            assert!(net.substrate_conductance.is_none(), "{}", net.name);
        }
    }
}

#[test]
fn what_cannot_be_extracted_at_a_frequency_is_refused() {
    let stack = stackup(0.0, SIGMA_S_PER_M);
    for hertz in [-1.0, f64::INFINITY, f64::NAN] {
        let error = run(&layout(), &stack, &options(Some(hertz))).unwrap_err();
        assert!(matches!(error, Error::InvalidFrequency(_)), "{error}");
    }
    let homogeneous = Dielectric::Homogeneous(Medium {
        epsilon_r: 3.9,
        boundary: Boundary::GroundPlane { z_um: -4.0 },
    });
    for hertz in [0.0, FREQUENCY_HZ] {
        let error = extract(&layout(), &stack, &homogeneous, &options(Some(hertz))).unwrap_err();
        assert_eq!(error, Error::HomogeneousFrequency);
    }
    // Raised off the silicon, the branch between the wires is negative.
    let raised = stackup(0.8, SIGMA_S_PER_M);
    let error = run(&layout(), &raised, &options(Some(FREQUENCY_HZ))).unwrap_err();
    let Error::Join(pex::rc::Error::NegativeConductanceShare {
        node,
        other,
        value,
        tolerance,
    }) = &error
    else {
        panic!("{error}");
    };
    assert!(node.starts_with("a:M1:") && other.as_deref() == Some("b"));
    assert!(*value < -tolerance);
    assert!(
        error.to_string().contains("negative conductance"),
        "{error}"
    );
}

#[test]
fn spef_refuses_each_substrate_branch_and_names_the_frequency_otherwise() {
    // Two nets: the branch between them comes first.
    let error = narrowband(FREQUENCY_HZ).spef().unwrap_err();
    assert!(
        matches!(error, pex::spef::Error::ResistorBetweenNets { .. }),
        "{error}"
    );
    // One net has a conductance to ground alone.
    let stack = stackup(0.0, SIGMA_S_PER_M);
    let mut one = layout();
    one.shapes.truncate(1);
    one.pins.truncate(2);
    let found = run(&one, &stack, &options(Some(FREQUENCY_HZ))).unwrap();
    let error = found.spef().unwrap_err();
    assert!(
        matches!(error, pex::spef::Error::ResistorToGround { .. }),
        "{error}"
    );
    // With no pin there is no network and so no branch: the file that a
    // complex solve does give says at which frequency.
    one.pins.clear();
    let found = run(&one, &stack, &options(Some(FREQUENCY_HZ))).unwrap();
    let spef = found.spef().unwrap();
    assert!(
        spef.contains("// capacitance extracted at 10000000000 Hz\n"),
        "{spef}"
    );
}

const LAYOUT_JSON: &str = r#"{ "dbu_um": 0.001, "shapes": [
  { "layer": "M1", "net": "a", "outline": [[0,0],[10000,0],[10000,1000],[0,1000]] },
  { "layer": "M1", "net": "b", "outline": [[0,2000],[10000,2000],[10000,3000],[0,3000]] } ],
 "cuts": [], "pins": [
  { "name": "a0", "kind": "port", "direction": "inout", "layer": "M1", "min": [0,0], "max": [1000,1000] },
  { "name": "a1", "kind": "port", "direction": "inout", "layer": "M1", "min": [9000,0], "max": [10000,1000] },
  { "name": "b0", "kind": "port", "direction": "inout", "layer": "M1", "min": [0,2000], "max": [1000,3000] },
  { "name": "b1", "kind": "port", "direction": "inout", "layer": "M1", "min": [9000,2000], "max": [10000,3000] } ] }"#;

const PROCESS_TOML: &str = r#"vias = []
[[conductors]]
name = "M1"
gds_layer = 68
gds_datatype = 20
z_bottom_um = 0.0
thickness_um = 0.4
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = 0.0
"#;

const STRUCTURE_JSON: &str = r#"{ "format_version": 1, "length_unit_m": 1e-6, "entry_face": "top",
  "layers": [
    { "name": "silicon", "eps_r": [11.9, 0.0], "conductivity_s_m": 10.0 },
    { "name": "oxide", "eps_r": [3.9, 0.0], "thickness": 3.0 } ] }"#;

#[test]
fn the_command_extracts_a_narrowband_network_from_either_stack_form() {
    let dir = std::env::temp_dir().join(format!("pex-narrowband-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let native = format!(
        "{PROCESS_TOML}{}",
        "[[dielectrics]]\nz_bottom_um = -4.0\nthickness_um = 4.0\nepsilon_r = 11.9\n\
         conductivity_s_per_m = 10.0\n[[dielectrics]]\nz_bottom_um = 0.0\nthickness_um = 3.0\n\
         epsilon_r = 3.9\n"
    );
    fs::write(dir.join("layout.json"), LAYOUT_JSON).unwrap();
    fs::write(dir.join("native.toml"), native).unwrap();
    fs::write(
        dir.join("process.toml"),
        format!("dielectrics = []\n{PROCESS_TOML}"),
    )
    .unwrap();
    fs::write(dir.join("structure.json"), STRUCTURE_JSON).unwrap();
    let pex = |arguments: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_pex"))
            .current_dir(&dir)
            .args("--layout layout.json --stratified --max-edge 1 --max-cell 1000".split(' '))
            .args(arguments.split(' '))
            .output()
            .unwrap();
        (
            output.status.success(),
            String::from_utf8(output.stderr).unwrap(),
        )
    };
    let read = |name: &str| fs::read_to_string(dir.join(name)).unwrap();

    let (ok, stderr) =
        pex("--stackup native.toml --frequency 1e10 --spice native.spice --json native.json");
    assert!(ok, "{stderr}");
    assert!(!stderr.contains("conductivity_ignored"), "{stderr}");
    let (ok, stderr) = pex(
        "--stackup process.toml --structure structure.json --substrate-depth 4 \
         --frequency 1e10 --spice v1.spice --json v1.json",
    );
    assert!(ok, "{stderr}");
    assert_eq!(read("native.spice"), read("v1.spice"));
    assert_eq!(read("native.json"), read("v1.json"));
    assert!(read("native.json").contains(r#""ground_s""#));

    // SPEF refuses, and nothing that was named with it is written.
    let (ok, stderr) = pex(
        "--stackup native.toml --frequency 1e10 --spef no.spef --spice no.spice --json no.json",
    );
    assert!(!ok);
    for part in [
        "is a conductance between",
        "--spice and --json outputs carry this network",
        "without --frequency gives a timing SPEF",
    ] {
        assert!(stderr.contains(part), "{part}: {stderr}");
    }
    for name in ["no.spef", "no.spice", "no.json"] {
        assert!(!dir.join(name).exists(), "{name}");
    }

    // Windowed below the limit, so that it can be compared with the dense.
    let (ok, stderr) = pex("--stackup native.toml --frequency 1e10 --windowed --json w.json");
    assert!(ok, "{stderr}");
    for member in [
        r#""windows""#,
        r#""conductance_asymmetry""#,
        r#""ground_s""#,
    ] {
        assert!(read("w.json").contains(member), "{member}");
    }
    assert!(!read("native.json").contains("conductance_asymmetry"));

    // Electrostatic: warned of, and zero is the same as none.
    let (ok, stderr) = pex("--stackup native.toml --spef none.spef --spice none.spice");
    assert!(ok, "{stderr}");
    assert!(stderr.contains("conductivity_ignored"), "{stderr}");
    let (ok, stderr) =
        pex("--stackup native.toml --frequency 0 --spef zero.spef --spice zero.spice");
    assert!(ok, "{stderr}");
    assert_eq!(read("none.spef"), read("zero.spef"));
    assert_eq!(read("none.spice"), read("zero.spice"));

    for (arguments, part) in [
        ("--frequency -1", "finite and not negative"),
        ("--frequency nan", "finite and not negative"),
        (
            "--frequency 1e10 --windowed --refine 1 --json bad.json",
            "mesh refinement does not measure substrate conductances",
        ),
    ] {
        let (ok, stderr) = pex(&format!(
            "--stackup native.toml {arguments} --spice bad.spice"
        ));
        assert!(!ok && stderr.contains(part), "{arguments}: {stderr}");
        assert!(!dir.join("bad.spice").exists());
        assert!(!dir.join("bad.json").exists());
    }
    // A dielectric loss without conduction: the same outputs and refusals.
    let lossy = read("native.toml").replace("conductivity_s_per_m = 10.0", "loss_tangent = 0.05")
        + "loss_tangent = 0.05\n";
    fs::write(dir.join("loss.toml"), lossy).unwrap();
    let (ok, stderr) = pex("--stackup loss.toml --frequency 1e10 --spice l.spice --json l.json");
    assert!(ok, "{stderr}");
    assert!(!stderr.contains("_ignored"), "{stderr}");
    assert!(read("l.json").contains(r#""ground_s""#));
    let (ok, stderr) = pex("--stackup loss.toml --frequency 1e10 --spef lossy.spef");
    assert!(!ok && stderr.contains("is a conductance"), "{stderr}");
    assert!(!dir.join("lossy.spef").exists());
    let (ok, stderr) = pex("--stackup loss.toml --spef l.spef");
    assert!(ok, "{stderr}");
    assert!(stderr.contains("dielectric_loss_ignored"), "{stderr}");
    assert!(!stderr.contains("conductivity_ignored"), "{stderr}");
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_dielectric_loss_alone_is_extracted_at_a_frequency_and_warned_without_one() {
    let lossless = stackup(0.0, 0.0);
    let mut lossy = lossless.clone();
    for slab in &mut lossy.dielectrics {
        slab.loss_tangent = 0.05;
    }
    let reference = run(&layout(), &lossless, &options(None)).unwrap();
    for frequency_hz in [None, Some(0.0)] {
        let found = run(&layout(), &lossy, &options(frequency_hz)).unwrap();
        let codes: Vec<Code> = found.summary.warnings.iter().map(|w| w.code()).collect();
        assert_eq!(codes, [Code::TooFewPins, Code::DielectricLossIgnored]);
        assert_eq!(branches(&found), branches(&reference));
        assert_eq!(found.spef().unwrap(), reference.spef().unwrap());
    }
    // Conduction and loss together give both warnings.
    let mut both = lossy.clone();
    both.dielectrics[0].conductivity_s_per_m = SIGMA_S_PER_M;
    let found = run(&layout(), &both, &options(None)).unwrap();
    let codes: Vec<Code> = found.summary.warnings.iter().map(|w| w.code()).collect();
    assert_eq!(
        codes,
        [
            Code::TooFewPins,
            Code::ConductivityIgnored,
            Code::DielectricLossIgnored
        ]
    );

    let found = run(&layout(), &lossy, &options(Some(FREQUENCY_HZ))).unwrap();
    assert!(found
        .network
        .elements()
        .iter()
        .any(|e| matches!(e.kind, Kind::Conductance(g) if g > 0.0)));
    assert!(found.spef().is_err());
}

/// The fixture's silicon at 2.5 S/m and a loss tangent of 0.01 under an
/// oxide with a tangent of 0.001, and a corner that changes each and the bias
/// of the wires, to the stack that `at_corner` writes.
const LOSSY_CORNER: &str = r#"
[[corners]]
name = "lossy"
[[corners.conductors]]
layer = "M1"
etch_bias_um = -0.05
[[corners.dielectrics]]
index = 0
conductivity_scale = 4.0
loss_tangent = 0.04
[[corners.dielectrics]]
index = 1
epsilon_r = 4.2
loss_tangent_scale = 2.0
"#;

/// The dielectrics and the wires' bias, nominal or written at the corner.
fn lossy_stackup(at_corner: bool) -> String {
    let (bias, sigma, silicon, epsilon_r, oxide) = if at_corner {
        (-0.05, 10.0, 0.04, 4.2, 0.002)
    } else {
        (0.0, 2.5, 0.01, 3.9, 0.001)
    };
    PROCESS_TOML.replace("etch_bias_um = 0.0", &format!("etch_bias_um = {bias:?}"))
        + &format!(
            "[[dielectrics]]\nz_bottom_um = -4.0\nthickness_um = 4.0\nepsilon_r = 11.9\n\
             conductivity_s_per_m = {sigma:?}\nloss_tangent = {silicon:?}\n\
             [[dielectrics]]\nz_bottom_um = 0.0\nthickness_um = 3.0\n\
             epsilon_r = {epsilon_r:?}\nloss_tangent = {oxide:?}\n"
        )
}

#[test]
fn a_lossy_corner_is_the_narrowband_network_of_the_stackup_written_at_it() {
    let nominal = Stackup::from_toml(&lossy_stackup(false)).unwrap();
    let by_hand = Stackup::from_toml(&lossy_stackup(true)).unwrap();
    let corners = Corners::from_toml(LOSSY_CORNER).unwrap();
    let corner = corners.get("lossy").unwrap().apply(&nominal).unwrap();
    let extract = |stack| run(&layout(), stack, &options(Some(FREQUENCY_HZ))).unwrap();
    let (found, written, before) = (extract(&corner), extract(&by_hand), extract(&nominal));
    assert_eq!(branches(&found), branches(&written));
    assert_physical(&found.network);
    for ((net, same), nominal) in found
        .summary
        .nets
        .iter()
        .zip(&written.summary.nets)
        .zip(&before.summary.nets)
    {
        assert_eq!(net.resistance_ohm, same.resistance_ohm);
        assert_eq!(net.ground_capacitance_f, same.ground_capacitance_f);
        assert_eq!(net.coupling_capacitance_f, same.coupling_capacitance_f);
        assert_eq!(net.substrate_conductance, same.substrate_conductance);
        // Each is there and is that of the corner, not of the stackup.
        let g = |net: &pex::pipeline::NetSummary| {
            let totals = net.substrate_conductance.as_ref().unwrap();
            totals.ground_s + totals.coupling_s.values().sum::<f64>()
        };
        assert!(g(net) > 2.0 * g(nominal) && g(nominal) > 0.0);
        assert!(net.resistance_ohm[0].ohm > 1.05 * nominal.resistance_ohm[0].ohm);
        let change = net.ground_capacitance_f / nominal.ground_capacitance_f - 1.0;
        assert!(change.abs() > 1e-3, "{change}");
    }

    let dir = std::env::temp_dir().join(format!("pex-lossy-corner-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("layout.json"), LAYOUT_JSON).unwrap();
    fs::write(dir.join("nominal.toml"), lossy_stackup(false)).unwrap();
    fs::write(dir.join("by-hand.toml"), lossy_stackup(true)).unwrap();
    fs::write(dir.join("corners.toml"), LOSSY_CORNER).unwrap();
    let pex = |arguments: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_pex"))
            .current_dir(&dir)
            .args("--layout layout.json --stratified --max-edge 1 --max-cell 1000".split(' '))
            .args("--frequency 1e10".split(' '))
            .args(arguments.split(' '))
            .output()
            .unwrap();
        (
            output.status.success(),
            String::from_utf8(output.stderr).unwrap(),
        )
    };
    let read = |name: &str| fs::read_to_string(dir.join(name)).unwrap();
    let at_corner = "--stackup nominal.toml --corners corners.toml --corner lossy";
    let (ok, stderr) = pex(&format!("{at_corner} --spice c.spice --json c.json"));
    assert!(ok, "{stderr}");
    let (ok, stderr) = pex("--stackup by-hand.toml --spice w.spice --json w.json");
    assert!(ok, "{stderr}");
    assert_eq!(read("c.spice"), read("w.spice"));
    let json = read("c.json");
    assert!(json.contains("  \"corner\": \"lossy\",\n"));
    assert!(json.contains(r#""ground_s""#));
    assert_eq!(
        json.replace("  \"corner\": \"lossy\",\n", ""),
        read("w.json")
    );
    let (ok, stderr) = pex(&format!("{at_corner} --spef c.spef"));
    assert!(!ok && stderr.contains("is a conductance"), "{stderr}");
    assert!(!dir.join("c.spef").exists());
    fs::remove_dir_all(&dir).unwrap();
}
