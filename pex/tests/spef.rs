//! Acceptance tests for `pex::spef`, the IEEE 1481 SPEF writer.
//!
//! Conductances are in siemens, capacitances in farads, resistances in
//! ohms, and the values of a file in femtofarads and ohms. Every file is
//! read back by this file's own reader, which follows the documentation
//! of the module: it resolves each node of a record by the documented
//! rule and rebuilds the elements, and the round trip compares them with
//! the network within `1e-12` relative, none lost and none doubled, and
//! the total of each `*D_NET` with the sum of its records.
//!
//! With `openroad` on `PATH`, OpenSTA reads the file of a small design
//! through `read_spef` as an external program. The LEF and the Liberty of
//! the design are those of the `openroad` module, and the Verilog is
//! written here from scratch. No line of the
//! output may be a warning or an error, and the wire capacitance that
//! `report_net` prints for each net must match the total of its block
//! within `1e-6` relative: the reader's figure differs from the written
//! one at the seventh digit (8.499999 for an exact 8.5), so the tolerance
//! of the round trip does not suit it.
//! The capture of the run at the committed version is
//! `fixtures/opensta-spef.txt`: it is checked everywhere, and where the
//! program is present the live run is checked against the network and,
//! when the program is of the committed version, byte for byte against
//! the capture. With `--nocapture`, the test prints the version, whether
//! that comparison ran, and each net's wire capacitance beside the total
//! of its block. The test skips where `openroad` is not on `PATH`, unless
//! `PEX_REQUIRE_OPENROAD` is set, as in CI, which installs the pinned
//! build of the committed version.
//! The design has no capacitance between two nodes of one net:
//! the reference reader counts such a capacitance at both of its ends,
//! where the total of the block counts it once.
//!
//! To refresh the committed capture with the `openroad` on `PATH`, set
//! `PEX_SPEF_CAPTURE` to a file path and run the OpenSTA test with
//! `--nocapture`.

use std::collections::BTreeMap;
use std::mem::discriminant;

#[path = "common/openroad.rs"]
mod openroad;

use openroad::{liberty, openroad_output, openroad_version, LEF};
use pex::reduce::{Element, Kind, Network, Node};
use pex::spef::{write, Connection, Design, Direction, Error, Net, Pin};

const FF: f64 = 1e-15;

/// A conductance of `siemens` between the nodes `a` and `b`.
fn g(a: &str, b: &str, siemens: f64) -> Element {
    Element::conductance(a, Some(b), siemens)
}

/// A capacitance of `farads` between the nodes `a` and `b`.
fn c(a: &str, b: &str, farads: f64) -> Element {
    Element::capacitance(a, Some(b), farads)
}

/// A capacitance of `farads` from the node `a` to ground.
fn cg(a: &str, farads: f64) -> Element {
    Element::capacitance(a, None, farads)
}

fn port(name: &str, direction: Direction, node: &str) -> Connection {
    Connection {
        pin: Pin::Port(name.to_string()),
        direction,
        node: node.to_string(),
    }
}

fn instance(path: &[&str], pin: &str, direction: Direction, node: &str) -> Connection {
    Connection {
        pin: Pin::Instance {
            path: path.iter().map(|level| (*level).to_string()).collect(),
            pin: pin.to_string(),
        },
        direction,
        node: node.to_string(),
    }
}

fn net(name: &str, nodes: &[&str], connections: Vec<Connection>) -> Net {
    Net {
        name: name.to_string(),
        nodes: nodes.iter().map(|node| (*node).to_string()).collect(),
        connections,
    }
}

fn design(name: &str, nets: Vec<Net>) -> Design {
    Design {
        name: name.to_string(),
        comments: Vec::new(),
        nets,
    }
}

fn network(nodes: &[Node], elements: Vec<Element>) -> Network {
    Network::new(nodes.to_vec(), elements).unwrap()
}

/// Two nets joined by a coupling capacitance: `n1` from an instance pin
/// through an internal node to another instance pin, and `n2` from an
/// instance pin to a port.
fn coupled() -> (Network, Design) {
    let network = network(
        &[
            Node::new("u1z"),
            Node::new("m1"),
            Node::new("u2a"),
            Node::new("u2z"),
            Node::new("out"),
        ],
        vec![
            g("u1z", "m1", 3.0),
            g("m1", "u2a", 1e-4),
            cg("m1", 3e-15),
            cg("u2a", 1.2345678901234567e-15),
            c("u1z", "u2z", 0.5e-15),
            g("u2z", "out", 1e-3),
            cg("out", 7.5e-15),
        ],
    );
    let design = design(
        "top",
        vec![
            net(
                "n1",
                &["u1z", "m1", "u2a"],
                vec![
                    instance(&["U1"], "Z", Direction::Output, "u1z"),
                    instance(&["U2"], "A", Direction::Input, "u2a"),
                ],
            ),
            net(
                "n2",
                &["u2z", "out"],
                vec![
                    instance(&["U2"], "Z", Direction::Output, "u2z"),
                    port("out", Direction::Output, "out"),
                ],
            ),
        ],
    );
    (network, design)
}

/// The Verilog of the OpenSTA design: an input port through five
/// buffers to an output port, on the wires `n1`, `n2` and the bus bits
/// `w[0]` and `w[1]`.
const VERILOG: &str = "module top (in, out);\n\
  input in;\n\
  output out;\n\
  wire n1;\n\
  wire n2;\n\
  wire [1:0] w;\n\
  BUF U1 (.A(in), .Z(n1));\n\
  BUF U2 (.A(n1), .Z(n2));\n\
  BUF U3 (.A(n2), .Z(w[0]));\n\
  BUF U4 (.A(w[0]), .Z(w[1]));\n\
  BUF U5 (.A(w[1]), .Z(out));\n\
endmodule\n";

/// The network and the design of the OpenSTA test: the six nets of the
/// Verilog, an internal node, two coupling capacitances, and values that
/// print in every notation the writer uses.
fn sta() -> (Network, Design) {
    let network = network(
        &[
            Node::new("in"),
            Node::new("u1a"),
            Node::new("u1z"),
            Node::new("m1"),
            Node::new("u2a"),
            Node::new("u2z"),
            Node::new("u3a"),
            Node::new("u3z"),
            Node::new("u4a"),
            Node::new("u4z"),
            Node::new("u5a"),
            Node::new("u5z"),
            Node::new("out"),
        ],
        vec![
            g("in", "u1a", 1e-2),
            cg("in", 2.5e-12),
            cg("u1a", 0.6e-15),
            g("u1z", "m1", 3.0),
            g("m1", "u2a", 1e-4),
            cg("m1", 3e-15),
            cg("u2a", 1.2345678901234567e-15),
            cg("u1z", 4e-24),
            c("u1z", "u2z", 0.5e-15),
            g("u2z", "u3a", 1e-3),
            cg("u2z", 12e-15),
            cg("u3a", 7.5e-15),
            g("u3z", "u4a", 2.5e-3),
            cg("u3z", 3.5e-15),
            cg("u4a", 0.125e-15),
            g("u4z", "u5a", 4e-3),
            cg("u4z", 6.75e-15),
            c("u4z", "u5z", 0.25e-15),
            g("u5z", "out", 2e-3),
            cg("u5z", 0.75e-15),
            cg("out", 1e-15),
        ],
    );
    let design = design(
        "top",
        vec![
            net(
                "in",
                &[],
                vec![
                    port("in", Direction::Input, "in"),
                    instance(&["U1"], "A", Direction::Input, "u1a"),
                ],
            ),
            net(
                "n1",
                &["m1"],
                vec![
                    instance(&["U1"], "Z", Direction::Output, "u1z"),
                    instance(&["U2"], "A", Direction::Input, "u2a"),
                ],
            ),
            net(
                "n2",
                &[],
                vec![
                    instance(&["U2"], "Z", Direction::Output, "u2z"),
                    instance(&["U3"], "A", Direction::Input, "u3a"),
                ],
            ),
            net(
                "w[0]",
                &[],
                vec![
                    instance(&["U3"], "Z", Direction::Output, "u3z"),
                    instance(&["U4"], "A", Direction::Input, "u4a"),
                ],
            ),
            net(
                "w[1]",
                &[],
                vec![
                    instance(&["U4"], "Z", Direction::Output, "u4z"),
                    instance(&["U5"], "A", Direction::Input, "u5a"),
                ],
            ),
            net(
                "out",
                &[],
                vec![
                    instance(&["U5"], "Z", Direction::Output, "u5z"),
                    port("out", Direction::Output, "out"),
                ],
            ),
        ],
    );
    (network, design)
}

/// The Tcl script of the OpenSTA test: link the design, read the SPEF
/// file, and report each net.
const TCL: &str = "read_lef tech.lef\n\
read_liberty buf.lib\n\
read_verilog top.v\n\
link_design top\n\
read_spef top.spef\n\
report_net -digits 6 in\n\
report_net -digits 6 n1\n\
report_net -digits 6 n2\n\
report_net -digits 6 {w[0]}\n\
report_net -digits 6 {w[1]}\n\
report_net -digits 6 out\n";

// The reader.

/// A `*D_NET` block as the reader sees it, its node names as written.
struct Block {
    name: String,
    total: f64,
    /// Whether a connection is a port, its written name, its direction.
    connections: Vec<(bool, String, String)>,
    /// The written node, the written second node, the value in FF.
    caps: Vec<(String, Option<String>, f64)>,
    /// The two written nodes and the value in ohms.
    res: Vec<(String, String, f64)>,
}

/// A file as the reader sees it: the lines before the first block, and
/// the blocks.
struct File {
    header: Vec<String>,
    blocks: Vec<Block>,
}

/// `name` as the module writes it: the divider, the delimiter and the
/// escape character preceded by a backslash.
fn escape(name: &str) -> String {
    let mut out = String::new();
    for c in name.chars() {
        if matches!(c, '/' | ':' | '\\') {
            out.push('\\');
        }
        out.push(c);
    }
    out
}

/// The name the file gives a pin.
fn written(pin: &Pin) -> String {
    match pin {
        Pin::Port(name) => escape(name),
        Pin::Instance { path, pin } => format!(
            "{}:{}",
            path.iter()
                .map(|level| escape(level))
                .collect::<Vec<_>>()
                .join("/"),
            escape(pin)
        ),
    }
}

/// `name` with its backslashes removed.
fn unescape(name: &str) -> String {
    let mut out = String::new();
    let mut escaped = false;
    for c in name.chars() {
        if escaped || c != '\\' {
            out.push(c);
        }
        escaped = c == '\\' && !escaped;
    }
    out
}

fn number(token: &str) -> Result<f64, String> {
    token
        .parse::<f64>()
        .map_err(|error| format!("{token:?} is no number: {error}"))
}

fn read(text: &str) -> Result<File, String> {
    let mut file = File {
        header: Vec::new(),
        blocks: Vec::new(),
    };
    let mut section = "";
    for (n, line) in text.lines().enumerate() {
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.is_empty() {
            continue;
        }
        let unexpected = || format!("line {}: unexpected {line:?}", n + 1);
        match t[0] {
            "*D_NET" => {
                if t.len() != 3 {
                    return Err(unexpected());
                }
                let name = unescape(t[1]);
                file.blocks.push(Block {
                    name,
                    total: number(t[2])?,
                    connections: Vec::new(),
                    caps: Vec::new(),
                    res: Vec::new(),
                });
                section = "";
            }
            "*CONN" | "*CAP" | "*RES" => {
                if file.blocks.is_empty() || t.len() != 1 {
                    return Err(unexpected());
                }
                section = t[0];
            }
            "*END" => {
                if file.blocks.is_empty() || t.len() != 1 {
                    return Err(unexpected());
                }
                section = "";
            }
            "*P" | "*I" => {
                let Some(block) = file.blocks.last_mut() else {
                    return Err(unexpected());
                };
                if section != "*CONN" || t.len() != 3 {
                    return Err(unexpected());
                }
                block
                    .connections
                    .push((t[0] == "*P", t[1].to_string(), t[2].to_string()));
            }
            _ if file.blocks.is_empty() => file.header.push(line.to_string()),
            _ => {
                let Some(block) = file.blocks.last_mut() else {
                    return Err(unexpected());
                };
                let index = match t[0].parse::<usize>() {
                    Ok(index) if index >= 1 => index,
                    _ => return Err(unexpected()),
                };
                match (section, t.len()) {
                    ("*CAP", 3) if index == block.caps.len() + 1 => {
                        let value = number(t[2])?;
                        block.caps.push((t[1].to_string(), None, value));
                    }
                    ("*CAP", 4) if index == block.caps.len() + 1 => {
                        let value = number(t[3])?;
                        block
                            .caps
                            .push((t[1].to_string(), Some(t[2].to_string()), value));
                    }
                    ("*RES", 4) if index == block.res.len() + 1 => {
                        let value = number(t[3])?;
                        block.res.push((t[1].to_string(), t[2].to_string(), value));
                    }
                    _ => return Err(unexpected()),
                }
            }
        }
    }
    Ok(file)
}

/// The network node that the internal node `written` of `net` numbers.
fn internal(written: &str, net: &Net) -> Option<String> {
    let number = written.strip_prefix(&format!("{}:", escape(&net.name)))?;
    if number.is_empty() || !number.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let k: usize = number.parse().ok()?;
    net.nodes
        .iter()
        .filter(|node| !net.connections.iter().any(|c| c.node == **node))
        .nth(k.checked_sub(1)?)
        .cloned()
}

/// The net and the network node that a record names.
fn locate(written: &str, design: &Design) -> Result<(usize, String), String> {
    let mut found: Vec<(usize, String)> = Vec::new();
    for (net, description) in design.nets.iter().enumerate() {
        found.extend(
            description
                .connections
                .iter()
                .filter(|c| self::written(&c.pin) == written)
                .map(|c| (net, c.node.clone())),
        );
        found.extend(internal(written, description).map(|node| (net, node)));
    }
    match found.as_slice() {
        [one] => Ok(one.clone()),
        [] => Err(format!("no node of the design is written {written:?}")),
        _ => Err(format!("{written:?} names nodes of more than one net")),
    }
}

/// What the reader rebuilds from a file: the elements, in siemens and
/// farads, and the total of each block in femtofarads.
struct Rebuilt {
    elements: Vec<Element>,
    totals: Vec<f64>,
}

/// Rebuilds the elements of `design` from the file `text`.
fn rebuild(text: &str, design: &Design) -> Result<Rebuilt, String> {
    let file = read(text)?;
    if file.blocks.len() != design.nets.len() {
        return Err(format!(
            "{} blocks for {} nets",
            file.blocks.len(),
            design.nets.len()
        ));
    }
    let mut elements = Vec::new();
    let mut totals = Vec::new();
    // The coupling capacitances by their two nodes: the value, and
    // whether the block of the other net lists it too.
    let mut couplings: BTreeMap<(String, String), (f64, bool)> = BTreeMap::new();
    for (net, (block, description)) in file.blocks.iter().zip(&design.nets).enumerate() {
        if block.name != description.name {
            return Err(format!(
                "block {} is net {:?}, not {:?}",
                net, block.name, description.name
            ));
        }
        if block.connections.len() != description.connections.len() {
            return Err(format!(
                "{} connections written for net {net} for {}",
                block.connections.len(),
                description.connections.len()
            ));
        }
        for ((is_port, name, direction), connection) in
            block.connections.iter().zip(&description.connections)
        {
            let port = matches!(connection.pin, Pin::Port(_));
            let expected = match connection.direction {
                Direction::Input => "I",
                Direction::Output => "O",
                Direction::InOut => "B",
            };
            if *is_port != port || *name != written(&connection.pin) || direction != expected {
                return Err(format!(
                    "net {net}: connection {name} {direction} is not {:?} {expected}",
                    connection.pin
                ));
            }
        }
        let in_net = |written: &str| {
            locate(written, design).and_then(|(other, node)| {
                if other == net {
                    Ok(node)
                } else {
                    Err(format!(
                        "net {net}: a record names {written:?}, a node of net {other}"
                    ))
                }
            })
        };
        let mut total = 0.0;
        for (a, b, value) in &block.caps {
            let a = in_net(a)?;
            total += value;
            match b {
                None => elements.push(Element::capacitance(&a, None, value * FF)),
                Some(b) => {
                    let (other, b) = locate(b, design)?;
                    if other == net {
                        elements.push(Element::capacitance(&a, Some(&b), value * FF));
                        continue;
                    }
                    let key = if a < b {
                        (a.clone(), b.clone())
                    } else {
                        (b.clone(), a)
                    };
                    match couplings.get_mut(&key) {
                        None => {
                            couplings.insert(key, (*value, false));
                        }
                        Some((seen, twice)) => {
                            if *seen != *value || *twice {
                                return Err(format!(
                                    "the coupling capacitance between {} and {} is listed with \
                                     {seen} and with {value}",
                                    key.0, key.1
                                ));
                            }
                            *twice = true;
                        }
                    }
                }
            }
        }
        for (a, b, value) in &block.res {
            let (a, b) = (in_net(a)?, in_net(b)?);
            elements.push(Element::conductance(&a, Some(&b), 1.0 / value));
        }
        totals.push(total);
    }
    for ((a, b), (value, twice)) in couplings {
        if !twice {
            return Err(format!(
                "the coupling capacitance {value} between {a} and {b} is in one block only"
            ));
        }
        elements.push(Element::capacitance(&a, Some(&b), value * FF));
    }
    Ok(Rebuilt { elements, totals })
}

/// The net of every node of `design`, by the rule of the module: a node
/// listed by a net or named by a connection of it.
fn nets_of(design: &Design) -> BTreeMap<&str, usize> {
    let mut nets = BTreeMap::new();
    for (net, description) in design.nets.iter().enumerate() {
        for node in &description.nodes {
            nets.insert(node.as_str(), net);
        }
        for connection in &description.connections {
            nets.insert(connection.node.as_str(), net);
        }
    }
    nets
}

/// The total of each net by the rule of the module: the sum of its
/// capacitances in femtofarads, a coupling capacitance at its full value
/// in each of its nets.
fn totals(network: &Network, design: &Design) -> Vec<f64> {
    let nets = nets_of(design);
    let mut totals = vec![0.0; design.nets.len()];
    for element in network.elements() {
        let Kind::Capacitance(farads) = element.kind else {
            continue;
        };
        let a = nets[element.a.as_str()];
        totals[a] += farads / FF;
        if let Some(b) = &element.b {
            let b = nets[b.as_str()];
            if b != a {
                totals[b] += farads / FF;
            }
        }
    }
    totals
}

fn close(actual: f64, expected: f64) -> bool {
    (actual - expected).abs() <= 1e-12 * expected.abs()
}

/// The round trip: reads `text` back and compares it with `network` and
/// `design`, or says what differs.
fn round_trip(network: &Network, design: &Design, text: &str) -> Result<(), String> {
    let rebuilt = rebuild(text, design)?;
    let network = network.clone();
    let read_back = Network::new(network.nodes().to_vec(), rebuilt.elements)
        .map_err(|error| format!("the file is no network: {error}"))?;
    let (expected, actual) = (network.elements(), read_back.elements());
    if expected.len() != actual.len() {
        return Err(format!(
            "the file holds {} elements for {}",
            actual.len(),
            expected.len()
        ));
    }
    for (expected, actual) in expected.iter().zip(&actual) {
        if expected.a != actual.a
            || expected.b != actual.b
            || discriminant(&expected.kind) != discriminant(&actual.kind)
            || !close(actual.kind.value(), expected.kind.value())
        {
            return Err(format!("the file holds {actual:?} for {expected:?}"));
        }
    }
    for (net, (expected, actual)) in totals(&network, design)
        .iter()
        .zip(&rebuilt.totals)
        .enumerate()
    {
        if !close(*actual, *expected) {
            return Err(format!(
                "net {net}: the file totals {actual} for {expected}"
            ));
        }
    }
    Ok(())
}

/// The error of writing `design` for `network`.
fn fault(network: &Network, design: &Design) -> Error {
    write(network, design).expect_err("the design is written")
}

// The tests.

#[test]
fn a_small_design_is_written_as_documented() {
    let (network, design) = coupled();
    assert_eq!(
        write(&network, &design).unwrap(),
        format!(
            "*SPEF \"IEEE 1481-1999\"\n\
             *DESIGN \"top\"\n\
             *DATE \"1970-01-01T00:00:00Z\"\n\
             *VENDOR \"pex\"\n\
             *PROGRAM \"pex\"\n\
             *VERSION \"{}\"\n\
             *DESIGN_FLOW \"FULL_CONNECTIVITY\" \"NAME_SCOPE LOCAL\"\n\
             *DIVIDER /\n\
             *DELIMITER :\n\
             *BUS_DELIMITER [ ]\n\
             *T_UNIT 1 NS\n\
             *C_UNIT 1 FF\n\
             *R_UNIT 1 OHM\n\
             *L_UNIT 1 HENRY\n\
             \n\
             *D_NET n1 4.734567890123457\n\
             *CONN\n\
             *I U1:Z O\n\
             *I U2:A I\n\
             *CAP\n\
             1 U2:A 1.2345678901234567\n\
             2 n1:1 3\n\
             3 U1:Z U2:Z 0.5\n\
             *RES\n\
             1 U1:Z n1:1 0.3333333333333333\n\
             2 U2:A n1:1 10000\n\
             *END\n\
             \n\
             *D_NET n2 8\n\
             *CONN\n\
             *I U2:Z O\n\
             *P out O\n\
             *CAP\n\
             1 out 7.5\n\
             2 U2:Z U1:Z 0.5\n\
             *RES\n\
             1 U2:Z out 1000\n\
             *END\n",
            env!("CARGO_PKG_VERSION")
        )
    );
}

#[test]
fn comments_follow_the_header_and_must_be_lines() {
    let (network, mut design) = coupled();
    let plain = write(&network, &design).unwrap();
    design.comments = vec!["resistances at 125 C (reference 25 C)".to_string()];
    let text = write(&network, &design).unwrap();
    // One line after the header, before the blank line of the first block;
    // the rest of the file is byte for byte the same.
    let header = "*L_UNIT 1 HENRY\n";
    let (before, after) = plain.split_once(header).unwrap();
    assert_eq!(
        text,
        format!("{before}{header}// resistances at 125 C (reference 25 C)\n{after}")
    );
    round_trip(&network, &design, &text).unwrap();
    assert_eq!(read(&text).unwrap().header.len(), 15);
    // Several, in order, as written.
    design.comments = vec!["one".to_string(), "  two  words ".to_string()];
    assert!(write(&network, &design)
        .unwrap()
        .contains("*L_UNIT 1 HENRY\n// one\n//   two  words \n\n*D_NET n1 "));
    // A comment that is not a line of the graphic ASCII range and spaces
    // is refused, the first such one by its index.
    for (comments, index) in [
        (vec![""], 0),
        (vec!["fine", "two\nlines"], 1),
        (vec!["a tab\t"], 0),
        (vec!["caf\u{e9}"], 0),
        (vec!["carriage\r"], 0),
        (vec!["back\u{8}"], 0),
    ] {
        design.comments = comments.into_iter().map(String::from).collect();
        assert_eq!(
            fault(&network, &design),
            Error::InvalidComment { index },
            "{:?}",
            design.comments
        );
    }
    assert_eq!(
        Error::InvalidComment { index: 1 }.to_string(),
        "comment 1 cannot be written: it must be a line of the graphic ASCII range and spaces, \
         and not empty"
    );
}

#[test]
fn the_round_trip_rebuilds_every_element_and_total() {
    let (network, design) = coupled();
    let text = write(&network, &design).unwrap();
    round_trip(&network, &design, &text).unwrap();
    let file = read(&text).unwrap();
    assert_eq!(file.header.len(), 14);
    assert!(close(file.blocks[0].total, 3.0 + 1.2345678901234567 + 0.5));
    assert!(close(file.blocks[1].total, 7.5 + 0.5));
}

#[test]
fn a_coupling_capacitance_is_in_both_blocks_and_in_each_total() {
    let (network, design) = coupled();
    let text = write(&network, &design).unwrap();
    let lines: Vec<&str> = text.lines().map(str::trim).collect();
    let record = |first: &str, second: &str| {
        lines
            .iter()
            .find(|line| {
                let t: Vec<&str> = line.split_whitespace().collect();
                t.len() == 4 && t[1] == first && t[2] == second
            })
            .unwrap_or_else(|| panic!("no record {first} {second}"))
            .to_string()
    };
    assert_eq!(record("U1:Z", "U2:Z"), "3 U1:Z U2:Z 0.5");
    assert_eq!(record("U2:Z", "U1:Z"), "2 U2:Z U1:Z 0.5");
    let [n1, n2] = totals(&network, &design)[..] else {
        panic!("two nets");
    };
    assert!(close(n1, 3.0 + 1.2345678901234567 + 0.5));
    assert!(close(n2, 7.5 + 0.5));
    // Each `*D_NET` line holds the sum of the `*CAP` records of its
    // block in their order, the coupling capacitance among them, each
    // once.
    let lines: Vec<&str> = text.lines().collect();
    for net in ["n1", "n2"] {
        let start = lines
            .iter()
            .position(|line| line.starts_with(&format!("*D_NET {net} ")))
            .unwrap();
        let cap = start
            + lines[start..]
                .iter()
                .position(|line| *line == "*CAP")
                .unwrap();
        let end = cap
            + 1
            + lines[cap + 1..]
                .iter()
                .position(|line| line.starts_with('*'))
                .unwrap();
        let sum: f64 = lines[cap + 1..end]
            .iter()
            .map(|line| {
                line.split_whitespace()
                    .last()
                    .unwrap()
                    .parse::<f64>()
                    .unwrap()
            })
            .sum();
        assert_eq!(lines[start], format!("*D_NET {net} {sum}"));
    }
}

#[test]
fn doubling_a_coupling_capacitance_fails_the_round_trip() {
    let (network, design) = coupled();
    let text = write(&network, &design).unwrap();
    round_trip(&network, &design, &text).unwrap();
    let doubled = |count: usize| {
        let mut done = 0;
        text.lines()
            .map(|line| {
                let t: Vec<&str> = line.split_whitespace().collect();
                let coupling = t.len() == 4
                    && ((t[1] == "U1:Z" && t[2] == "U2:Z") || (t[1] == "U2:Z" && t[2] == "U1:Z"));
                if coupling && done < count {
                    done += 1;
                    format!(
                        "{} {} {} {}",
                        t[0],
                        t[1],
                        t[2],
                        t[3].parse::<f64>().unwrap() * 2.0
                    )
                } else {
                    line.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n")
            + "\n"
    };
    // Doubled in both blocks: the file holds another element.
    let both = doubled(2);
    assert_ne!(both, text);
    let Err(message) = round_trip(&network, &design, &both) else {
        panic!("a doubled coupling capacitance read back");
    };
    assert!(message.contains("holds"), "{message}");
    // Doubled in one block: the two blocks disagree.
    let once = doubled(1);
    let Err(message) = round_trip(&network, &design, &once) else {
        panic!("a coupling capacitance that differs between its blocks read back");
    };
    assert!(message.contains("listed with 1 and with 0.5"), "{message}");
}

#[test]
fn names_are_escaped_and_nodes_numbered_as_documented() {
    let network = network(
        &[
            Node::new("in"),
            Node::new("u1a"),
            Node::new("x1"),
            Node::new("x2"),
            Node::new("x3"),
            Node::new("y1"),
            Node::new("z1"),
        ],
        vec![
            g("in", "u1a", 1e-2),
            cg("in", 2.5e-12),
            cg("u1a", 0.6e-15),
            g("x1", "x2", 5e-3),
            c("x1", "x2", 0.25e-15),
            cg("x1", 1e-15),
            cg("x3", 0.5e-15),
            cg("y1", 2e-15),
            c("y1", "z1", 0.125e-15),
            cg("z1", 1e-15),
        ],
    );
    let design = design(
        "chip",
        vec![
            // The nodes belong to the net by its connections alone.
            net(
                "in",
                &[],
                vec![
                    port("in", Direction::Input, "in"),
                    instance(&["U1"], "A", Direction::Input, "u1a"),
                ],
            ),
            // A divider in the net name, a capacitance between two nodes
            // of the net, and an internal node.
            net(
                "a/b",
                &["x1", "x2", "x3"],
                vec![
                    instance(&["U1"], "Z", Direction::Output, "x1"),
                    port("a/b", Direction::Input, "x2"),
                ],
            ),
            // A bus bit, a hierarchical instance, two connections on one
            // node.
            net(
                "data[0]",
                &["y1"],
                vec![
                    instance(&["U2", "U3"], "Z", Direction::Output, "y1"),
                    port("data[0]", Direction::InOut, "y1"),
                ],
            ),
            // An escaped character in the net name and a bus bit in a
            // pin name.
            net(
                "n\\b",
                &["z1"],
                vec![instance(&["U4"], "A[0]", Direction::Input, "z1")],
            ),
            net("none", &[], vec![]),
        ],
    );
    let text = write(&network, &design).unwrap();
    round_trip(&network, &design, &text).unwrap();
    for expected in [
        "*DESIGN \"chip\"",
        "*D_NET in 2500.6",
        "*D_NET a\\/b 1.75",
        "*D_NET data[0] 2.125",
        "*D_NET n\\\\b 1.125",
        "*D_NET none 0",
        "*P a\\/b I",
        "*P data[0] B",
        "*I U2/U3:Z O",
        "*I U4:A[0] I",
        "2 U2/U3:Z U4:A[0] 0.125",
        "2 U4:A[0] U2/U3:Z 0.125",
        "2 a\\/b:1 0.5",
        "3 U1:Z a\\/b 0.25",
    ] {
        assert!(
            text.lines().any(|line| line == expected),
            "no line {expected:?} in:\n{text}"
        );
    }
    assert_eq!(
        text.lines()
            .filter(|line| line.starts_with("*D_NET none"))
            .count(),
        1
    );
    let none = text.split("*D_NET none").nth(1).unwrap();
    assert_eq!(none.lines().next(), Some(" 0"));
    assert_eq!(none.lines().nth(1), Some("*END"));
}

#[test]
fn a_reduced_network_is_written() {
    let network = network(
        &[
            Node::kept("a"),
            Node::new("k1"),
            Node::new("k2"),
            Node::kept("b"),
        ],
        vec![
            g("a", "k1", 1e-3),
            g("k1", "k2", 1e-3),
            g("k2", "b", 1e-3),
            cg("k1", 1e-15),
            cg("k2", 1e-15),
            c("a", "b", 1e-15),
        ],
    );
    let reduction = network.reduce(1e-9).unwrap();
    assert_eq!(reduction.report.eliminated.len(), 2);
    let reduced = &reduction.network;
    let nodes: Vec<&str> = reduced
        .nodes()
        .iter()
        .map(|node| node.name.as_str())
        .collect();
    let description = design(
        "top",
        vec![net(
            "ab",
            &nodes,
            vec![
                port("a", Direction::Input, "a"),
                port("b", Direction::Output, "b"),
            ],
        )],
    );
    let text = write(reduced, &description).unwrap();
    round_trip(reduced, &description, &text).unwrap();
    // The nodes the reduction eliminated are no nodes of the network.
    let stale = design(
        "top",
        vec![net(
            "ab",
            &["a", "k1", "b"],
            vec![port("a", Direction::Input, "a")],
        )],
    );
    assert_eq!(
        fault(reduced, &stale),
        Error::UnknownNode {
            net: 0,
            node: "k1".to_string()
        }
    );
}

#[test]
fn two_runs_give_identical_bytes() {
    let (network, design) = sta();
    let first = write(&network, &design).unwrap();
    for _ in 0..3 {
        assert_eq!(write(&network, &design).unwrap(), first);
    }
    assert!(!first.contains('\r'));
}

#[test]
fn a_resistor_between_two_nets_is_refused() {
    let network = network(&[Node::new("a"), Node::new("b")], vec![g("a", "b", 1e-3)]);
    let design = design(
        "top",
        vec![
            net("x", &["a"], vec![port("a", Direction::Input, "a")]),
            net("y", &["b"], vec![port("b", Direction::Output, "b")]),
        ],
    );
    assert_eq!(
        fault(&network, &design),
        Error::ResistorBetweenNets {
            element: 0,
            first: 0,
            a: "a".to_string(),
            second: 1,
            b: "b".to_string(),
        }
    );
}

#[test]
fn a_resistor_to_ground_is_refused() {
    let network = network(
        &[Node::new("a"), Node::new("b")],
        vec![cg("b", 1e-15), Element::conductance("a", None, 1e-3)],
    );
    let design = design(
        "top",
        vec![net(
            "x",
            &["b", "a"],
            vec![port("a", Direction::Input, "a")],
        )],
    );
    assert_eq!(
        fault(&network, &design),
        Error::ResistorToGround {
            element: 0,
            node: "a".to_string()
        }
    );
}

#[test]
fn a_node_in_no_net_is_refused() {
    let network = network(
        &[Node::new("a"), Node::new("b"), Node::new("lost")],
        vec![cg("a", 1e-15)],
    );
    let design = design(
        "top",
        vec![net("x", &["b"], vec![port("a", Direction::Input, "a")])],
    );
    assert_eq!(
        fault(&network, &design),
        Error::NodeInNoNet {
            node: "lost".to_string()
        }
    );
}

#[test]
fn a_node_in_two_nets_is_refused() {
    let network = network(
        &[Node::new("a"), Node::new("b"), Node::new("c")],
        vec![cg("a", 1e-15), c("b", "c", 1e-15)],
    );
    let design = design(
        "top",
        vec![net("x", &["a", "b"], vec![]), net("y", &["c", "b"], vec![])],
    );
    assert_eq!(
        fault(&network, &design),
        Error::NodeInTwoNets {
            node: "b".to_string(),
            first: 0,
            second: 1,
        }
    );
}

#[test]
fn a_connection_on_the_node_of_another_net_is_refused() {
    let network = network(&[Node::new("a"), Node::new("b")], vec![c("a", "b", 1e-15)]);
    let design = design(
        "top",
        vec![
            net("x", &["a"], vec![]),
            net(
                "y",
                &["b"],
                vec![instance(&["U1"], "Z", Direction::Output, "a")],
            ),
        ],
    );
    assert_eq!(
        fault(&network, &design),
        Error::ConnectionOnOtherNet {
            net: 1,
            connection: 0,
            other: 0,
            node: "a".to_string(),
        }
    );
}

#[test]
fn a_node_the_network_does_not_have_is_refused() {
    let network = network(&[Node::new("a")], vec![cg("a", 1e-15)]);
    let listed = design("top", vec![net("x", &["a", "gone"], vec![])]);
    assert_eq!(
        fault(&network, &listed),
        Error::UnknownNode {
            net: 0,
            node: "gone".to_string()
        }
    );
    let connected = design(
        "top",
        vec![net("x", &[], vec![port("p", Direction::Input, "gone")])],
    );
    assert_eq!(
        fault(&network, &connected),
        Error::UnknownNode {
            net: 0,
            node: "gone".to_string()
        }
    );
}

#[test]
fn a_repeated_net_is_refused() {
    let network = network(
        &[Node::new("a"), Node::new("b")],
        vec![cg("a", 1e-15), cg("b", 1e-15)],
    );
    let design = design(
        "top",
        vec![
            net("v", &["a"], vec![]),
            net("w", &[], vec![]),
            net("v", &["b"], vec![]),
        ],
    );
    assert_eq!(
        fault(&network, &design),
        Error::DuplicateNet { index: 2, first: 0 }
    );
}

#[test]
fn a_pin_named_twice_is_refused() {
    let network = network(
        &[Node::new("a"), Node::new("b")],
        vec![cg("a", 1e-15), cg("b", 2e-15), g("a", "b", 1e-3)],
    );
    let refused = |nets, name: &str, first_net, net| {
        assert_eq!(
            fault(&network, &design("top", nets)),
            Error::DuplicatePin {
                name: name.to_string(),
                first_net,
                first_connection: 0,
                net,
                connection: usize::from(first_net == net),
            }
        );
    };
    let a = || port("A", Direction::Input, "a");
    let u = |node| instance(&["u0", "u1"], "Y", Direction::Output, node);
    // One net: on two nodes, which would merge them, and on one node,
    // which would declare the pin twice.
    for second in ["b", "a"] {
        let twice = vec![a(), port("A", Direction::Input, second)];
        refused(vec![net("x", &["a", "b"], twice)], "A", 0, 0);
        refused(
            vec![net("x", &["a", "b"], vec![u("a"), u(second)])],
            r"u0/u1:Y",
            0,
            0,
        );
    }
    // Two nets, which the pin would short.
    let split = |first, second| vec![net("x", &[], vec![first]), net("y", &[], vec![second])];
    let apart = self::network(
        &[Node::new("a"), Node::new("b")],
        vec![cg("a", 1e-15), cg("b", 2e-15)],
    );
    assert_eq!(
        fault(
            &apart,
            &design("top", split(a(), port("A", Direction::Input, "b")))
        ),
        Error::DuplicatePin {
            name: "A".to_string(),
            first_net: 0,
            first_connection: 0,
            net: 1,
            connection: 0,
        }
    );
}

#[test]
fn a_net_without_nodes_is_an_empty_block() {
    let network = network(&[], Vec::new());
    let text = write(&network, &design("top", vec![net("x", &[], Vec::new())])).unwrap();
    assert!(text.ends_with("\n\n*D_NET x 0\n*END\n"), "{text}");
}

#[test]
fn a_name_that_cannot_be_written_is_refused() {
    let network = network(&[Node::new("a")], vec![cg("a", 1e-15)]);
    let plain = || net("x", &["a"], vec![port("p", Direction::Input, "a")]);
    for name in ["", "a b", "a\nb", "é", "*a", "a\"b", "0", "-5", ".5"] {
        assert_eq!(
            fault(&network, &design(name, vec![plain()])),
            Error::InvalidDesignName(name.to_string()),
            "{name:?}"
        );
        assert_eq!(
            fault(&network, &design("top", vec![net(name, &["a"], vec![])])),
            Error::InvalidNetName {
                net: 0,
                name: name.to_string()
            },
            "{name:?}"
        );
        assert_eq!(
            fault(
                &network,
                &design(
                    "top",
                    vec![net("x", &["a"], vec![port(name, Direction::Input, "a")])]
                )
            ),
            Error::InvalidPinName {
                net: 0,
                connection: 0,
                name: name.to_string()
            },
            "{name:?}"
        );
        assert_eq!(
            fault(
                &network,
                &design(
                    "top",
                    vec![net(
                        "x",
                        &["a"],
                        vec![instance(&["U1", name], "Z", Direction::Input, "a")]
                    )]
                )
            ),
            Error::InvalidPinName {
                net: 0,
                connection: 0,
                name: format!("U1/{name}:Z")
            },
            "{name:?}"
        );
        assert_eq!(
            fault(
                &network,
                &design(
                    "top",
                    vec![net(
                        "x",
                        &["a"],
                        vec![instance(&["U1"], name, Direction::Input, "a")]
                    )]
                )
            ),
            Error::InvalidPinName {
                net: 0,
                connection: 0,
                name: format!("U1:{name}")
            },
            "{name:?}"
        );
    }
    assert_eq!(
        fault(
            &network,
            &design(
                "top",
                vec![net(
                    "x",
                    &["a"],
                    vec![instance(&[], "Z", Direction::Input, "a")]
                )]
            )
        ),
        Error::InvalidPinName {
            net: 0,
            connection: 0,
            name: ":Z".to_string()
        }
    );
    // A name that reads as a number only when a digit follows the sign.
    let fine = design(
        "top",
        vec![net("-x", &["a"], vec![port("+y", Direction::Input, "a")])],
    );
    round_trip(&network, &fine, &write(&network, &fine).unwrap()).unwrap();
}

#[test]
fn a_scaled_value_that_is_not_finite_is_refused() {
    let nodes = [Node::new("a"), Node::new("b")];
    let one = |element| network(&nodes, vec![element]);
    let design = design(
        "top",
        vec![net(
            "x",
            &["a", "b"],
            vec![port("a", Direction::Input, "a")],
        )],
    );
    assert_eq!(
        fault(&one(cg("a", 1e300)), &design),
        Error::NonFinite {
            field: "capacitance_ff",
            index: 0,
            value: f64::INFINITY
        }
    );
    assert_eq!(
        fault(&one(g("a", "b", f64::from_bits(1))), &design),
        Error::NonFinite {
            field: "resistance_ohm",
            index: 0,
            value: f64::INFINITY
        }
    );
    // Each value is finite in femtofarads; their total is not.
    let sum = network(&nodes, vec![cg("a", 1.1e293), cg("b", 1.1e293)]);
    assert_eq!(
        fault(&sum, &design),
        Error::NonFinite {
            field: "net_total_capacitance_ff",
            index: 0,
            value: f64::INFINITY
        }
    );
    // The element named is the one at fault.
    let third = network(
        &nodes,
        vec![cg("a", 1e-15), g("a", "b", 1e-3), cg("b", 1e300)],
    );
    assert_eq!(
        fault(&third, &design),
        Error::NonFinite {
            field: "capacitance_ff",
            index: 2,
            value: f64::INFINITY
        }
    );
}

#[test]
fn the_first_fault_in_the_documented_order_is_named() {
    let network = network(
        &[Node::new("a"), Node::new("b")],
        vec![Element::conductance("a", None, 1e-3)],
    );
    let both = design(
        "bad name",
        vec![net("x", &["a", "b"], vec![]), net("y", &["b"], vec![])],
    );
    assert_eq!(
        fault(&network, &both),
        Error::InvalidDesignName("bad name".to_string())
    );
    let both = design(
        "top",
        vec![net("x", &["a", "b"], vec![]), net("y", &["b"], vec![])],
    );
    assert_eq!(
        fault(&network, &both),
        Error::NodeInTwoNets {
            node: "b".to_string(),
            first: 0,
            second: 1,
        }
    );
    let lost = design("top", vec![net("x", &["a"], vec![])]);
    assert_eq!(
        fault(&network, &lost),
        Error::NodeInNoNet {
            node: "b".to_string()
        }
    );
    assert_eq!(
        fault(
            &network,
            &design("top", vec![net("x", &["a", "b"], vec![])])
        ),
        Error::ResistorToGround {
            element: 0,
            node: "a".to_string()
        }
    );
}

/// Checks the output of an OpenSTA run: no warning or error, a version on
/// the first line, and the wire capacitance of every net within `1e-6`
/// relative of the total of its block. Prints each net's wire capacitance
/// beside that total.
fn check_capture(capture: &str, network: &Network, design: &Design) {
    let mut lines = capture.lines();
    let version = lines.next().expect("a version on the first line");
    assert!(!version.is_empty() && !version.contains(' '), "no version");
    assert_eq!(
        capture
            .lines()
            .filter(|line| line.contains("Wire capacitance"))
            .count(),
        design.nets.len(),
        "{capture}"
    );
    for line in lines {
        assert!(
            !(line.contains("[WARNING") || line.contains("[ERROR")),
            "OpenSTA reported:\n{capture}"
        );
    }
    let lines: Vec<&str> = capture.lines().collect();
    for (net, (expected, description)) in
        totals(network, design).iter().zip(&design.nets).enumerate()
    {
        let start = lines
            .iter()
            .position(|line| *line == format!("Net {}", description.name))
            .unwrap_or_else(|| panic!("no report for net {} in:\n{capture}", description.name));
        let wire = lines[start + 1..]
            .iter()
            .find_map(|line| line.trim().strip_prefix("Wire capacitance: "))
            .unwrap_or_else(|| {
                panic!(
                    "no wire capacitance for {} in:\n{capture}",
                    description.name
                )
            });
        let actual: f64 = wire.parse().unwrap();
        eprintln!(
            "net {}: wire capacitance {actual} fF, the total of its block {expected} fF",
            description.name
        );
        assert!(
            (actual - expected).abs() <= 1e-6 * expected,
            "net {net}: OpenSTA reads {actual} for {expected}"
        );
    }
}

#[test]
fn the_committed_opensta_capture_is_clean() {
    let (network, design) = sta();
    check_capture(include_str!("fixtures/opensta-spef.txt"), &network, &design);
}

/// A run that exits with zero is refused by the check of its report when
/// it reported nothing, reported a net under another name, warned, or
/// read another capacitance: the committed capture damaged in each way.
#[test]
fn a_capture_without_a_report_a_warning_or_another_capacitance_is_refused() {
    let (network, design) = sta();
    let committed = include_str!("fixtures/opensta-spef.txt");
    let version = committed.lines().next().unwrap();
    let damaged = [
        format!("{version}\n"),
        committed.replace("Net n2\n", "Net nX\n"),
        format!("{committed}[WARNING SPEF-0001] a damaged file\n"),
        committed.replace("Wire capacitance: 4.734568", "Wire capacitance: 4.834568"),
    ];
    for capture in &damaged {
        assert!(
            std::panic::catch_unwind(|| check_capture(capture, &network, &design)).is_err(),
            "{capture}"
        );
    }
    check_capture(committed, &network, &design);
}

#[test]
fn opensta_reads_the_file_without_a_warning() {
    let Some(version) = openroad_version() else {
        eprintln!("skipped: openroad is not on PATH");
        return;
    };
    let (network, design) = sta();
    let spef = write(&network, &design).unwrap();
    round_trip(&network, &design, &spef).unwrap();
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
    check_capture(&capture, &network, &design);
    if let Some(path) = std::env::var_os("PEX_SPEF_CAPTURE") {
        std::fs::write(path, &capture).unwrap();
    }
    let committed = include_str!("fixtures/opensta-spef.txt");
    let committed_version = committed.lines().next().unwrap();
    if version == committed_version {
        eprintln!("openroad {version} is the committed version: the live capture is compared with the committed one byte for byte");
        assert_eq!(capture, committed);
    } else {
        eprintln!("openroad {version} is not the committed {committed_version}: the live capture is not compared");
    }
}
