//! An IEEE 1481 SPEF writer for a reduced RC [`Network`]: [`write`] returns
//! the text of a SPEF file with one `*D_NET` block per net of a
//! [`Design`].
//!
//! # Design
//!
//! The network holds nodes and elements and says nothing about nets:
//! which nodes form a net, and which ports and instance pins sit on
//! them, is the caller's to say. A [`Design`] names the design and holds
//! a [`Net`] for each net: its name, the network nodes that belong to it,
//! and its [`Connection`]s, each a [`Pin`] with its [`Direction`] on one
//! of those nodes. A node that a connection is on belongs to that
//! connection's net, listed or not, and to no other net. The nodes of the
//! network are shared out among the nets without rest: every node is in
//! exactly one net, and every element lies within one net or joins two
//! of them by a capacitance.
//!
//! # File
//!
//! The syntax is that of the Standard Parasitic Exchange Format of IEEE
//! Std 1481-1999, *IEEE Standard for Integrated Circuit (IC) Delay and
//! Power Calculation System*. The header is written in full, in the order
//! of the standard, then a comment line per entry of
//! [`Design::comments`], and the nets follow, one block per net in the
//! order of the design, a blank line before each:
//!
//! ```text
//! *SPEF "IEEE 1481-1999"
//! *DESIGN "<design name>"
//! *DATE "1970-01-01T00:00:00Z"
//! *VENDOR "pex"
//! *PROGRAM "pex"
//! *VERSION "<version of pex>"
//! *DESIGN_FLOW "FULL_CONNECTIVITY" "NAME_SCOPE LOCAL"
//! *DIVIDER /
//! *DELIMITER :
//! *BUS_DELIMITER [ ]
//! *T_UNIT 1 NS
//! *C_UNIT 1 FF
//! *R_UNIT 1 OHM
//! *L_UNIT 1 HENRY
//! //<comment>
//!
//! *D_NET <net name> <total capacitance>
//! *CONN
//! *P <port name> <direction>
//! *I <instance path>:<pin name> <direction>
//! *CAP
//! <index> <node> <capacitance>
//! <index> <node> <node> <capacitance>
//! *RES
//! <index> <node> <node> <resistance>
//! *END
//! ```
//!
//! The writer never reads the clock, so that equal input gives equal
//! bytes: the date field holds a constant, the epoch of 1970-01-01 in
//! ISO 8601, and nothing else. The vendor and the program are pex, and
//! the version is that of the crate. A comment is a line of the graphic
//! ASCII range and spaces, so that it stays one line; the format has no
//! record for what a comment says, and the pipeline writes the
//! temperature of the resistances in one. OpenSTA, the reference reader,
//! takes the header only in full: it fails on a file without the vendor,
//! program, version or design flow line. It reads the units in the
//! `*T_UNIT` form and the directions as `I`, `O` and `B`; a `*UNITS`
//! line is a syntax error to it, and `IN`, `OUT` and `INOUT` draw a
//! warning. The time and inductance units are declared and never used.
//!
//! A net without a connection has no `*CONN` section, and a net without
//! nodes or connections is a `*D_NET` line with a total of zero and its
//! `*END`.
//!
//! # Units
//!
//! The file offers no farad and no siemens, so every value is scaled
//! before it is printed: a capacitance in farads is printed in
//! femtofarads and a conductance in siemens as its reciprocal in ohms.
//! Each number is the shortest decimal that reads back as the same
//! binary64 number, as [the SPICE writers print](crate::spice), so a
//! reader recovers each scaled value exactly and the network within the
//! roundings of the scaling.
//!
//! # Node names
//!
//! A `*CAP` or `*RES` record carries no arbitrary name: a node of the
//! file is a port, an instance pin or an internal node of its net. The
//! network's node names are not written. The nodes of a net are named in
//! this order:
//!
//! 1. Each connection of the net, in the order given, names the node it
//!    is on: a port by its name, an instance pin by its path and pin. A
//!    node that no connection is on is an internal node.
//! 2. The internal nodes are numbered `1`, `2`, ... in the order of the
//!    net's `nodes`, and written `<net name>:<number>`. A node without
//!    an element takes a number all the same.
//!
//! A port or an instance pin is named by one connection of the design
//! and no more: a second one, on the same node or another, in the same
//! net or another, is refused. So no two nodes of the file share a
//! written name. [Escaping](#names) keeps different pins apart, and an
//! internal node cannot take the name of a pin, as net names are not
//! repeated and a pin name that is a number cannot be written.
//!
//! Two connections on one node are both written in `*CONN`, and the
//! records name the node by the first of them. The format has no record
//! for two pins at one node: a reader that routes from pin to pin
//! through the resistors finds no path from the later one and sees it as
//! a node of its own.
//!
//! # Records
//!
//! A capacitance to ground is one record with its node; a capacitance
//! between two nodes is one record with both, the node of the block
//! first. Within a block the `*CAP` records are the capacitances to
//! ground by node, then the capacitances between two nodes of the net by
//! their two nodes, then the coupling capacitances, between a node of
//! the net and a node of another, by the node of the net and the written
//! name of the other. The `*RES` records are by their two nodes. Nodes
//! of the net are compared in the order [above](#node-names). Indices
//! number the records of a section from 1. A section without a record
//! is not written.
//!
//! A capacitance between a node of one net and a node of another is a
//! coupling capacitance, and the format lists it in the block of each of
//! the two nets, at its full value in both. A capacitance between two
//! nodes of one net is listed once, in that net.
//!
//! The total capacitance on the `*D_NET` line is the sum of the `*CAP`
//! records of the block, each once: a coupling capacitance enters the
//! total of each of its nets at its full value, and a capacitance between
//! two nodes of one net once.
//!
//! # Names
//!
//! The divider `/` joins the levels of an instance path, the delimiter
//! `:` ends a path and separates an internal node's number, and `[` and
//! `]` enclose a bus bit. A port name, a pin name, each level of an
//! instance path and a net name are written with the divider, the
//! delimiter and the escape character `\` preceded by a backslash: `a/b`
//! is `a\/b` and `a\b` is `a\\b`. The bus delimiters are written as they
//! are, so a bus bit `data[0]` is written `data[0]`.
//!
//! A name that cannot be written is refused: one that is empty, that
//! holds a character outside the graphic ASCII range (`!` to `~`), a
//! space or a line break included, that holds a `"`, that starts with
//! the keyword character `*`, or that reads as a number, starting with a
//! digit or with a sign or a decimal point before a digit. A name map,
//! which would carry any name, is not written.
//!
//! # Errors
//!
//! The first fault is named and nothing is written: the design name; a
//! comment that cannot be written; a net name, or a repeated one; a node
//! a net lists that the network does not have, as one eliminated by
//! [`Network::reduce`], or that an earlier net holds; the pin a
//! connection names, when it cannot be written and when an earlier
//! connection names it, the node it is on when the network does not have
//! it, and that node when it is another net's; a node of the network in
//! no net; a conductance to ground, as ground is no node of the file,
//! and a conductance between two nets, as the blocks of a file are not
//! joined; then, element by element, a scaled value that is not finite,
//! and net by net, a total that is not.

use std::collections::btree_map::Entry;
use std::collections::BTreeMap;
use std::fmt;

use crate::reduce::{Kind, Network};
use crate::spice::number;

/// The divider of an instance path, as the header declares it.
const DIVIDER: char = '/';
/// The delimiter between an instance path and its pin and between a net
/// name and the number of an internal node, as the header declares it.
const DELIMITER: char = ':';
/// The left and the right bus delimiter, as the header declares them.
const BUS_DELIMITERS: [char; 2] = ['[', ']'];
/// The escape character of the format.
const ESCAPE: char = '\\';
/// The date field, a constant: the writer does not read the clock.
const DATE: &str = "1970-01-01T00:00:00Z";
/// The capacitance unit of the file in farads: the femtofarad. An
/// integer, so that the scaling is one rounding.
const FF_PER_FARAD: f64 = 1e15;

/// The direction of a [`Connection`], as the design sees the pin.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Direction {
    /// The net enters the design or the instance through the pin.
    Input,
    /// The net leaves the design or the instance through the pin.
    Output,
    /// Both.
    InOut,
}

impl Direction {
    /// The direction as the file writes it: `I`, `O` or `B`.
    fn written(self) -> &'static str {
        match self {
            Self::Input => "I",
            Self::Output => "O",
            Self::InOut => "B",
        }
    }
}

/// What a [`Connection`] joins its node to: a port of the design or a
/// pin of an instance.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Pin {
    /// A port of the design, by name.
    Port(String),
    /// A pin of an instance: `path` names the instance, one level of its
    /// hierarchical path per entry from the outermost in, and `pin` is
    /// the name of the pin on it.
    Instance { path: Vec<String>, pin: String },
}

/// A port or an instance pin on a node of a [`Net`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Connection {
    /// The port or the pin.
    pub pin: Pin,
    /// Which way the net goes through it.
    pub direction: Direction,
    /// The name of the network node the pin is on.
    pub node: String,
}

/// One net of a [`Design`]: the network nodes that form it and the pins
/// on them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Net {
    /// The name of the net, which no other net of the design shares.
    pub name: String,
    /// The names of the network nodes that belong to the net.
    pub nodes: Vec<String>,
    /// The ports and the instance pins on the net.
    pub connections: Vec<Connection>,
}

/// The design a [`Network`] is written for: its name, its nets and the
/// comments after its header.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Design {
    /// The name of the design, the `*DESIGN` of the file.
    pub name: String,
    /// One line each, written `// <comment>` after the header, in order:
    /// what the file does not record otherwise, as the temperature of the
    /// resistances. Empty writes no comment.
    pub comments: Vec<String>,
    /// The nets, in the order the file lists them.
    pub nets: Vec<Net>,
}

/// Why no file was written.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `0` is the design name, which cannot be [written](#names).
    InvalidDesignName(String),
    /// Comment `index` cannot be written: it is empty, or holds a
    /// character outside the graphic ASCII range and the space.
    InvalidComment { index: usize },
    /// Net `net` has the name `name`, which cannot be written.
    InvalidNetName { net: usize, name: String },
    /// Connection `connection` of net `net` names a pin written `name`,
    /// its path and pin joined as the file joins them, which cannot be
    /// written: a name in it is not writable, or the path is empty.
    InvalidPinName {
        net: usize,
        connection: usize,
        name: String,
    },
    /// Net `index` repeats the name of net `first`.
    DuplicateNet { index: usize, first: usize },
    /// Connection `connection` of net `net` names the pin written `name`,
    /// which connection `first_connection` of net `first_net` names
    /// already.
    DuplicatePin {
        name: String,
        first_net: usize,
        first_connection: usize,
        net: usize,
        connection: usize,
    },
    /// Net `net` names the node `node`, in its nodes or in a connection,
    /// which is no node of the network.
    UnknownNode { net: usize, node: String },
    /// The network node `node` is in no net of the design.
    NodeInNoNet { node: String },
    /// The network node `node` is in net `second` as well as in net
    /// `first`.
    NodeInTwoNets {
        node: String,
        first: usize,
        second: usize,
    },
    /// Connection `connection` of net `net` is on the node `node`,
    /// which is a node of net `other`.
    ConnectionOnOtherNet {
        net: usize,
        connection: usize,
        other: usize,
        node: String,
    },
    /// Element `element` of the network is a conductance from the node
    /// `node` to ground.
    ResistorToGround { element: usize, node: String },
    /// Element `element` of the network is a conductance between the
    /// node `a` of net `first` and the node `b` of net `second`.
    ResistorBetweenNets {
        element: usize,
        first: usize,
        a: String,
        second: usize,
        b: String,
    },
    /// `value`, which is not finite: the capacitance of element `index`
    /// of the network in femtofarads (`capacitance_ff`), the reciprocal
    /// of its conductance in ohms (`resistance_ohm`), or the total
    /// capacitance of net `index` in femtofarads
    /// (`net_total_capacitance_ff`).
    NonFinite {
        field: &'static str,
        index: usize,
        value: f64,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDesignName(name) => {
                write!(f, "design name {name:?} cannot be written")
            }
            Self::InvalidComment { index } => write!(
                f,
                "comment {index} cannot be written: it must be a line of the graphic ASCII \
                 range and spaces, and not empty"
            ),
            Self::InvalidNetName { net, name } => {
                write!(
                    f,
                    "net {net} has the name {name:?}, which cannot be written"
                )
            }
            Self::InvalidPinName {
                net,
                connection,
                name,
            } => write!(
                f,
                "connection {connection} of net {net} names the pin {name:?}, which cannot be \
                 written"
            ),
            Self::DuplicateNet { index, first } => {
                write!(f, "net {index} repeats the name of net {first}")
            }
            Self::DuplicatePin {
                name,
                first_net,
                first_connection,
                net,
                connection,
            } => write!(
                f,
                "connection {connection} of net {net} names the pin {name:?}, which connection \
                 {first_connection} of net {first_net} names already"
            ),
            Self::UnknownNode { net, node } => write!(
                f,
                "net {net} names the node {node:?}, which is no node of the network"
            ),
            Self::NodeInNoNet { node } => {
                write!(f, "node {node:?} is in no net")
            }
            Self::NodeInTwoNets {
                node,
                first,
                second,
            } => write!(
                f,
                "node {node:?} is in net {second} as well as in net {first}"
            ),
            Self::ConnectionOnOtherNet {
                net,
                connection,
                other,
                node,
            } => write!(
                f,
                "connection {connection} of net {net} is on the node {node:?}, which is a node \
                 of net {other}"
            ),
            Self::ResistorToGround { element, node } => write!(
                f,
                "element {element} is a conductance from the node {node:?} to ground: ground is \
                 no node of a SPEF file"
            ),
            Self::ResistorBetweenNets {
                element,
                first,
                a,
                second,
                b,
            } => write!(
                f,
                "element {element} is a conductance between the node {a:?} of net {first} and \
                 the node {b:?} of net {second}: the nets of a SPEF file are not joined by a \
                 resistor"
            ),
            Self::NonFinite {
                field,
                index,
                value,
            } => {
                write!(f, "{field} {index} is {value}, which cannot be written")
            }
        }
    }
}

impl std::error::Error for Error {}

/// Writes `network` as [the SPEF file](#file) of `design`.
///
/// # Errors
///
/// An [`Error`] for [the first fault](#errors); nothing is written.
pub fn write(network: &Network, design: &Design) -> Result<String, Error> {
    let layout = Layout::new(network, design)?;
    let mut lines = vec![String::from("*SPEF \"IEEE 1481-1999\"")];
    lines.extend([
        format!("*DESIGN \"{}\"", escape(&design.name)),
        format!("*DATE \"{DATE}\""),
        format!("*VENDOR \"{}\"", env!("CARGO_PKG_NAME")),
        format!("*PROGRAM \"{}\"", env!("CARGO_PKG_NAME")),
        format!("*VERSION \"{}\"", env!("CARGO_PKG_VERSION")),
        String::from("*DESIGN_FLOW \"FULL_CONNECTIVITY\" \"NAME_SCOPE LOCAL\""),
        format!("*DIVIDER {DIVIDER}"),
        format!("*DELIMITER {DELIMITER}"),
        format!("*BUS_DELIMITER {} {}", BUS_DELIMITERS[0], BUS_DELIMITERS[1]),
        String::from("*T_UNIT 1 NS"),
        String::from("*C_UNIT 1 FF"),
        String::from("*R_UNIT 1 OHM"),
        String::from("*L_UNIT 1 HENRY"),
    ]);
    lines.extend(
        design
            .comments
            .iter()
            .map(|comment| format!("// {comment}")),
    );
    for (index, net) in layout.nets.iter().enumerate() {
        lines.push(String::new());
        lines.push(format!(
            "*D_NET {} {}",
            net.name,
            number(net.total_ff(index)?)
        ));
        if !net.connections.is_empty() {
            lines.push(String::from("*CONN"));
            lines.extend(net.connections.iter().map(|connection| {
                format!(
                    "*{} {} {}",
                    if connection.port { 'P' } else { 'I' },
                    connection.name,
                    connection.direction
                )
            }));
        }
        net.section(&mut lines, "CAP", &net.caps);
        net.section(&mut lines, "RES", &net.res);
        lines.push(String::from("*END"));
    }
    Ok(lines.join("\n") + "\n")
}

/// `name` with the divider, the delimiter and the escape character
/// preceded by a backslash.
fn escape(name: &str) -> String {
    let mut out = String::with_capacity(name.len());
    for c in name.chars() {
        if matches!(c, DIVIDER | DELIMITER | ESCAPE) {
            out.push(ESCAPE);
        }
        out.push(c);
    }
    out
}

/// Whether a comment can be written: not empty, and no character outside
/// the graphic ASCII range and the space, which would end its line.
fn comment_writable(comment: &str) -> bool {
    !comment.is_empty()
        && comment
            .bytes()
            .all(|b| b == b' ' || (0x21..=0x7e).contains(&b))
}

/// Whether a name [can be written](#names).
fn writable(name: &str) -> bool {
    !name.is_empty()
        && name.bytes().all(|b| (0x21..=0x7e).contains(&b))
        && !name.starts_with('*')
        && !name.contains('"')
        && !reads_as_number(name)
}

/// Whether a name would read as a number: it starts with a digit, or
/// with a sign or a decimal point that a digit or another point
/// follows.
fn reads_as_number(name: &str) -> bool {
    let mut chars = name.chars();
    match chars.next() {
        Some(c) if c.is_ascii_digit() => true,
        Some('+' | '-' | '.') => chars.next().is_some_and(|c| c.is_ascii_digit() || c == '.'),
        _ => false,
    }
}

/// The name a pin is written by: an instance path joined by the divider,
/// the delimiter, and the pin.
fn written(pin: &Pin) -> String {
    match pin {
        Pin::Port(name) => escape(name),
        Pin::Instance { path, pin } => format!(
            "{}{DELIMITER}{}",
            path.iter()
                .map(|level| escape(level))
                .collect::<Vec<_>>()
                .join(&DIVIDER.to_string()),
            escape(pin)
        ),
    }
}

/// Whether every name of a pin can be written, and an instance has a
/// path.
fn pin_writable(pin: &Pin) -> bool {
    match pin {
        Pin::Port(name) => writable(name),
        Pin::Instance { path, pin } => {
            !path.is_empty() && path.iter().all(|level| writable(level)) && writable(pin)
        }
    }
}

/// The design as the file lays it out: what the checks leave of it.
struct Layout {
    nets: Vec<NetLayout>,
}

impl Layout {
    /// Checks `design` against `network` in [the order of the
    /// errors](#errors) and collects the records of every net.
    fn new(network: &Network, design: &Design) -> Result<Self, Error> {
        if !writable(&design.name) {
            return Err(Error::InvalidDesignName(design.name.clone()));
        }
        if let Some(index) = design
            .comments
            .iter()
            .position(|comment| !comment_writable(comment))
        {
            return Err(Error::InvalidComment { index });
        }
        let index: BTreeMap<&str, usize> = network
            .nodes()
            .iter()
            .enumerate()
            .map(|(k, node)| (node.name.as_str(), k))
            .collect();
        let mut net_of: Vec<Option<usize>> = vec![None; network.nodes().len()];
        let mut seen: BTreeMap<&str, usize> = BTreeMap::new();
        for (net, description) in design.nets.iter().enumerate() {
            if !writable(&description.name) {
                return Err(Error::InvalidNetName {
                    net,
                    name: description.name.clone(),
                });
            }
            if let Some(&first) = seen.get(description.name.as_str()) {
                return Err(Error::DuplicateNet { index: net, first });
            }
            seen.insert(description.name.as_str(), net);
            for node in &description.nodes {
                let k = index
                    .get(node.as_str())
                    .copied()
                    .ok_or_else(|| Error::UnknownNode {
                        net,
                        node: node.clone(),
                    })?;
                claim(&mut net_of, k, net).map_err(|first| Error::NodeInTwoNets {
                    node: node.clone(),
                    first,
                    second: net,
                })?;
            }
        }
        // The written name of every pin and the connection that names it.
        // With unique net names and no numeric pin names, unique pin names
        // make the names of the nodes of the file unique.
        let mut pins: BTreeMap<String, (usize, usize)> = BTreeMap::new();
        for (net, description) in design.nets.iter().enumerate() {
            for (connection, pin) in description.connections.iter().enumerate() {
                if !pin_writable(&pin.pin) {
                    return Err(Error::InvalidPinName {
                        net,
                        connection,
                        name: written(&pin.pin),
                    });
                }
                if let Some((first_net, first_connection)) =
                    pins.insert(written(&pin.pin), (net, connection))
                {
                    return Err(Error::DuplicatePin {
                        name: written(&pin.pin),
                        first_net,
                        first_connection,
                        net,
                        connection,
                    });
                }
                let k =
                    index
                        .get(pin.node.as_str())
                        .copied()
                        .ok_or_else(|| Error::UnknownNode {
                            net,
                            node: pin.node.clone(),
                        })?;
                claim(&mut net_of, k, net).map_err(|other| Error::ConnectionOnOtherNet {
                    net,
                    connection,
                    other,
                    node: pin.node.clone(),
                })?;
            }
        }
        for (node, net) in network.nodes().iter().zip(&net_of) {
            if net.is_none() {
                return Err(Error::NodeInNoNet {
                    node: node.name.clone(),
                });
            }
        }
        let mut nets: Vec<NetLayout> = design
            .nets
            .iter()
            .map(|net| NetLayout::new(net, &index))
            .collect();
        for (e, element) in network.elements().into_iter().enumerate() {
            let a = index[element.a.as_str()];
            let b = element.b.as_ref().map(|b| index[b.as_str()]);
            let net_a = net_of[a].unwrap();
            let net_b = b.map(|b| net_of[b].unwrap());
            match element.kind {
                Kind::Conductance(siemens) => {
                    let b = b.ok_or_else(|| Error::ResistorToGround {
                        element: e,
                        node: element.a.clone(),
                    })?;
                    if net_a != net_b.unwrap() {
                        return Err(Error::ResistorBetweenNets {
                            element: e,
                            first: net_a,
                            a: element.a.clone(),
                            second: net_b.unwrap(),
                            b: element.b.clone().unwrap(),
                        });
                    }
                    let value = scaled(1.0 / siemens, "resistance_ohm", e)?;
                    let record = nets[net_a].between(a, b, value);
                    nets[net_a].res.push(record);
                }
                Kind::Capacitance(farads) => {
                    let value = scaled(farads * FF_PER_FARAD, "capacitance_ff", e)?;
                    match net_b {
                        None => {
                            let record = nets[net_a].ground(a, value);
                            nets[net_a].caps.push(record);
                        }
                        Some(net_b) if net_a == net_b => {
                            let record = nets[net_a].between(a, b.unwrap(), value);
                            nets[net_a].caps.push(record);
                        }
                        Some(net_b) => {
                            let b = b.unwrap();
                            let name_b = nets[net_b].written(b);
                            let record = nets[net_a].coupling(a, name_b, value);
                            nets[net_a].caps.push(record);
                            let name_a = nets[net_a].written(a);
                            let record = nets[net_b].coupling(b, name_a, value);
                            nets[net_b].caps.push(record);
                        }
                    }
                }
            }
        }
        for net in &mut nets {
            net.caps.sort_by(|a, b| a.order().cmp(&b.order()));
            net.res.sort_by(|a, b| a.order().cmp(&b.order()));
        }
        Ok(Self { nets })
    }
}

/// Makes net `net` the net of the node `node`, or gives the net that
/// holds the node already when it is another.
fn claim(net_of: &mut [Option<usize>], node: usize, net: usize) -> Result<(), usize> {
    match net_of[node] {
        Some(other) if other != net => Err(other),
        _ => {
            net_of[node] = Some(net);
            Ok(())
        }
    }
}

/// `value` scaled to the unit of the file, or [`Error::NonFinite`].
fn scaled(value: f64, field: &'static str, index: usize) -> Result<f64, Error> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(Error::NonFinite {
            field,
            index,
            value,
        })
    }
}

/// A connection as its line of `*CONN` is written.
struct Written {
    /// The written name of the port or of the instance pin.
    name: String,
    /// Whether the pin is a port of the design.
    port: bool,
    /// The direction as written.
    direction: &'static str,
}

/// One net with its nodes named and its records collected.
struct NetLayout {
    /// The name of the net, escaped.
    name: String,
    /// The connections in the order given.
    connections: Vec<Written>,
    /// Every node of the net with its written name, in the order the
    /// file names them.
    nodes: Vec<(usize, String)>,
    /// The position of each node in `nodes`.
    rank: BTreeMap<usize, usize>,
    /// The `*CAP` records, in the order they are written.
    caps: Vec<Record>,
    /// The `*RES` records, in the order they are written.
    res: Vec<Record>,
}

/// One `*CAP` or `*RES` record of a block.
struct Record {
    /// The node written first, by its position among the nodes of the
    /// net.
    first: usize,
    /// The second node: `None` for a capacitance to ground.
    second: Option<Second>,
    /// The capacitance in femtofarads or the resistance in ohms.
    value: f64,
}

/// The second node of a [`Record`].
struct Second {
    /// Its position among the nodes of the net when it is a node of the
    /// same net; `None` for the node of another net that a coupling
    /// capacitance joins.
    rank: Option<usize>,
    /// Its written name.
    name: String,
}

impl Record {
    /// The order of a record in its section: a capacitance to ground
    /// before one between two nodes of the net before a coupling
    /// capacitance; by the first node, then by the written name of the
    /// second.
    fn order(&self) -> (u8, usize, &str) {
        match &self.second {
            None => (0, self.first, ""),
            Some(Second {
                rank: Some(_),
                name,
            }) => (1, self.first, name),
            Some(Second { rank: None, name }) => (2, self.first, name),
        }
    }
}

impl NetLayout {
    /// Collects the connections and names the nodes of `net`.
    fn new(net: &Net, index: &BTreeMap<&str, usize>) -> Self {
        let mut nodes: Vec<(usize, String)> = Vec::new();
        let mut rank: BTreeMap<usize, usize> = BTreeMap::new();
        for connection in &net.connections {
            let k = index[connection.node.as_str()];
            if let Entry::Vacant(entry) = rank.entry(k) {
                entry.insert(nodes.len());
                nodes.push((k, written(&connection.pin)));
            }
        }
        let mut internal = 0;
        for node in &net.nodes {
            let k = index[node.as_str()];
            if let Entry::Vacant(entry) = rank.entry(k) {
                internal += 1;
                entry.insert(nodes.len());
                nodes.push((k, format!("{}{DELIMITER}{internal}", escape(&net.name))));
            }
        }
        Self {
            name: escape(&net.name),
            connections: net
                .connections
                .iter()
                .map(|connection| Written {
                    name: written(&connection.pin),
                    port: matches!(connection.pin, Pin::Port(_)),
                    direction: connection.direction.written(),
                })
                .collect(),
            nodes,
            rank,
            caps: Vec::new(),
            res: Vec::new(),
        }
    }

    /// The written name of the network node `node`.
    fn written(&self, node: usize) -> String {
        self.nodes[self.rank[&node]].1.clone()
    }

    /// A capacitance to ground at the node `node`.
    fn ground(&self, node: usize, value: f64) -> Record {
        Record {
            first: self.rank[&node],
            second: None,
            value,
        }
    }

    /// A record between the nodes `a` and `b` of the net, the one named
    /// first written first.
    fn between(&self, a: usize, b: usize, value: f64) -> Record {
        let (first, second) = (
            self.rank[&a].min(self.rank[&b]),
            self.rank[&a].max(self.rank[&b]),
        );
        Record {
            first,
            second: Some(Second {
                rank: Some(second),
                name: self.nodes[second].1.clone(),
            }),
            value,
        }
    }

    /// A coupling capacitance from the node `node` of the net to the
    /// node of another net that is written `other` in the block of that
    /// net.
    fn coupling(&self, node: usize, other: String, value: f64) -> Record {
        Record {
            first: self.rank[&node],
            second: Some(Second {
                rank: None,
                name: other,
            }),
            value,
        }
    }

    /// The sum of the `*CAP` records in femtofarads, added in the order
    /// they are written, or [`Error::NonFinite`].
    fn total_ff(&self, net: usize) -> Result<f64, Error> {
        scaled(
            self.caps
                .iter()
                .fold(0.0, |total, record| total + record.value),
            "net_total_capacitance_ff",
            net,
        )
    }

    /// The section `keyword` with its records, when it has any.
    fn section(&self, lines: &mut Vec<String>, keyword: &str, records: &[Record]) {
        if records.is_empty() {
            return;
        }
        lines.push(format!("*{keyword}"));
        lines.extend(records.iter().enumerate().map(|(k, record)| {
            format!(
                "{} {}{} {}",
                k + 1,
                self.nodes[record.first].1,
                record
                    .second
                    .as_ref()
                    .map_or(String::new(), |second| format!(" {}", second.name)),
                number(record.value)
            )
        }));
    }
}

#[cfg(test)]
mod tests {
    use super::{escape, writable, Direction};

    #[test]
    fn reserved_characters_are_escaped() {
        assert_eq!(escape("a/b"), r"a\/b");
        assert_eq!(escape(r"a\b"), r"a\\b");
        assert_eq!(escape("a:b"), r"a\:b");
        assert_eq!(escape("data[0]"), "data[0]");
        assert_eq!(escape("U1//x"), r"U1\/\/x");
    }

    #[test]
    fn a_name_that_cannot_be_written_is_found() {
        for name in ["a", "data[0]", "U1", "_x", "a-b", "a.b", "-a", ".a"] {
            assert!(writable(name), "{name:?}");
        }
        for name in [
            "", " ", "a b", "a\nb", "a\tb", "é", "a\u{7f}b", "*a", "a\"b", "0", "5v8", "-5", "+5",
            ".5", "-.5",
        ] {
            assert!(!writable(name), "{name:?}");
        }
    }

    #[test]
    fn directions_are_written_short() {
        assert_eq!(Direction::Input.written(), "I");
        assert_eq!(Direction::Output.written(), "O");
        assert_eq!(Direction::InOut.written(), "B");
    }
}
