//! TICER reduction of an extracted RC network: [`Network::reduce`] removes
//! the nodes whose time constant is below a threshold and replaces each by
//! branches between its neighbours.
//!
//! # Network
//!
//! [`Network::new`] validates named [`Node`]s and [`Element`]s, and a
//! [`Network`] exists only when it returns one. A conductance is in
//! siemens, a capacitance in farads and a time constant in seconds. Ground
//! is the fixed reference: it is not a node, it is never eliminated, and an
//! element whose `b` is `None` goes from its node to ground. A node whose
//! `keep` is set is never eliminated; every other node may be.
//!
//! The elements that join the same two nodes and are of the same kind are
//! summed into one branch, their values in ascending order, so the sum
//! depends on the values alone and not on the order of the input. The
//! branches are kept sorted by their nodes, in the order of
//! [`Network::nodes`] with ground last, a conductance before a capacitance,
//! and each is listed with the node that comes first in that order as its
//! `a`. Two networks built from the same elements in any order and
//! orientation are equal, and so are their reductions.
//!
//! # Elimination
//!
//! The method is the node elimination of TICER: B. N. Sheehan, *TICER:
//! Realizable reduction of extracted RC circuits*, 1999 IEEE/ACM
//! International Conference on Computer-Aided Design, Digest of Technical
//! Papers, pp. 200-203, doi:10.1109/ICCAD.1999.810649. The same author's
//! later journal paper is *Realizable reduction of RC networks*, IEEE
//! Transactions on Computer-Aided Design of Integrated Circuits and Systems
//! 26(8) (2007) 1393-1407, doi:10.1109/TCAD.2007.891374. The equations
//! below carry the numbering of this module: the numbering of the paper
//! could not be checked, the paper not being open access.
//!
//! A node `k` has the total conductance `G_k` and the total capacitance
//! `C_k`, the sums over every branch at `k`, to ground included, and the
//! time constant
//!
//! ```text
//!   tau_k = C_k / G_k                                         (1)
//! ```
//!
//! `k` is quick when `tau_k` is below the threshold, and a quick node is
//! eliminated. Each neighbour `i` of `k`, ground included, shares a
//! conductance `g_i` and a capacitance `c_i` with `k`: either is zero where
//! no such element exists, and a node joined to `k` by a capacitance alone
//! is a neighbour. Every unordered pair of distinct neighbours `i` and `j`
//! receives
//!
//! ```text
//!   dg_ij = g_i g_j / G_k                                     (2)
//!   dc_ij = (g_i c_j + g_j c_i) / G_k                         (3)
//! ```
//!
//! added to its branch, which is created when it does not exist; then `k`
//! and its branches are removed.
//!
//! Every increment is non-negative, and a pair receives the same increment
//! from either of its ends, so a reduced network is realizable: each of its
//! conductances and capacitances is non-negative and the network is
//! reciprocal. Its nodal conductance matrix and its Maxwell capacitance
//! matrix pass [`conductance`](crate::verify::conductance) and
//! [`capacitance`](crate::verify::capacitance).
//!
//! The conductance part is one step of Gaussian elimination on the
//! conductance matrix, so once a set of nodes is eliminated the conductance
//! matrix of the rest is its Schur complement: the direct currents between
//! the remaining nodes are unchanged under any voltages. The capacitance
//! part is an approximation that keeps the network realizable, and three of
//! its properties bound what else the reduced network preserves:
//!
//! * Eliminating a node that has no conductance to ground leaves the total
//!   ground capacitance of the network unchanged: its own ground
//!   capacitance is shared among its resistive neighbours in proportion to
//!   their conductances.
//! * The first moment of the response to a voltage step, the Elmore delay,
//!   at every remaining node is unchanged by eliminating a node that has no
//!   capacitance to a resistive neighbour.
//! * Coupling capacitance is not conserved in general: a capacitance from
//!   an eliminated node to its sole neighbour disappears with the node,
//!   since the approximation holds the two at one potential.
//!
//! # Order
//!
//! One node is eliminated at a time. After each elimination the time
//! constants are formed again from the branches that remain, because the
//! capacitance of an eliminated node moves to its neighbours and their
//! conductances change: a node may become quick, or cease to be, while the
//! reduction runs. Of the nodes that are quick, the one with the smallest
//! time constant goes next; among equal time constants, the one that comes
//! first in [`Network::nodes`].
//!
//! A threshold of zero eliminates nothing, not even a node without
//! capacitance. A node without conductance has no time constant in the
//! finite range and is never eliminated, whether it holds capacitance or
//! not. The totals of the kept nodes are never formed.
//!
//! # Disconnected parts
//!
//! A part of the network that shares no element with a kept node is reduced
//! like any other, and whatever remains of it is retained, so a reduced
//! network may hold nodes that are not kept. Each part of the conductance
//! graph keeps at least one node: the last node of a part has no
//! conductance left.
//!
//! # Report
//!
//! A [`Reduction`] holds the reduced network and a [`Report`]: the
//! threshold, the numbers of nodes and of elements before and after the
//! reduction, and each eliminated node with the time constant it had when
//! it was eliminated, in order. Ground is not a node, and an element is one
//! conductance or one capacitance of one branch, so a branch that carries
//! both is two elements. [`Report::largest_eliminated_s`] is `None` when no
//! node was eliminated.
//!
//! # Errors
//!
//! An [`Error`] names the first fault, and nothing is built on a fault: a
//! blank or repeated node name; an element that carries a value that is not
//! finite and strictly positive, names no node or joins a node to itself; a
//! threshold that is not finite and non-negative. A branch value or a total
//! that is not finite is an [`Error::Overflow`]. A time constant too large
//! for the floating-point range is infinite, hence never below a threshold.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

/// A node of a [`Network`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Node {
    /// The name, which no other node of the network shares.
    pub name: String,
    /// Whether [`Network::reduce`] keeps the node, whatever its time
    /// constant.
    pub keep: bool,
}

impl Node {
    /// A node that [`Network::reduce`] may eliminate.
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            keep: false,
        }
    }

    /// A node that [`Network::reduce`] never eliminates.
    pub fn kept(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            keep: true,
        }
    }
}

/// What an [`Element`] is: a conductance in siemens or a capacitance in
/// farads.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Kind {
    /// A conductance in siemens.
    Conductance(f64),
    /// A capacitance in farads.
    Capacitance(f64),
}

impl Kind {
    /// The conductance in siemens or the capacitance in farads.
    pub fn value(self) -> f64 {
        match self {
            Self::Conductance(value) | Self::Capacitance(value) => value,
        }
    }
}

/// One element of a [`Network`]: from the node `a` to the node `b` or, when
/// `b` is `None`, from the node `a` to ground.
#[derive(Debug, Clone, PartialEq)]
pub struct Element {
    /// The name of the node at the first end.
    pub a: String,
    /// The name of the node at the second end, or `None` for ground.
    pub b: Option<String>,
    /// The conductance or the capacitance of the element.
    pub kind: Kind,
}

impl Element {
    /// A conductance of `siemens` from the node `a` to the node `b`, or to
    /// ground when `b` is `None`.
    pub fn conductance(a: &str, b: Option<&str>, siemens: f64) -> Self {
        Self {
            a: a.into(),
            b: b.map(Into::into),
            kind: Kind::Conductance(siemens),
        }
    }

    /// A capacitance of `farads` from the node `a` to the node `b`, or to
    /// ground when `b` is `None`.
    pub fn capacitance(a: &str, b: Option<&str>, farads: f64) -> Self {
        Self {
            a: a.into(),
            b: b.map(Into::into),
            kind: Kind::Capacitance(farads),
        }
    }
}

/// The end of an [`Element`] that names no node.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum End {
    /// The `a` end.
    A,
    /// The `b` end.
    B,
}

/// Why no [`Network`] was built, or none reduced.
#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// Node `0` of the nodes has a name that is empty or whitespace.
    BlankNodeName(usize),
    /// Node `index` of the nodes repeats the name of node `first`.
    DuplicateNode { index: usize, first: usize },
    /// The `end` end of element `element` names `name`, which is no node
    /// of the network.
    UnknownNode {
        element: usize,
        end: End,
        name: String,
    },
    /// Element `element` joins the node `node` to itself.
    SelfLoop { element: usize, node: usize },
    /// Element `element` carries a conductance or a capacitance that is not
    /// finite and strictly positive.
    InvalidValue { element: usize, kind: Kind },
    /// The threshold is `0`, which is not finite and non-negative.
    InvalidThreshold(f64),
    /// `value` is not finite: the sum of the parallel elements of the branch
    /// that starts at node `node`, the total conductance or capacitance of
    /// node `node`, or a branch value produced by eliminating node `node`.
    Overflow { node: usize, value: f64 },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BlankNodeName(index) => write!(f, "node {index} has an empty name"),
            Self::DuplicateNode { index, first } => {
                write!(f, "node {index} repeats the name of node {first}")
            }
            Self::UnknownNode { element, end, name } => match end {
                End::A => write!(f, "the a end of element {element} names no node: {name:?}"),
                End::B => write!(f, "the b end of element {element} names no node: {name:?}"),
            },
            Self::SelfLoop { element, node } => {
                write!(f, "element {element} joins node {node} to itself")
            }
            Self::InvalidValue { element, kind } => match kind {
                Kind::Conductance(value) => write!(
                    f,
                    "element {element} is a conductance of {value} S, which is not finite and \
                     strictly positive"
                ),
                Kind::Capacitance(value) => write!(
                    f,
                    "element {element} is a capacitance of {value} F, which is not finite and \
                     strictly positive"
                ),
            },
            Self::InvalidThreshold(threshold) => write!(
                f,
                "the threshold must be finite and non-negative, not {threshold} s"
            ),
            Self::Overflow { node, value } => write!(
                f,
                "node {node}: {value} is not finite; the network exceeds the floating-point range"
            ),
        }
    }
}

impl std::error::Error for Error {}

/// An RC network of named nodes, validated by [`Network::new`].
#[derive(Debug, Clone, PartialEq)]
pub struct Network {
    nodes: Vec<Node>,
    branches: Vec<Branch>,
}

/// One branch of a [`Network`]: between the nodes `a` and `b`, or between
/// `a` and ground when `b` is the number of nodes, with `a` before `b` in
/// the order of the nodes.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Branch {
    a: usize,
    b: usize,
    /// The conductance in siemens, zero when the branch has none.
    g: f64,
    /// The capacitance in farads, zero when the branch has none.
    c: f64,
}

/// The result of [`Network::reduce`].
#[derive(Debug, Clone, PartialEq)]
pub struct Reduction {
    /// The reduced network.
    pub network: Network,
    /// What the reduction did.
    pub report: Report,
}

/// What [`Network::reduce`] did.
#[derive(Debug, Clone, PartialEq)]
pub struct Report {
    /// The threshold in seconds.
    pub threshold_s: f64,
    /// The nodes of the network before the reduction, ground excepted.
    pub nodes_before: usize,
    /// The nodes of the reduced network.
    pub nodes_after: usize,
    /// The elements of the network before the reduction.
    pub elements_before: usize,
    /// The elements of the reduced network.
    pub elements_after: usize,
    /// Each eliminated node, in the order of its elimination.
    pub eliminated: Vec<Eliminated>,
}

impl Report {
    /// The largest time constant among the eliminated nodes, each as it was
    /// when eliminated; `None` when no node was eliminated.
    pub fn largest_eliminated_s(&self) -> Option<f64> {
        self.eliminated
            .iter()
            .map(|eliminated| eliminated.time_constant_s)
            .fold(None, |largest, tau| {
                Some(largest.map_or(tau, |l| l.max(tau)))
            })
    }
}

/// A node that [`Network::reduce`] eliminated.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Eliminated {
    /// The node, its index among the nodes of the network before the
    /// reduction.
    pub node: usize,
    /// Its time constant in seconds as it was when eliminated.
    pub time_constant_s: f64,
}

impl Network {
    /// Validates `nodes` and `elements`. The nodes are checked in order for
    /// a name that is empty or whitespace and for a repeated name. Then
    /// every element, in order, must carry a value that is finite and
    /// strictly positive, name a node at `a` and, unless it goes to ground,
    /// at `b`, and join two different nodes.
    pub fn new(nodes: Vec<Node>, elements: Vec<Element>) -> Result<Self, Error> {
        let mut seen: BTreeMap<&str, usize> = BTreeMap::new();
        for (index, node) in nodes.iter().enumerate() {
            if node.name.trim().is_empty() {
                return Err(Error::BlankNodeName(index));
            }
            if let Some(&first) = seen.get(node.name.as_str()) {
                return Err(Error::DuplicateNode { index, first });
            }
            seen.insert(node.name.as_str(), index);
        }
        let ground = nodes.len();
        let mut values: BTreeMap<(usize, usize), [Vec<f64>; 2]> = BTreeMap::new();
        for (e, element) in elements.iter().enumerate() {
            let value = element.kind.value();
            if !(value.is_finite() && value > 0.0) {
                return Err(Error::InvalidValue {
                    element: e,
                    kind: element.kind,
                });
            }
            let a = seen
                .get(element.a.as_str())
                .copied()
                .ok_or_else(|| Error::UnknownNode {
                    element: e,
                    end: End::A,
                    name: element.a.clone(),
                })?;
            let b = match &element.b {
                Some(name) => {
                    seen.get(name.as_str())
                        .copied()
                        .ok_or_else(|| Error::UnknownNode {
                            element: e,
                            end: End::B,
                            name: name.clone(),
                        })?
                }
                None => ground,
            };
            if a == b {
                return Err(Error::SelfLoop {
                    element: e,
                    node: a,
                });
            }
            let kind = usize::from(matches!(element.kind, Kind::Capacitance(_)));
            values.entry((a.min(b), a.max(b))).or_default()[kind].push(value);
        }
        let mut branches = Vec::with_capacity(values.len());
        for ((a, b), mut lists) in values {
            let mut total = [0.0f64; 2];
            for (total, list) in total.iter_mut().zip(&mut lists) {
                list.sort_by(f64::total_cmp);
                for value in list {
                    *total += *value;
                }
            }
            if !(total[0].is_finite() && total[1].is_finite()) {
                let value = if total[0].is_finite() {
                    total[1]
                } else {
                    total[0]
                };
                return Err(Error::Overflow { node: a, value });
            }
            branches.push(Branch {
                a,
                b,
                g: total[0],
                c: total[1],
            });
        }
        Ok(Self { nodes, branches })
    }

    /// The nodes, in the order they were given.
    pub fn nodes(&self) -> &[Node] {
        &self.nodes
    }

    /// The elements of the network, one per conductance and per capacitance
    /// of a branch: by branch, and a conductance before a capacitance.
    pub fn elements(&self) -> Vec<Element> {
        let mut elements = Vec::with_capacity(self.element_count());
        for branch in &self.branches {
            let a = &self.nodes[branch.a].name;
            let b = (branch.b < self.nodes.len()).then(|| self.nodes[branch.b].name.clone());
            for kind in [Kind::Conductance(branch.g), Kind::Capacitance(branch.c)] {
                if kind.value() > 0.0 {
                    elements.push(Element {
                        a: a.clone(),
                        b: b.clone(),
                        kind,
                    });
                }
            }
        }
        elements
    }

    /// The number of elements of the network.
    fn element_count(&self) -> usize {
        self.branches
            .iter()
            .map(|branch| usize::from(branch.g > 0.0) + usize::from(branch.c > 0.0))
            .sum()
    }

    /// Reduces the network with a time-constant threshold of `threshold_s`
    /// seconds. One at a time, each node that is not kept and whose time
    /// constant (1) is below the threshold is eliminated by (2) and (3),
    /// until none is left; see [the order](self#order). The threshold must
    /// be finite and non-negative.
    pub fn reduce(&self, threshold_s: f64) -> Result<Reduction, Error> {
        if !(threshold_s.is_finite() && threshold_s >= 0.0) {
            return Err(Error::InvalidThreshold(threshold_s));
        }
        let n = self.nodes.len();
        let mut alive = vec![true; n];
        let mut neighbours: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n + 1];
        let mut branches: BTreeMap<(usize, usize), (f64, f64)> = BTreeMap::new();
        for branch in &self.branches {
            branches.insert((branch.a, branch.b), (branch.g, branch.c));
            neighbours[branch.a].insert(branch.b);
            neighbours[branch.b].insert(branch.a);
        }
        let mut eliminated = Vec::new();
        while let Some(next) = quickest(&self.nodes, &alive, &neighbours, &branches, threshold_s)? {
            eliminate(next.node, &mut neighbours, &mut branches)?;
            alive[next.node] = false;
            eliminated.push(next);
        }
        let nodes: Vec<Node> = self
            .nodes
            .iter()
            .zip(&alive)
            .filter(|(_, &alive)| alive)
            .map(|(node, _)| node.clone())
            .collect();
        let mut new_index = vec![0; n + 1];
        let mut next = 0;
        for old in 0..n {
            if alive[old] {
                new_index[old] = next;
                next += 1;
            }
        }
        new_index[n] = next;
        let branches = branches
            .iter()
            .map(|(&(a, b), &(g, c))| Branch {
                a: new_index[a],
                b: new_index[b],
                g,
                c,
            })
            .collect();
        let network = Self { nodes, branches };
        let report = Report {
            threshold_s,
            nodes_before: n,
            nodes_after: network.nodes.len(),
            elements_before: self.element_count(),
            elements_after: network.element_count(),
            eliminated,
        };
        Ok(Reduction { network, report })
    }
}

/// The sums of the conductance and of the capacitance over the branches at
/// node `k`.
fn total(
    k: usize,
    neighbours: &[BTreeSet<usize>],
    branches: &BTreeMap<(usize, usize), (f64, f64)>,
) -> (f64, f64) {
    let mut total = (0.0, 0.0);
    for &i in &neighbours[k] {
        let (g, c) = branches[&(k.min(i), k.max(i))];
        total.0 += g;
        total.1 += c;
    }
    total
}

/// The node to eliminate next: of the nodes that are alive, not kept and
/// quick, the one with the smallest time constant, the first in the order
/// of `nodes` among equals; `None` when there is none.
fn quickest(
    nodes: &[Node],
    alive: &[bool],
    neighbours: &[BTreeSet<usize>],
    branches: &BTreeMap<(usize, usize), (f64, f64)>,
    threshold_s: f64,
) -> Result<Option<Eliminated>, Error> {
    let mut quickest: Option<Eliminated> = None;
    for (k, node) in nodes.iter().enumerate() {
        if node.keep || !alive[k] {
            continue;
        }
        let (g, c) = total(k, neighbours, branches);
        if !(g.is_finite() && c.is_finite()) {
            let value = if g.is_finite() { c } else { g };
            return Err(Error::Overflow { node: k, value });
        }
        if g > 0.0 {
            let time_constant_s = c / g;
            if time_constant_s < threshold_s
                && quickest.is_none_or(|e| time_constant_s < e.time_constant_s)
            {
                quickest = Some(Eliminated {
                    node: k,
                    time_constant_s,
                });
            }
        }
    }
    Ok(quickest)
}

/// Eliminates the node `k`: adds (2) and (3) to the branch of every pair of
/// its neighbours, then removes `k` and its branches.
fn eliminate(
    k: usize,
    neighbours: &mut [BTreeSet<usize>],
    branches: &mut BTreeMap<(usize, usize), (f64, f64)>,
) -> Result<(), Error> {
    let incident: Vec<(usize, f64, f64)> = neighbours[k]
        .iter()
        .map(|&i| {
            let (g, c) = branches[&(k.min(i), k.max(i))];
            (i, g, c)
        })
        .collect();
    let (total_g, _) = total(k, neighbours, branches);
    for (p, &(i, gi, ci)) in incident.iter().enumerate() {
        for &(j, gj, cj) in &incident[p + 1..] {
            let dg = gi / total_g * gj;
            let dc = gi / total_g * cj + gj / total_g * ci;
            if dg == 0.0 && dc == 0.0 {
                continue;
            }
            let branch = branches.entry((i.min(j), i.max(j))).or_insert((0.0, 0.0));
            branch.0 += dg;
            branch.1 += dc;
            if !(branch.0.is_finite() && branch.1.is_finite()) {
                let value = if branch.0.is_finite() {
                    branch.1
                } else {
                    branch.0
                };
                return Err(Error::Overflow { node: k, value });
            }
            neighbours[i].insert(j);
            neighbours[j].insert(i);
        }
    }
    for &(i, _, _) in &incident {
        branches.remove(&(k.min(i), k.max(i)));
        neighbours[i].remove(&k);
    }
    neighbours[k].clear();
    Ok(())
}
