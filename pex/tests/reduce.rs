//! Acceptance tests for `pex::reduce`, the TICER reduction of an explicit
//! RC network.
//!
//! Conductances are in siemens, capacitances in farads, resistances in ohms
//! and time constants in seconds. Every matrix here is built from the
//! elements of a network by this file's own code, independently of the
//! reduction.

use std::fmt::Write as _;
use std::fs;
use std::ops::{Add, Div, Mul, Sub};
use std::path::Path;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use pex::reduce::{Element, Eliminated, End, Error, Kind, Network, Node};
use pex::verify;

const TAU: f64 = std::f64::consts::TAU;

const FF: f64 = 1e-15;

/// A conductance of `siemens` between the nodes `a` and `b`.
fn g(a: &str, b: &str, siemens: f64) -> Element {
    Element::conductance(a, Some(b), siemens)
}

/// A conductance of `siemens` from the node `a` to ground.
fn gg(a: &str, siemens: f64) -> Element {
    Element::conductance(a, None, siemens)
}

/// A capacitance of `farads` between the nodes `a` and `b`.
fn c(a: &str, b: &str, farads: f64) -> Element {
    Element::capacitance(a, Some(b), farads)
}

/// A capacitance of `farads` from the node `a` to ground.
fn cg(a: &str, farads: f64) -> Element {
    Element::capacitance(a, None, farads)
}

fn index(network: &Network, name: &str) -> usize {
    network
        .nodes()
        .iter()
        .position(|node| node.name == name)
        .unwrap_or_else(|| panic!("no node {name}"))
}

fn node_names(network: &Network) -> Vec<&str> {
    network
        .nodes()
        .iter()
        .map(|node| node.name.as_str())
        .collect()
}

/// The value of the conductance, or of the capacitance, between the nodes
/// `a` and `b`, or between `a` and ground when `b` is `None`.
fn value(network: &Network, a: &str, b: Option<&str>, conductance: bool) -> Option<f64> {
    network
        .elements()
        .iter()
        .find(|element| {
            let same_kind = matches!(
                (conductance, element.kind),
                (true, Kind::Conductance(_)) | (false, Kind::Capacitance(_))
            );
            let other = element.b.as_deref();
            let ends = match (other, b) {
                (Some(x), Some(y)) => (element.a == a && x == y) || (element.a == y && x == a),
                (None, None) => element.a == a,
                _ => false,
            };
            same_kind && ends
        })
        .map(|element| element.kind.value())
}

fn close(actual: f64, expected: f64, tolerance: f64) -> bool {
    (actual - expected).abs() <= tolerance
}

/// The full nodal conductance matrix of `network`, with ground as the last
/// node.
fn conductance(network: &Network) -> Vec<Vec<f64>> {
    let n = network.nodes().len();
    let mut matrix = vec![vec![0.0; n + 1]; n + 1];
    for element in network.elements() {
        let Kind::Conductance(g) = element.kind else {
            continue;
        };
        let a = index(network, &element.a);
        let b = element.b.as_deref().map_or(n, |name| index(network, name));
        matrix[a][a] += g;
        matrix[b][b] += g;
        matrix[a][b] -= g;
        matrix[b][a] -= g;
    }
    matrix
}

/// The Maxwell capacitance matrix of `network` with ground omitted.
fn capacitance(network: &Network) -> Vec<Vec<f64>> {
    let n = network.nodes().len();
    let mut matrix = vec![vec![0.0; n]; n];
    for element in network.elements() {
        let Kind::Capacitance(c) = element.kind else {
            continue;
        };
        let a = index(network, &element.a);
        matrix[a][a] += c;
        if let Some(name) = &element.b {
            let b = index(network, name);
            matrix[b][b] += c;
            matrix[a][b] -= c;
            matrix[b][a] -= c;
        }
    }
    matrix
}

/// The capacitance from every node to ground, added over the network.
fn ground_capacitance(network: &Network) -> f64 {
    network
        .elements()
        .iter()
        .filter(|element| element.b.is_none())
        .filter_map(|element| match element.kind {
            Kind::Capacitance(c) => Some(c),
            Kind::Conductance(_) => None,
        })
        .sum()
}

/// Checks a network against the invariants: every element is
/// non-negative, its full nodal conductance matrix passes
/// [`verify::conductance`] within `g_tol` siemens and its Maxwell
/// capacitance matrix [`verify::capacitance`] within `c_tol` farads.
fn check_invariants(network: &Network, g_tol: f64, c_tol: f64) {
    assert!(
        network.elements().iter().all(|e| e.kind.value() >= 0.0),
        "negative element"
    );
    verify::conductance(&conductance(network), g_tol).unwrap();
    verify::capacitance(&capacitance(network), c_tol).unwrap();
}

/// Solves `a x = b` by Gauss elimination with partial pivoting.
fn solve(a: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let mut a = a.to_vec();
    let mut x = b.to_vec();
    for k in 0..n {
        let p = (k..n)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .unwrap();
        assert!(a[p][k].abs() > 0.0, "singular matrix {a:?}");
        a.swap(k, p);
        x.swap(k, p);
        for i in k + 1..n {
            let f = a[i][k] / a[k][k];
            for j in k..n {
                a[i][j] -= f * a[k][j];
            }
            x[i] -= f * x[k];
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            x[i] -= a[i][j] * x[j];
        }
        x[i] /= a[i][i];
    }
    x
}

/// A complex number in binary64 parts.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    const ZERO: Self = Self { re: 0.0, im: 0.0 };

    fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    fn scale(self, factor: f64) -> Self {
        Self::new(self.re * factor, self.im * factor)
    }
}

impl Add for Complex {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl Sub for Complex {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl Mul for Complex {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl Div for Complex {
    type Output = Self;

    fn div(self, rhs: Self) -> Self {
        let d = rhs.re * rhs.re + rhs.im * rhs.im;
        Self::new(
            (self.re * rhs.re + self.im * rhs.im) / d,
            (self.im * rhs.re - self.re * rhs.im) / d,
        )
    }
}

/// Solves `a x = b` over the complex numbers by Gauss elimination with
/// partial pivoting.
fn csolve(a: &[Vec<Complex>], b: &[Complex]) -> Vec<Complex> {
    let n = b.len();
    let mut a = a.to_vec();
    let mut x = b.to_vec();
    for k in 0..n {
        let p = (k..n)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .unwrap();
        assert!(a[p][k].abs() > 0.0, "singular matrix");
        a.swap(k, p);
        x.swap(k, p);
        for i in k + 1..n {
            let f = a[i][k] / a[k][k];
            for j in k..n {
                a[i][j] = a[i][j] - a[k][j] * f;
            }
            x[i] = x[i] - x[k] * f;
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            x[i] = x[i] - a[i][j] * x[j];
        }
        x[i] = x[i] / a[i][i];
    }
    x
}

/// The currents entering the ports of `network`, by node index, when they
/// are held at `volts` at the complex frequency `s` and every other node
/// floats.
fn port_currents(network: &Network, ports: &[usize], volts: &[f64], s: Complex) -> Vec<Complex> {
    let g = conductance(network);
    let c = capacitance(network);
    let n = network.nodes().len();
    let y: Vec<Vec<Complex>> = g
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .map(|(j, &gij)| {
                    let cij = if i < n && j < n { c[i][j] } else { 0.0 };
                    Complex::new(gij, 0.0) + s.scale(cij)
                })
                .collect()
        })
        .collect();
    let unknowns: Vec<usize> = (0..n).filter(|i| !ports.contains(i)).collect();
    let m = unknowns.len();
    let mut a = vec![vec![Complex::ZERO; m]; m];
    let mut rhs = vec![Complex::ZERO; m];
    for (r, &i) in unknowns.iter().enumerate() {
        for (col, &j) in unknowns.iter().enumerate() {
            a[r][col] = y[i][j];
        }
        for (p, &v) in volts.iter().enumerate() {
            rhs[r] = rhs[r] - y[i][ports[p]].scale(v);
        }
    }
    let x = csolve(&a, &rhs);
    ports
        .iter()
        .map(|&p| {
            let mut current = Complex::ZERO;
            for (col, &j) in unknowns.iter().enumerate() {
                current = current + y[p][j] * x[col];
            }
            for (q, &v) in volts.iter().enumerate() {
                current = current + y[p][ports[q]].scale(v);
            }
            current
        })
        .collect()
}

/// The Schur complement `G_kk - G_ke G_ee^-1 G_ek` of the full conductance
/// matrix `g`: the nodes `kept` remain, with ground among them, and every
/// other node is eliminated.
fn schur(g: &[Vec<f64>], kept: &[usize]) -> Vec<Vec<f64>> {
    let eliminated: Vec<usize> = (0..g.len()).filter(|i| !kept.contains(i)).collect();
    let gee: Vec<Vec<f64>> = eliminated
        .iter()
        .map(|&i| eliminated.iter().map(|&j| g[i][j]).collect())
        .collect();
    let solved: Vec<Vec<f64>> = kept
        .iter()
        .map(|&k| {
            let column: Vec<f64> = eliminated.iter().map(|&e| g[e][k]).collect();
            solve(&gee, &column)
        })
        .collect();
    kept.iter()
        .map(|&i| {
            kept.iter()
                .enumerate()
                .map(|(q, &k)| {
                    let product: f64 = eliminated
                        .iter()
                        .enumerate()
                        .map(|(e, _)| g[i][eliminated[e]] * solved[q][e])
                        .sum();
                    g[i][k] - product
                })
                .collect()
        })
        .collect()
}

/// The Elmore delay at every node of `network` for a voltage step at
/// `driver`, the first moment of the step response: `G_xx d = c`, where `c`
/// is the capacitance from each node to ground and to every node held at a
/// fixed potential.
fn elmore_delays(network: &Network, driver: usize) -> Vec<f64> {
    let g = conductance(network);
    let c = capacitance(network);
    let n = network.nodes().len();
    let unknowns: Vec<usize> = (0..n).filter(|&i| i != driver).collect();
    let a: Vec<Vec<f64>> = unknowns
        .iter()
        .map(|&i| unknowns.iter().map(|&j| g[i][j]).collect())
        .collect();
    let b: Vec<f64> = unknowns.iter().map(|&i| c[i].iter().sum()).collect();
    let x = solve(&a, &b);
    let mut delays = vec![0.0; n];
    for (&i, delay) in unknowns.iter().zip(x) {
        delays[i] = delay;
    }
    delays
}

/// `items` in the order of a deterministic shuffle.
fn shuffled<T>(mut items: Vec<T>) -> Vec<T> {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    for i in (1..items.len()).rev() {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        items.swap(i, (state >> 33) as usize % (i + 1));
    }
    items
}

/// The Elmore delay from the root to every node of a tree by the path
/// formula: each capacitor charges through the resistance common to its own
/// path from the root and the path of the observed node. Node `i` hangs
/// from `parent[i]` through `ohms[i]`, and the index of a parent is smaller
/// than that of its child.
fn path_delays(parent: &[Option<usize>], ohms: &[f64], farads: &[f64]) -> Vec<f64> {
    let n = parent.len();
    let mut depth = vec![0; n];
    let mut to_root = vec![0.0; n];
    for i in 0..n {
        if let Some(p) = parent[i] {
            depth[i] = depth[p] + 1;
            to_root[i] = to_root[p] + ohms[i];
        }
    }
    fn common(mut x: usize, mut y: usize, depth: &[usize], parent: &[Option<usize>]) -> usize {
        while depth[x] > depth[y] {
            x = parent[x].unwrap();
        }
        while depth[y] > depth[x] {
            y = parent[y].unwrap();
        }
        while x != y {
            x = parent[x].unwrap();
            y = parent[y].unwrap();
        }
        x
    }
    (0..n)
        .map(|x| {
            (0..n)
                .map(|y| farads[y] * to_root[common(x, y, &depth, parent)])
                .sum()
        })
        .collect()
}

/// The eight-segment, 50 ohm ladder: nine resistors from `in` through the
/// internal nodes `n1` to `n8` to `out`, a capacitor of `20 k` fF from
/// `n(k)` to ground and one of 100 fF from `out` to ground. Both ends are
/// kept, and the time constant of `n(k)` is `k / 2` ps before any
/// elimination.
fn eight_segment_ladder() -> Network {
    let mut nodes = vec![Node::kept("in")];
    let mut names = vec!["in".to_string()];
    for k in 1..=8 {
        nodes.push(Node::new(format!("n{k}")));
        names.push(format!("n{k}"));
    }
    nodes.push(Node::kept("out"));
    names.push("out".to_string());
    let mut elements = Vec::new();
    for pair in names.windows(2) {
        elements.push(g(&pair[0], &pair[1], 1.0 / 50.0));
    }
    for (k, name) in names.iter().enumerate().skip(1).take(8) {
        elements.push(cg(name, 20.0 * k as f64 * FF));
    }
    elements.push(cg("out", 100.0 * FF));
    Network::new(nodes, elements).unwrap()
}

/// Two four-segment, 50 ohm ladders side by side, an aggressor `a` and a
/// victim `v`: `a(k)` carries `20 k` fF and `v(k)` `15 k` fF to ground, both
/// far ends 50 fF, `a(k)` couples `v(k)` through 10 fF and `a(k)` couples
/// `v(k + 1)` through 4 fF. All four ends are kept.
fn coupled_pair() -> Network {
    let mut nodes = vec![Node::kept("ain")];
    let mut elements = Vec::new();
    let mut aggressor = vec!["ain".to_string()];
    let mut victim = vec!["vin".to_string()];
    nodes.push(Node::kept("vin"));
    for k in 1..=4 {
        nodes.push(Node::new(format!("a{k}")));
        aggressor.push(format!("a{k}"));
        nodes.push(Node::new(format!("v{k}")));
        victim.push(format!("v{k}"));
    }
    nodes.push(Node::kept("aout"));
    aggressor.push("aout".to_string());
    nodes.push(Node::kept("vout"));
    victim.push("vout".to_string());
    for (line, farads) in [(&aggressor, 20.0), (&victim, 15.0)] {
        for pair in line.windows(2) {
            elements.push(g(&pair[0], &pair[1], 1.0 / 50.0));
        }
        for (k, name) in line.iter().enumerate().skip(1).take(4) {
            elements.push(cg(name, farads * k as f64 * FF));
        }
        elements.push(cg(line.last().unwrap(), 50.0 * FF));
    }
    for k in 1..=4 {
        elements.push(c(&aggressor[k], &victim[k], 10.0 * FF));
    }
    for k in 1..4 {
        elements.push(c(&aggressor[k], &victim[k + 1], 4.0 * FF));
    }
    Network::new(nodes, elements).unwrap()
}

/// The frequency grid of the response checks: 1 MHz to 3.16 GHz, two
/// points per decade, `10^(6 + m/2)` hertz for `m` from 0 to 7.
fn frequency_grid() -> Vec<f64> {
    (0..=7).map(|m| 10f64.powf(6.0 + m as f64 / 2.0)).collect()
}

/// The error of `reduced` against `original` over `frequencies` in hertz:
/// at each frequency the ports, by name, are held at `volts`, and the error
/// is the largest absolute difference of a port current over the largest
/// absolute port current of the original. Returns the largest error of the
/// grid and the frequency it occurs at.
fn response_error(
    original: &Network,
    reduced: &Network,
    ports: &[&str],
    volts: &[f64],
    frequencies: &[f64],
) -> (f64, f64) {
    let original_ports: Vec<usize> = ports.iter().map(|name| index(original, name)).collect();
    let reduced_ports: Vec<usize> = ports.iter().map(|name| index(reduced, name)).collect();
    frequencies
        .iter()
        .map(|&f| {
            let s = Complex::new(0.0, TAU * f);
            let reference = port_currents(original, &original_ports, volts, s);
            let scale = reference.iter().fold(0.0f64, |m, i| m.max(i.abs()));
            let error = port_currents(reduced, &reduced_ports, volts, s)
                .iter()
                .zip(&reference)
                .fold(0.0f64, |m, (i, r)| m.max((*i - *r).abs()));
            assert!(scale > 0.0, "no port current at {f} Hz");
            (error / scale, f)
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
}

/// Whether `ngspice` can be started from `PATH`.
fn ngspice_on_path() -> bool {
    match Command::new("ngspice").arg("--version").output() {
        Ok(_) => true,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => false,
        Err(error) => panic!("cannot start ngspice: {error}"),
    }
}

/// A SPICE deck of `network`: a voltage source from each port to ground
/// holding it at its element of `volts`, every element as a resistor or a
/// capacitor card, and an AC analysis over the frequency grid of the
/// response checks, whose currents through the sources are written to
/// `raw`.
fn deck(network: &Network, ports: &[&str], volts: &[f64], raw: &Path) -> String {
    let mut deck = String::from("* pex::reduce acceptance test\n");
    for (p, (&port, &volt)) in ports.iter().zip(volts).enumerate() {
        writeln!(deck, "Vp{p} {port} 0 DC 0 AC {volt} 0").unwrap();
    }
    for (i, element) in network.elements().iter().enumerate() {
        let b = element.b.as_deref().unwrap_or("0");
        match element.kind {
            Kind::Conductance(g) => writeln!(deck, "R{i} {} {b} {}", element.a, 1.0 / g).unwrap(),
            Kind::Capacitance(c) => writeln!(deck, "C{i} {} {b} {c}", element.a).unwrap(),
        }
    }
    let grid = frequency_grid();
    write!(
        deck,
        ".ac dec 2 {} {}\n.control\nrun\nset filetype=ascii\nwrite {}",
        grid[0],
        grid[grid.len() - 1],
        raw.display()
    )
    .unwrap();
    for p in 0..ports.len() {
        write!(deck, " i(vp{p})").unwrap();
    }
    deck.push_str("\n.endc\n.end\n");
    deck
}

/// The AC analysis ngspice ran on the deck of `network`: for each frequency
/// in hertz, the current entering each port in the order of `ports`.
fn ngspice_ac(network: &Network, ports: &[&str], volts: &[f64]) -> Vec<(f64, Vec<Complex>)> {
    static RUN: AtomicUsize = AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!(
        "pex-reduce-ngspice-{}-{}",
        std::process::id(),
        RUN.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir_all(&dir).unwrap();
    let raw = dir.join("ac.raw");
    let path = dir.join("deck.cir");
    fs::write(&path, deck(network, ports, volts, &raw)).unwrap();
    let output = Command::new("ngspice")
        .arg("-b")
        .arg(&path)
        .current_dir(&dir)
        .output()
        .unwrap();
    let text = fs::read_to_string(&raw);
    fs::remove_dir_all(&dir).unwrap();
    let text = text.unwrap_or_else(|error| {
        panic!(
            "ngspice wrote no AC analysis ({error}), exit status {}:\n{}{}",
            output.status,
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        )
    });
    assert!(text.contains("Flags: complex\n"), "{text}");
    let header = text
        .split_once("Variables:\n")
        .expect("no Variables section")
        .1;
    let count = header
        .split_once("\nValues:\n")
        .expect("no Values section")
        .0
        .lines()
        .filter(|line| !line.trim().is_empty())
        .count();
    // Each point is its index and then one value per variable, every
    // value a pair `real,imaginary` without a space.
    let tokens: Vec<&str> = text
        .split_once("Values:\n")
        .unwrap()
        .1
        .split_whitespace()
        .collect();
    let pair = |token: &str| {
        let (re, im) = token
            .split_once(',')
            .unwrap_or_else(|| panic!("no pair in {token:?}"));
        Complex::new(re.parse().unwrap(), im.parse().unwrap())
    };
    assert_eq!(tokens.len() % (count + 1), 0, "{text}");
    let points: Vec<(f64, Vec<Complex>)> = tokens
        .chunks(count + 1)
        .map(|point| {
            let frequency = pair(point[1]).re;
            // ngspice reports the current through a source from its
            // positive to its negative node, so the current entering the
            // port is its negative.
            let currents = (0..ports.len())
                .map(|p| pair(point[2 + p]).scale(-1.0))
                .collect();
            (frequency, currents)
        })
        .collect();
    assert_eq!(points.len(), frequency_grid().len(), "{text}");
    points
}

#[test]
fn invalid_networks_and_thresholds_are_refused() {
    assert_eq!(
        Network::new(vec![Node::new("a"), Node::new(" \t")], vec![]).unwrap_err(),
        Error::BlankNodeName(1)
    );
    assert_eq!(
        Network::new(
            vec![Node::new("a"), Node::kept("b"), Node::new("a")],
            vec![]
        )
        .unwrap_err(),
        Error::DuplicateNode { index: 2, first: 0 }
    );
    let nodes = vec![Node::kept("a"), Node::new("b")];
    for (element, expected) in [
        (
            g("x", "b", 1.0),
            Error::UnknownNode {
                element: 0,
                end: End::A,
                name: "x".into(),
            },
        ),
        (
            g("a", "y", 1.0),
            Error::UnknownNode {
                element: 0,
                end: End::B,
                name: "y".into(),
            },
        ),
        (
            Element::capacitance("b", Some("b"), 1.0),
            Error::SelfLoop {
                element: 0,
                node: 1,
            },
        ),
    ] {
        assert_eq!(
            Network::new(nodes.clone(), vec![element]).unwrap_err(),
            expected
        );
    }
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        for (element, conductance) in [(g("a", "b", bad), true), (cg("b", bad), false)] {
            match Network::new(nodes.clone(), vec![element]).unwrap_err() {
                Error::InvalidValue { element: 0, kind } => {
                    assert_eq!(matches!(kind, Kind::Conductance(_)), conductance);
                    let value = kind.value();
                    assert!(value == bad || (bad.is_nan() && value.is_nan()), "{value}");
                }
                error => panic!("{error:?}"),
            }
        }
    }
    // The second element is the first fault: the first is well formed.
    assert_eq!(
        Network::new(
            nodes.clone(),
            vec![g("a", "b", 1.0), Element::capacitance("a", None, 0.0)]
        )
        .unwrap_err(),
        Error::InvalidValue {
            element: 1,
            kind: Kind::Capacitance(0.0)
        }
    );
    // Two parallel conductances whose sum exceeds the floating-point range.
    assert_eq!(
        Network::new(
            nodes.clone(),
            vec![g("a", "b", 1.5e308), g("b", "a", 1.5e308)]
        )
        .unwrap_err(),
        Error::Overflow {
            node: 0,
            value: f64::INFINITY
        }
    );
    let network = Network::new(nodes, vec![g("a", "b", 1.0)]).unwrap();
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        match network.reduce(bad).unwrap_err() {
            Error::InvalidThreshold(threshold) => {
                assert!(threshold == bad || (bad.is_nan() && threshold.is_nan()));
            }
            error => panic!("{error:?}"),
        }
    }
    let message = Error::UnknownNode {
        element: 3,
        end: End::B,
        name: "x".into(),
    }
    .to_string();
    assert!(
        message.contains('3') && message.contains('b') && message.contains('x'),
        "{message}"
    );
    let message = Error::InvalidThreshold(f64::NAN).to_string();
    assert!(message.contains("threshold"), "{message}");
}

#[test]
fn parallel_elements_are_summed_in_a_canonical_order() {
    let half_ulp = 2.0f64.powi(-53);
    let nodes = vec![
        Node::kept("a"),
        Node::kept("b"),
        Node::new("c"),
        Node::new("d"),
    ];
    // The three conductances between `a` and `c` sum to `1 + 2^-52` in
    // ascending order and to `1` in the order given here.
    let elements = vec![
        g("a", "b", 1e-3),
        Element::conductance("b", Some("a"), 3e-4),
        g("a", "c", 1.0),
        g("c", "a", half_ulp),
        g("a", "c", half_ulp),
        c("c", "d", FF),
        c("d", "c", 2.0 * FF),
    ];
    let network = Network::new(nodes.clone(), elements.clone()).unwrap();
    assert_eq!(
        node_names(&network),
        ["a", "b", "c", "d"],
        "nodes keep the input order"
    );
    let expected = [
        g("a", "b", 1.3e-3),
        g("a", "c", 1.0 + 2.0 * half_ulp),
        c("c", "d", 3.0 * FF),
    ];
    assert_eq!(
        network.elements(),
        expected,
        "sorted by node, lower node first"
    );
    let shuffled = Network::new(nodes, shuffled(elements)).unwrap();
    assert_eq!(shuffled, network);
    for threshold in [0.0, 1e-9, 1.0] {
        assert_eq!(
            shuffled.reduce(threshold).unwrap(),
            network.reduce(threshold).unwrap()
        );
    }
}

#[test]
fn zero_threshold_changes_nothing() {
    // A node without capacitance has a zero time constant, which is not
    // below a threshold of zero.
    let network = Network::new(
        vec![Node::kept("p"), Node::new("q"), Node::new("r")],
        vec![g("p", "q", 1.0), g("q", "r", 1.0), cg("p", FF)],
    )
    .unwrap();
    let reduction = network.reduce(0.0).unwrap();
    assert_eq!(reduction.network, network);
    assert_eq!(reduction.report.threshold_s, 0.0);
    assert!(
        reduction.report.eliminated.is_empty(),
        "{:?}",
        reduction.report
    );
    assert_eq!(reduction.report.largest_eliminated_s(), None);
    assert_eq!(
        (
            reduction.report.nodes_before,
            reduction.report.nodes_after,
            reduction.report.elements_before,
            reduction.report.elements_after
        ),
        (3, 3, 3, 3)
    );
    let empty = Network::new(vec![], vec![]).unwrap();
    let reduction = empty.reduce(1.0).unwrap();
    assert_eq!(reduction.network, empty);
    assert_eq!(reduction.report.nodes_after, 0);
    assert_eq!(reduction.report.elements_after, 0);
}

#[test]
fn eliminating_a_node_applies_the_branch_rules() {
    // Node k has conductances 1, 3 and 4 S to a, b and ground and
    // capacitances 1, 2 and 1 F to a, c and ground: G = 8 S, C = 4 F and
    // tau = 0.5 s. a is a resistive neighbour with a parallel capacitance
    // and c a neighbour by capacitance alone.
    let network = Network::new(
        vec![
            Node::new("k"),
            Node::kept("a"),
            Node::kept("b"),
            Node::kept("c"),
        ],
        vec![
            g("k", "a", 1.0),
            g("k", "b", 3.0),
            gg("k", 4.0),
            c("k", "a", 1.0),
            c("k", "c", 2.0),
            cg("k", 1.0),
            g("a", "b", 10.0),
            c("a", "c", 0.5),
            cg("b", 1.0),
        ],
    )
    .unwrap();
    let reduction = network.reduce(0.75).unwrap();
    assert_eq!(
        reduction.report.eliminated,
        vec![Eliminated {
            node: 0,
            time_constant_s: 0.5
        }]
    );
    assert_eq!(reduction.report.largest_eliminated_s(), Some(0.5));
    assert_eq!(node_names(&reduction.network), ["a", "b", "c"]);
    assert_eq!(
        (
            reduction.report.nodes_before,
            reduction.report.nodes_after,
            reduction.report.elements_before,
            reduction.report.elements_after
        ),
        (4, 3, 9, 9)
    );
    // dg_ij = g_i g_j / G and dc_ij = (g_i c_j + g_j c_i) / G: the
    // binary-exact values leave no rounding.
    for (a, b, is_conductance, expected) in [
        ("a", Some("b"), true, 10.375),
        ("a", Some("b"), false, 0.375),
        ("a", None, true, 0.5),
        ("a", None, false, 0.625),
        ("b", None, true, 1.5),
        ("b", None, false, 1.375),
        ("a", Some("c"), false, 0.75),
        ("b", Some("c"), false, 0.75),
        ("c", None, false, 1.0),
    ] {
        let actual = value(&reduction.network, a, b, is_conductance)
            .unwrap_or_else(|| panic!("no element between {a} and {b:?}"));
        assert!(
            close(actual, expected, 0.0),
            "{a} {b:?}: {actual} != {expected}"
        );
    }
    assert_eq!(reduction.network.elements().len(), 9);

    // A leaf whose only neighbour is its sole retained neighbour loses the
    // conductance and the parallel capacitance to it: a capacitance between
    // nodes that share a potential carries no charge.
    let network = Network::new(
        vec![Node::new("l"), Node::kept("p")],
        vec![g("l", "p", 1.0), c("l", "p", 1.0)],
    )
    .unwrap();
    let reduction = network.reduce(2.0).unwrap();
    assert_eq!(node_names(&reduction.network), ["p"]);
    assert!(reduction.network.elements().is_empty());
    assert_eq!(reduction.report.largest_eliminated_s(), Some(1.0));

    // A leaf above ground keeps its ground capacitance on its neighbour.
    let network = Network::new(
        vec![Node::new("l"), Node::kept("p")],
        vec![gg("l", 1.0), cg("l", 1.0), g("l", "p", 2.0)],
    )
    .unwrap();
    let reduction = network.reduce(1.0).unwrap();
    assert_eq!(node_names(&reduction.network), ["p"]);
    assert!(close(
        value(&reduction.network, "p", None, true).unwrap(),
        2.0 / 3.0,
        1e-15
    ));
    assert!(close(
        value(&reduction.network, "p", None, false).unwrap(),
        2.0 / 3.0,
        1e-15
    ));
    assert_eq!(reduction.network.elements().len(), 2);
    let largest = reduction.report.largest_eliminated_s().unwrap();
    assert!(close(largest, 1.0 / 3.0, 1e-15));

    // A leaf above ground alone has no pair of neighbours to feed.
    let network = Network::new(
        vec![Node::new("l"), Node::kept("p")],
        vec![gg("l", 1.0), cg("l", 1.0)],
    )
    .unwrap();
    let reduction = network.reduce(2.0).unwrap();
    assert_eq!(node_names(&reduction.network), ["p"]);
    assert!(reduction.network.elements().is_empty());
}

#[test]
fn the_quickest_node_goes_first_and_time_constants_are_formed_again() {
    // n1 and n2 both start at 0.5 s; n1 comes first in `nodes`. Its
    // capacitance moves to n2, whose time constant becomes 2 s, above the
    // threshold, although it was below it before.
    let network = Network::new(
        vec![Node::kept("p"), Node::new("n1"), Node::new("n2")],
        vec![
            g("p", "n1", 1.0),
            g("n1", "n2", 1.0),
            cg("n1", 1.0),
            cg("n2", 0.5),
        ],
    )
    .unwrap();
    let reduction = network.reduce(0.75).unwrap();
    assert_eq!(
        reduction.report.eliminated,
        vec![Eliminated {
            node: 1,
            time_constant_s: 0.5
        }]
    );
    assert_eq!(node_names(&reduction.network), ["p", "n2"]);
    assert_eq!(value(&reduction.network, "p", Some("n2"), true), Some(0.5));
    assert_eq!(value(&reduction.network, "p", None, false), Some(0.5));
    assert_eq!(value(&reduction.network, "n2", None, false), Some(1.0));
    assert_eq!(reduction.network.elements().len(), 3);

    // Equal time constants on independent leaves are taken in node order.
    let network = Network::new(
        vec![Node::kept("p"), Node::new("l2"), Node::new("l1")],
        vec![
            g("p", "l2", 1.0),
            cg("l2", 1.0),
            g("p", "l1", 1.0),
            cg("l1", 1.0),
        ],
    )
    .unwrap();
    let reduction = network.reduce(2.0).unwrap();
    assert_eq!(
        reduction.report.eliminated,
        vec![
            Eliminated {
                node: 1,
                time_constant_s: 1.0
            },
            Eliminated {
                node: 2,
                time_constant_s: 1.0
            }
        ]
    );
    assert_eq!(node_names(&reduction.network), ["p"]);
    assert_eq!(value(&reduction.network, "p", None, false), Some(2.0));
    assert_eq!(reduction.network.elements().len(), 1);
}

#[test]
fn ports_are_never_eliminated_and_the_port_conductance_is_the_schur_complement() {
    // A four by four grid: the corners are kept, every other node is
    // internal and has a ground capacitance, two of them a conductance to
    // ground and some pairs a coupling capacitance. The internal block of
    // the conductance matrix is diagonally dominant with connections to the
    // kept nodes, hence invertible.
    let names: Vec<String> = (0..16).map(|i| format!("r{}c{}", i / 4, i % 4)).collect();
    let nodes: Vec<Node> = names
        .iter()
        .enumerate()
        .map(|(i, name)| {
            if matches!(i, 0 | 3 | 12 | 15) {
                Node::kept(name)
            } else {
                Node::new(name)
            }
        })
        .collect();
    let mut elements = Vec::new();
    for i in 0..16 {
        let (r, col) = (i / 4, i % 4);
        if col < 3 {
            elements.push(g(&names[i], &names[i + 1], 1e-3 * (1.0 + 0.1 * i as f64)));
        }
        if r < 3 {
            elements.push(g(&names[i], &names[i + 4], 1e-3 * (1.0 + 0.07 * i as f64)));
        }
        if matches!(i, 5 | 10) {
            elements.push(gg(&names[i], 2e-3));
        }
        elements.push(cg(&names[i], 1e-13 * (1.0 + 0.01 * i as f64)));
        if col < 3 && i % 3 == 0 {
            elements.push(c(&names[i], &names[i + 1], 1e-14));
        }
    }
    let network = Network::new(nodes, elements).unwrap();
    let reduction = network.reduce(1e30).unwrap();
    assert_eq!(
        reduction.report.eliminated.len(),
        12,
        "{:?}",
        reduction.report
    );
    assert_eq!(
        node_names(&reduction.network),
        ["r0c0", "r0c3", "r3c0", "r3c3"]
    );

    // The conductances are of order 1e-3 S and the capacitances of 1e-13 F;
    // the tolerances of the invariant checks are absolute against that
    // scale, and the reduced Laplacian must equal the Schur complement
    // within 1e-12 of its largest entry.
    check_invariants(&network, 1e-15, 1e-25);
    check_invariants(&reduction.network, 1e-15, 1e-25);
    let original = conductance(&network);
    let reduced = conductance(&reduction.network);
    // Ground, the last node of the full matrix, stays with the corners.
    let expected = schur(&original, &[0, 3, 12, 15, 16]);
    let scale = expected
        .iter()
        .flatten()
        .fold(0.0f64, |m, x| m.max(x.abs()));
    let mut worst = 0.0f64;
    for (row, expected_row) in reduced.iter().zip(&expected) {
        for (&x, &y) in row.iter().zip(expected_row) {
            worst = worst.max((x - y).abs());
        }
    }
    eprintln!("Schur complement: largest absolute difference {worst:e} S of a scale {scale:e} S");
    assert!(
        worst <= 1e-12 * scale,
        "{worst:e} S against a scale of {scale:e} S"
    );
}

#[test]
fn elmore_delay_and_ground_capacitance_survive_on_a_grounded_tree() {
    // Fifteen nodes of a binary tree: node i hangs from (i - 1) / 2 through
    // 10 to 40 ohm and carries 10 to 58 fF to ground. The root n0 is the
    // driver; n5, an internal node, and the leaves n8, n11 and n13 are
    // kept, all observed at high impedance. Every capacitor goes to ground
    // and no conductance does, so the first moment of the step response is
    // an invariant of the reduction.
    const N: usize = 15;
    const KEPT: [usize; 5] = [0, 5, 8, 11, 13];
    let parent: Vec<Option<usize>> = (0..N).map(|i| i.checked_sub(1).map(|i| i / 2)).collect();
    let ohms: Vec<f64> = (0..N).map(|i| 10.0 + 3.0 * ((7 * i) % 11) as f64).collect();
    let farads: Vec<f64> = (0..N)
        .map(|i| (10.0 + 4.0 * ((5 * i) % 13) as f64) * FF)
        .collect();
    let names: Vec<String> = (0..N).map(|i| format!("n{i}")).collect();
    let nodes: Vec<Node> = names
        .iter()
        .enumerate()
        .map(|(i, name)| {
            if KEPT.contains(&i) {
                Node::kept(name)
            } else {
                Node::new(name)
            }
        })
        .collect();
    let mut elements = Vec::new();
    for i in 1..N {
        elements.push(g(&names[i], &names[parent[i].unwrap()], 1.0 / ohms[i]));
    }
    for i in 0..N {
        elements.push(cg(&names[i], farads[i]));
    }
    let network = Network::new(nodes, elements).unwrap();
    let reduction = network.reduce(0.5e-12).unwrap();
    check_invariants(&reduction.network, 1e-15, 1e-25);
    let eliminated = reduction.report.eliminated.len();
    assert!(
        eliminated > 0 && eliminated < N - KEPT.len(),
        "{:?}",
        reduction.report
    );
    assert!(reduction
        .report
        .eliminated
        .iter()
        .all(|e| !KEPT.contains(&e.node)));
    // The reduced network is still a resistive network with grounded
    // capacitors alone: nothing was coupled or grounded through a resistor.
    for element in reduction.network.elements() {
        match element.kind {
            Kind::Conductance(_) => assert!(element.b.is_some(), "{element:?}"),
            Kind::Capacitance(_) => assert!(element.b.is_none(), "{element:?}"),
        }
    }

    // The first moment of the step response at every kept node: from the
    // original network, from the reduced network, and by the path formula.
    let original = elmore_delays(&network, 0);
    let reduced = elmore_delays(&reduction.network, 0);
    let paths = path_delays(&parent, &ohms, &farads);
    for &kept in &KEPT[1..] {
        let j = index(&reduction.network, &names[kept]);
        eprintln!(
            "n{kept}: {:.6e} {:.6e} {:.6e} s",
            original[kept], reduced[j], paths[kept]
        );
        assert!(
            close(reduced[j], original[kept], 1e-12 * original[kept]),
            "n{kept}: {} s after, {} s before",
            reduced[j],
            original[kept]
        );
        assert!(
            close(original[kept], paths[kept], 1e-12 * paths[kept]),
            "n{kept}: {} s by matrices, {} s by paths",
            original[kept],
            paths[kept]
        );
    }
    let before = ground_capacitance(&network);
    let after = ground_capacitance(&reduction.network);
    assert_eq!(before, farads.iter().sum::<f64>());
    assert!(
        close(after, before, 1e-12 * before),
        "{after:e} F of {before:e} F"
    );
}

#[test]
fn ladder_response_error_falls_with_the_threshold() {
    // The eight-segment ladder: 50 ohm segments, 20 to 160 fF at the
    // internal nodes and 100 fF at the far end. `in` is held at 1 V and
    // `out` at 0 V, from 1 MHz to 3.16 GHz, two points per decade. The
    // thresholds 100, 30, 10, 2.75 and 1 ps eliminate 8, 7, 6, 3 and 1 of
    // the 8 internal nodes, and the error of the port currents falls with
    // each; at 1 ps it stays below 1e-2, and the largest error of every
    // reduction sits at 3.16 GHz.
    let network = eight_segment_ladder();
    let ports = ["in", "out"];
    let grid = frequency_grid();
    let mut previous = f64::INFINITY;
    for (threshold, eliminated) in [
        (1e-10, 8),
        (3e-11, 7),
        (1e-11, 6),
        (2.75e-12, 3),
        (1e-12, 1),
        (0.0, 0),
    ] {
        let reduction = network.reduce(threshold).unwrap();
        assert_eq!(
            reduction.report.eliminated.len(),
            eliminated,
            "threshold {threshold:e} s: {:?}",
            reduction.report.eliminated
        );
        check_invariants(&reduction.network, 1e-15, 1e-25);
        let (error, at) = response_error(&network, &reduction.network, &ports, &[1.0, 0.0], &grid);
        eprintln!("threshold {threshold:e} s: error {error:e} at {at:e} Hz");
        assert!(
            error < previous,
            "threshold {threshold:e} s: error {error:e}"
        );
        assert_eq!(at, grid[grid.len() - 1], "threshold {threshold:e} s");
        previous = error;
    }
    assert_eq!(
        previous, 0.0,
        "a zero threshold leaves the network as it is"
    );
    let smallest = network.reduce(1e-12).unwrap().network;
    let (error, _) = response_error(&network, &smallest, &ports, &[1.0, 0.0], &grid);
    assert!(error < 1e-2, "{error:e}");
    assert_eq!(
        network.reduce(2.75e-12).unwrap(),
        network.reduce(2.75e-12).unwrap(),
        "repeated runs give the same reduction"
    );
}

#[test]
fn coupled_pair_response_error_falls_with_the_threshold() {
    // The coupled pair: only `ain` is held at 1 V; `aout`, `vin` and `vout`
    // are held at 0 V, so the victim currents are its crosstalk. From
    // 1 MHz to 3.16 GHz, two points per decade, the thresholds 12, 8, 2.5,
    // 1.7 and 0.7 ps eliminate 8, 7, 4, 3 and 1 of the 8 internal nodes,
    // and the error of the port currents falls with each; at 0.7 ps it
    // stays below 2e-3, and the largest error of every reduction sits at
    // 3.16 GHz.
    let network = coupled_pair();
    let ports = ["ain", "aout", "vin", "vout"];
    let volts = [1.0, 0.0, 0.0, 0.0];
    let grid = frequency_grid();
    let mut previous = f64::INFINITY;
    for (threshold, eliminated) in [
        (1.2e-11, 8),
        (8e-12, 7),
        (2.5e-12, 4),
        (1.7e-12, 3),
        (7e-13, 1),
        (0.0, 0),
    ] {
        let reduction = network.reduce(threshold).unwrap();
        assert_eq!(
            reduction.report.eliminated.len(),
            eliminated,
            "threshold {threshold:e} s: {:?}",
            reduction.report.eliminated
        );
        check_invariants(&reduction.network, 1e-15, 1e-25);
        let (error, at) = response_error(&network, &reduction.network, &ports, &volts, &grid);
        eprintln!("threshold {threshold:e} s: error {error:e} at {at:e} Hz");
        assert!(
            error < previous,
            "threshold {threshold:e} s: error {error:e}"
        );
        assert_eq!(at, grid[grid.len() - 1], "threshold {threshold:e} s");
        previous = error;
    }
    assert_eq!(previous, 0.0);
    let smallest = network.reduce(7e-13).unwrap().network;
    let (error, _) = response_error(&network, &smallest, &ports, &volts, &grid);
    assert!(error < 2e-3, "{error:e}");
}

#[test]
fn ngspice_ac_agrees_with_the_in_test_solves() {
    // ngspice runs an AC analysis of the eight-segment ladder and of its
    // reduction at a threshold of 10 ps over the frequency grid of the
    // response checks, 1 MHz to 3.16 GHz; the port currents agree with the
    // complex nodal solves of this file within 1e-9 of the largest port
    // current at each frequency. Skipped without ngspice on `PATH`.
    if !ngspice_on_path() {
        eprintln!("skipped: ngspice is not on PATH");
        return;
    }
    let original = eight_segment_ladder();
    let reduced = original.reduce(1e-11).unwrap().network;
    let ports = ["in", "out"];
    for (label, network) in [("original", &original), ("reduced", &reduced)] {
        let indices: Vec<usize> = ports.iter().map(|name| index(network, name)).collect();
        for (frequency, currents) in ngspice_ac(network, &ports, &[1.0, 0.0]) {
            let expected = port_currents(
                network,
                &indices,
                &[1.0, 0.0],
                Complex::new(0.0, TAU * frequency),
            );
            let scale = expected.iter().fold(0.0f64, |m, i| m.max(i.abs()));
            let worst = currents
                .iter()
                .zip(&expected)
                .fold(0.0f64, |m, (i, r)| m.max((*i - *r).abs()))
                / scale;
            eprintln!("{label} at {frequency:e} Hz: {worst:e}");
            assert!(
                worst <= 1e-9,
                "{label} at {frequency:e} Hz: {currents:?} against {expected:?}"
            );
        }
    }
}

#[test]
fn nodes_without_conductance_and_disconnected_parts_are_retained() {
    // `p` is kept and reaches ground; `q` is quick and goes. `float` has a
    // capacitance and no conductance: its time constant is infinite. `u`
    // and `v` share no conductance with a kept node, `v` couples `p` by a
    // capacitance alone: `u` is quick and goes, and `v`, left without
    // conductance, stays with the capacitance of both.
    let network = Network::new(
        vec![
            Node::kept("p"),
            Node::new("q"),
            Node::new("float"),
            Node::new("u"),
            Node::new("v"),
        ],
        vec![
            gg("p", 1.0),
            g("p", "q", 1.0),
            cg("q", 1.0),
            cg("float", 2.0),
            g("u", "v", 1.0),
            cg("u", 1.0),
            cg("v", 4.0),
            c("v", "p", 0.5),
        ],
    )
    .unwrap();
    for threshold in [10.0, 1e30] {
        let reduction = network.reduce(threshold).unwrap();
        assert_eq!(
            node_names(&reduction.network),
            ["p", "float", "v"],
            "{threshold:e}"
        );
        assert_eq!(
            reduction
                .report
                .eliminated
                .iter()
                .map(|e| e.node)
                .collect::<Vec<_>>(),
            [1, 3],
            "{threshold:e}"
        );
        assert_eq!(value(&reduction.network, "p", None, true), Some(1.0));
        assert_eq!(value(&reduction.network, "p", None, false), Some(1.0));
        assert_eq!(value(&reduction.network, "float", None, false), Some(2.0));
        assert_eq!(value(&reduction.network, "v", None, false), Some(5.0));
        assert_eq!(value(&reduction.network, "v", Some("p"), false), Some(0.5));
        assert_eq!(reduction.network.elements().len(), 5);
        assert_eq!(reduction.report.nodes_after, 3);
        assert_eq!(reduction.report.largest_eliminated_s(), Some(1.0));
    }
}

#[test]
fn overflow_during_the_reduction_is_an_error() {
    // The total conductance at k exceeds the floating-point range.
    let network = Network::new(
        vec![Node::new("k"), Node::kept("a"), Node::kept("b")],
        vec![g("k", "a", 1.5e308), g("k", "b", 1.5e308)],
    )
    .unwrap();
    assert_eq!(
        network.reduce(1.0).unwrap_err(),
        Error::Overflow {
            node: 0,
            value: f64::INFINITY
        }
    );
    // Eliminating k gives half of its 1e308 F to a node that already holds
    // 1.7e308 F.
    let network = Network::new(
        vec![Node::new("k"), Node::kept("a"), Node::kept("b")],
        vec![
            g("k", "a", 1.0),
            g("k", "b", 1.0),
            cg("k", 1.0e308),
            cg("a", 1.7e308),
        ],
    )
    .unwrap();
    assert_eq!(
        network.reduce(1e308).unwrap_err(),
        Error::Overflow {
            node: 0,
            value: f64::INFINITY
        }
    );
    // The totals of a kept node are never formed: the conductance at `p`
    // would sum to an infinite value, and only `k` is weighed.
    let network = Network::new(
        vec![Node::kept("p"), Node::kept("q"), Node::new("k")],
        vec![
            g("p", "q", 1.5e308),
            gg("p", 1.5e308),
            g("k", "p", 1.0),
            cg("k", 1.0),
        ],
    )
    .unwrap();
    let reduction = network.reduce(10.0).unwrap();
    assert_eq!(node_names(&reduction.network), ["p", "q"]);
    assert_eq!(reduction.report.eliminated.len(), 1);
    assert_eq!(value(&reduction.network, "p", None, false), Some(1.0));
}
