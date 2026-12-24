//! The checks of the invariants of a `pex::reduce::Network` shared by the
//! acceptance tests `pex/tests/rc.rs` and `pex/tests/reduce.rs`, which
//! declare it by path.
//!
//! Every matrix here is built from the elements of a network by this
//! file's own code, independently of the extraction and of the reduction,
//! and [`check_invariants`] hands it to `pex::verify` within tolerances
//! the caller chooses.

use pex::reduce::{Kind, Network};
use pex::verify;

pub fn index(network: &Network, name: &str) -> usize {
    network
        .nodes()
        .iter()
        .position(|node| node.name == name)
        .unwrap_or_else(|| panic!("no node {name}"))
}

/// The full nodal conductance matrix of `network`, with ground as the last
/// node.
pub fn conductance(network: &Network) -> Vec<Vec<f64>> {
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
pub fn capacitance(network: &Network) -> Vec<Vec<f64>> {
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

/// Checks a network against the invariants: every element is non-negative,
/// its full nodal conductance matrix passes [`verify::conductance`] within
/// `g_tol` siemens and its Maxwell capacitance matrix
/// [`verify::capacitance`] within `c_tol` farads.
pub fn check_invariants(network: &Network, g_tol: f64, c_tol: f64) {
    assert!(
        network.elements().iter().all(|e| e.kind.value() >= 0.0),
        "negative element"
    );
    verify::conductance(&conductance(network), g_tol).unwrap();
    verify::capacitance(&capacitance(network), c_tol).unwrap();
}
