//! The checks of the invariants of a `pex::reduce::Network` and the dense
//! linear solver shared by the acceptance tests `pex/tests/rc.rs`,
//! `pex/tests/reduce.rs` and `pex/tests/pipeline.rs`, which declare it by
//! path.
//!
//! Every matrix here is built from the elements of a network by this
//! file's own code, independently of the extraction and of the reduction,
//! and [`check_invariants`] hands it to `pex::verify` within tolerances
//! the caller chooses. The tests solve the systems they set up from those
//! matrices by [`solve_dense`], their own solver, so that their oracles
//! stay independent of the library.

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

/// Tolerances of [`check_invariants`] from the scale of `network`: its
/// largest element of each kind, times `1e-12`.
#[allow(dead_code)] // Not every crate that declares this module calls it.
pub fn check(network: &Network) {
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

/// Solves `a x = b` by Gauss elimination with partial pivoting.
pub fn solve_dense(a: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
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
        let (head, tail) = a.split_at_mut(k + 1);
        let pivot_row = &head[k];
        for (offset, row) in tail.iter_mut().enumerate() {
            let i = k + 1 + offset;
            let f = row[k] / pivot_row[k];
            for (dst, &src) in row[k..n].iter_mut().zip(&pivot_row[k..n]) {
                *dst -= f * src;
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
