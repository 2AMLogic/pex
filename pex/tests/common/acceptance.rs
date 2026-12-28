//! The helpers shared by the acceptance tests of the pipeline and of the
//! `pex` command, `pex/tests/pipeline.rs` and `pex/tests/gds.rs`, which
//! declare this file by path, along with the `network` module.
//!
//! Each suite adds its own `Directory::new`, which writes its fixtures.

use std::fs;
use std::path::PathBuf;
use std::process::Command;

use super::network::{conductance, solve_dense};
use pex::pipeline::Options;
use pex::reduce::Network;

/// Finite-thickness surfaces, panels and cells of at most 1 µm, the design
/// `top`, no reduction.
pub fn options() -> Options {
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

/// The direct-current conductance matrix among the `ports` of `network`,
/// by node index: the Schur complement of its nodal conductance matrix
/// over every other node, ground neither a pin nor eliminated.
pub fn schur(network: &Network, ports: &[usize]) -> Vec<Vec<f64>> {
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

/// Whether `actual` is within `relative` of `expected`.
pub fn close(actual: f64, expected: f64, relative: f64) -> bool {
    (actual - expected).abs() <= relative * expected.abs().max(f64::MIN_POSITIVE)
}

/// A private directory under the system temporary directory, removed when
/// dropped.
pub struct Directory(pub PathBuf);

impl Directory {
    pub fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    pub fn exists(&self, name: &str) -> bool {
        self.path(name).exists()
    }

    /// Runs the command with `args` in the directory and returns its
    /// status and its standard error.
    pub fn pex(&self, args: &[&str]) -> (bool, String) {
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
