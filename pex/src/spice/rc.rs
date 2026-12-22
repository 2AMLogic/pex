//! The RC subcircuit of an extracted shunt admittance, [`write_rc_subckt`]
//! and what it takes, a [`Shunt`]. The module documentation of
//! [`spice`](super) gives the subcircuit, its branches and its checks.

use super::{check_finite, check_name, comment, node_names, number, Error};
use crate::capacitance::{Admittance, Maxwell};

/// A shunt admittance between named ports and the reference: what
/// [`write_rc_subckt`] writes, the nodal admittance of a network made of
/// branches between two ports and from a port to the reference.
///
/// `conductance` and `capacitance` hold one row per port, in the order of
/// `ports`. `G[i][j]` in siemens and `ω C[i][j]` in siemens are the current
/// into port `i`, under `exp(jωt)`, in phase with and in quadrature with
/// one volt on port `j` at the extraction frequency, every other port and
/// the reference at zero.
pub trait Shunt {
    /// Port names, the order of every matrix and of the ports.
    fn ports(&self) -> &[String];

    /// The conductance matrix `G` in siemens, or `None` for a shunt
    /// without conductance, written as capacitors alone.
    fn conductance(&self) -> Option<&[Vec<f64>]>;

    /// The capacitance matrix `C` in farads.
    fn capacitance(&self) -> &[Vec<f64>];

    /// The extraction frequency in hertz, at which alone the written
    /// network is the extracted admittance; `None` when the capacitance
    /// does not depend on frequency.
    fn frequency_hz(&self) -> Option<f64>;
}

impl Shunt for Maxwell {
    fn ports(&self) -> &[String] {
        &self.conductors
    }

    fn conductance(&self) -> Option<&[Vec<f64>]> {
        None
    }

    fn capacitance(&self) -> &[Vec<f64>] {
        &self.matrix
    }

    fn frequency_hz(&self) -> Option<f64> {
        None
    }
}

impl Shunt for Admittance {
    fn ports(&self) -> &[String] {
        &self.conductors
    }

    fn conductance(&self) -> Option<&[Vec<f64>]> {
        Some(&self.conductance)
    }

    fn capacitance(&self) -> &[Vec<f64>] {
        &self.capacitance
    }

    fn frequency_hz(&self) -> Option<f64> {
        Some(self.frequency_hz)
    }
}

/// A branch of a matrix may fall below zero by this fraction of the
/// largest diagonal entry of the matrix, the rounding of the solve, and no
/// more; and no entry of the matrix that the written cards carry may be
/// further than it from the entry of the matrix.
const BRANCH_TOLERANCE: f64 = 1e-12;

/// The resistance in ohms on the card of a branch of `siemens`.
fn ohms(siemens: f64) -> f64 {
    1.0 / siemens
}

/// One branch of the written network: from port `first` to port `second`,
/// or to the reference when `second` is `None`, with its conductance in
/// siemens or its capacitance in farads.
struct Branch {
    first: usize,
    second: Option<usize>,
    value: f64,
}

/// One matrix of a shunt, with the fields its errors name and what its
/// cards carry.
struct Matrix<'a> {
    field: &'static str,
    /// The field of a row sum that is not finite.
    row_sum: &'static str,
    entries: &'a [Vec<f64>],
    /// The branch that the card of a branch carries, in the unit of the
    /// matrix: a capacitor its capacitance, a resistor the reciprocal of
    /// the resistance on its card.
    carried: fn(f64) -> f64,
}

impl<'a> Matrix<'a> {
    /// The conductance matrix of a shunt of `ports` ports, in siemens,
    /// written as resistors.
    fn conductance(entries: &'a [Vec<f64>], ports: usize) -> Self {
        Self::new(
            "conductance",
            "conductance_row_sum",
            entries,
            ports,
            |siemens| 1.0 / ohms(siemens),
        )
    }

    /// The capacitance matrix of a shunt of `ports` ports, in farads,
    /// written as capacitors.
    fn capacitance(entries: &'a [Vec<f64>], ports: usize) -> Self {
        Self::new(
            "capacitance",
            "capacitance_row_sum",
            entries,
            ports,
            |farads| farads,
        )
    }

    /// Every port has a row and an entry of each row.
    fn new(
        field: &'static str,
        row_sum: &'static str,
        entries: &'a [Vec<f64>],
        ports: usize,
        carried: fn(f64) -> f64,
    ) -> Self {
        assert!(
            entries.len() == ports && entries.iter().all(|row| row.len() == ports),
            "the {field} matrix must have one row of one entry per port"
        );
        Self {
            field,
            row_sum,
            entries,
            carried,
        }
    }

    /// The branches of the matrix in card order, [the passive network
    /// whose nodal matrix it is](super#branches): between ports `i` and
    /// `j` the negative of the mean of the two reciprocal entries, then
    /// from each port to the reference its row sum. A branch that is not
    /// positive has no card.
    ///
    /// # Errors
    ///
    /// [`Error::NonFinite`] for an entry that is not finite, or for a row
    /// sum of finite entries that is not; [`Error::NotReciprocal`] for a
    /// pair whose entries differ by more than [the
    /// tolerance](Self::tolerance); [`Error::NegativeBranch`] for a branch
    /// below zero by more than the tolerance.
    fn branches(&self) -> Result<Vec<Branch>, Error> {
        let n = self.entries.len();
        let tolerance = self.tolerance();
        for (i, row) in self.entries.iter().enumerate() {
            for (j, &entry) in row.iter().enumerate() {
                check_finite(self.field, Some(i * n + j), entry)?;
            }
        }
        let mut branches = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                let (ij, ji) = (self.entries[i][j], self.entries[j][i]);
                let difference = (ij - ji).abs();
                if difference > tolerance {
                    return Err(Error::NotReciprocal {
                        field: self.field,
                        first: i,
                        second: j,
                        difference,
                        tolerance,
                    });
                }
                let value = -ij.midpoint(ji);
                if value < -tolerance {
                    return Err(Error::NegativeBranch {
                        field: self.field,
                        first: i,
                        second: Some(j),
                        value,
                        tolerance,
                    });
                }
                if value > 0.0 {
                    branches.push(Branch {
                        first: i,
                        second: Some(j),
                        value,
                    });
                }
            }
        }
        for (i, row) in self.entries.iter().enumerate() {
            // The mean of two finite entries is finite. Their sum over a
            // row need not be.
            let value = row.iter().sum();
            check_finite(self.row_sum, Some(i), value)?;
            if value < -tolerance {
                return Err(Error::NegativeBranch {
                    field: self.field,
                    first: i,
                    second: None,
                    value,
                    tolerance,
                });
            }
            if value > 0.0 {
                branches.push(Branch {
                    first: i,
                    second: None,
                    value,
                });
            }
        }
        Ok(branches)
    }

    /// [`BRANCH_TOLERANCE`] of the largest diagonal entry.
    fn tolerance(&self) -> f64 {
        let diagonal = (0..self.entries.len()).map(|i| self.entries[i][i]);
        BRANCH_TOLERANCE * diagonal.fold(0.0, f64::max)
    }

    /// Checks the matrix that the cards of `branches` carry, each branch
    /// added to the diagonal entries of its ports and taken from the two
    /// entries between them, against this matrix.
    /// [`branches`](Self::branches) allows each branch its own rounding.
    /// Together the branches left out as rounding, the mean taken of two
    /// reciprocal entries and the rounding of a resistance can move an
    /// entry further.
    ///
    /// # Errors
    ///
    /// [`Error::NotRepresented`] for the first entry, row by row, further
    /// than [the tolerance](Self::tolerance) from the entry that the cards
    /// carry.
    fn check_written(&self, branches: &[Branch]) -> Result<(), Error> {
        let n = self.entries.len();
        let tolerance = self.tolerance();
        let mut carried = vec![vec![0.0; n]; n];
        for branch in branches {
            let value = (self.carried)(branch.value);
            carried[branch.first][branch.first] += value;
            if let Some(second) = branch.second {
                carried[second][second] += value;
                carried[branch.first][second] -= value;
                carried[second][branch.first] -= value;
            }
        }
        for (row, (written, extracted)) in carried.iter().zip(self.entries).enumerate() {
            for (column, (&written, &extracted)) in written.iter().zip(extracted).enumerate() {
                // The conductance of a resistance too small to invert is
                // an infinity, beyond every tolerance.
                if (written - extracted).abs() > tolerance {
                    return Err(Error::NotRepresented {
                        field: self.field,
                        row,
                        column,
                        written,
                        extracted,
                        tolerance,
                    });
                }
            }
        }
        Ok(())
    }
}

/// The `kind` cards of `branches`, `R<k>` or `C<k>` numbered from 1, each
/// between its two nodes with the value that `value` writes for card
/// `k`, from 0, and the branch.
fn cards(
    kind: &str,
    branches: &[Branch],
    nodes: &[String],
    value: impl Fn(usize, f64) -> Result<String, Error>,
) -> Result<Vec<String>, Error> {
    branches
        .iter()
        .enumerate()
        .map(|(k, branch)| {
            let second = branch.second.map_or("0", |s| nodes[s].as_str());
            Ok(format!(
                "{}{} {} {} {}",
                kind,
                k + 1,
                nodes[branch.first],
                second,
                value(k, branch.value)?
            ))
        })
        .collect()
}

/// Writes the shunt admittance of `shunt` as [the SPICE
/// subcircuit](super#shunt-networks) `name`: a capacitor between two ports
/// for the negative of the entry of its capacitance matrix, a capacitor to
/// the reference for each row sum, and the same branches of its conductance
/// matrix as resistors of `1/g` ohm.
///
/// # Errors
///
/// [`Error::InvalidSubcircuitName`], [`Error::NodeNameCollision`],
/// [`Error::NonFinite`], [`Error::NotReciprocal`] or
/// [`Error::NegativeBranch`], the last three for the conductance matrix
/// first and then the capacitance matrix, and after them
/// [`Error::NotRepresented`] for the cards of the two matrices in the same
/// order; nothing is written.
///
/// # Panics
///
/// Panics if a matrix of `shunt` has not one row of one entry per port,
/// which neither [`solve`](crate::capacitance::solve) nor
/// [`solve_admittance`](crate::capacitance::solve_admittance) returns.
pub fn write_rc_subckt(shunt: &impl Shunt, name: &str) -> Result<String, Error> {
    check_name(name)?;
    let ports = shunt.ports();
    let nodes = node_names(ports)?;
    let frequency = shunt.frequency_hz();
    if let Some(frequency) = frequency {
        check_finite("frequency", None, frequency)?;
    }
    let conductance = shunt
        .conductance()
        .map(|g| Matrix::conductance(g, ports.len()));
    let capacitance = Matrix::capacitance(shunt.capacitance(), ports.len());
    let resistors = conductance
        .as_ref()
        .map(Matrix::branches)
        .transpose()?
        .unwrap_or_default();
    let capacitors = capacitance.branches()?;
    let resistor_cards = cards("R", &resistors, &nodes, |k, g| {
        let resistance = ohms(g);
        check_finite("resistance", Some(k), resistance)?;
        Ok(number(resistance))
    })?;
    let capacitor_cards = cards("C", &capacitors, &nodes, |_, c| Ok(number(c)))?;
    if let Some(conductance) = &conductance {
        conductance.check_written(&resistors)?;
    }
    capacitance.check_written(&capacitors)?;

    let mut lines = vec![match frequency {
        Some(_) => format!(
            "* pex {}: extracted narrowband RC network",
            env!("CARGO_PKG_VERSION")
        ),
        None => format!(
            "* pex {}: extracted Maxwell capacitance network",
            env!("CARGO_PKG_VERSION")
        ),
    }];
    match frequency {
        Some(frequency) => lines.extend([
            "* model: Y = G + j*2*pi*f*C, exact at the extraction frequency f alone".to_string(),
            format!("* extraction frequency: {} Hz", number(frequency)),
            "* conductance G in siemens as resistors of 1/g ohm, capacitance C in farads as \
             capacitors"
                .to_string(),
        ]),
        None => lines.extend([
            "* model: q = C v, lossless, the same at every frequency".to_string(),
            "* capacitance C in farads as capacitors".to_string(),
        ]),
    }
    lines.extend([
        "* branches: between two ports the negative of the matrix entry, to ground the row sum"
            .to_string(),
        "* port: \"name\" -> SPICE node".to_string(),
    ]);
    lines.extend(
        ports
            .iter()
            .zip(&nodes)
            .enumerate()
            .map(|(index, (port, node))| format!("*   {index}: \"{}\" -> {node}", comment(port))),
    );
    lines.push(format!(".subckt {name} {}", nodes.join(" ")));
    lines.extend(resistor_cards);
    lines.extend(capacitor_cards);
    lines.push(format!(".ends {name}"));
    Ok(lines.join("\n") + "\n")
}
