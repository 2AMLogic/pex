//! Checks for full conductance Laplacians, grounded Maxwell capacitances and node lumping.
//! Matrices are dense and row-major. Supply a finite, non-negative absolute tolerance
//! in the units being compared (siemens, farads or coulombs). Zero requests an exact
//! comparison. Choose a tolerance appropriate for the network scale and summation error.

fn check_tolerance(tol: f64) -> Result<(), String> {
    if tol.is_finite() && tol >= 0.0 {
        Ok(())
    } else {
        Err(format!("invalid absolute tolerance {tol}"))
    }
}

fn check_square(matrix: &[Vec<f64>]) -> Result<(), String> {
    if matrix.is_empty() {
        return Err("empty matrix".into());
    }
    for (i, row) in matrix.iter().enumerate() {
        if row.len() != matrix.len() || !row.iter().all(|x| x.is_finite()) {
            return Err(format!(
                "row {i} must contain {} finite entries",
                matrix.len()
            ));
        }
    }
    Ok(())
}

fn check_branches(matrix: &[Vec<f64>], tol: f64) -> Result<(), String> {
    check_tolerance(tol)?;
    check_square(matrix)?;
    for (i, row) in matrix.iter().enumerate() {
        for (j, &ij) in row[..i].iter().enumerate() {
            let ji = matrix[j][i];
            if (ij - ji).abs() > tol {
                return Err(format!("unequal reciprocal entries at ({i}, {j})"));
            }
            if ij.max(ji) > tol {
                return Err(format!("negative branch value at ({i}, {j})"));
            }
        }
    }
    Ok(())
}

/// Check a full nodal conductance Laplacian, including the reference node if present.
/// Each passive branch has conductance `-G[i][j]` and each row sums to zero.
/// For these signs the diagonal equals the sum of off-diagonal magnitudes, so the
/// Gershgorin lower bounds certify positive semidefiniteness, including disconnected
/// components. With roundoff, require every bound of the symmetric part to be at
/// least `-tol` (a sufficient passivity check).
pub fn conductance(matrix: &[Vec<f64>], tol: f64) -> Result<(), String> {
    check_branches(matrix, tol)?;
    for (i, row) in matrix.iter().enumerate() {
        let sum: f64 = row.iter().sum();
        if !sum.is_finite() || sum.abs() > tol {
            return Err(format!("conductance row {i} sums to {sum} S"));
        }
        let radius: f64 = row
            .iter()
            .enumerate()
            .filter(|(j, _)| *j != i)
            .map(|(j, &ij)| ij.midpoint(matrix[j][i]).abs())
            .sum();
        if row[i] - radius < -tol {
            return Err(format!("conductance row {i} fails the passivity bound"));
        }
    }
    Ok(())
}

/// Check a Maxwell matrix with ground omitted and held at zero volts, `q = C v`.
/// Equivalent SPICE capacitances are `-C[i][j]` between distinct nodes and the
/// row sum from each node to ground. Both branch values must be non-negative.
pub fn capacitance(matrix: &[Vec<f64>], tol: f64) -> Result<(), String> {
    check_branches(matrix, tol)?;
    for (i, row) in matrix.iter().enumerate() {
        let ground: f64 = row.iter().sum();
        if !ground.is_finite() || ground < -tol {
            return Err(format!("invalid ground capacitance {ground} F at node {i}"));
        }
    }
    Ok(())
}

/// Compare each group charge from the supplied lumped matrix against `Pᵀ C P v`.
/// `groups[i]` is the zero-based group of original node `i` (the column of
/// the one in row `i` of P). Supply one voltage per nonempty group. Repeat with
/// different excitations to distinguish mutual coupling from ground capacitance.
/// Matrices are in farads, voltages in volts and `tol` in coulombs.
pub fn lumped_charge(
    original: &[Vec<f64>],
    lumped: &[Vec<f64>],
    groups: &[usize],
    voltages: &[f64],
    tol: f64,
) -> Result<(), String> {
    check_tolerance(tol)?;
    check_square(original)?;
    check_square(lumped)?;
    let n = lumped.len();
    if groups.len() != original.len() || groups.iter().any(|&g| g >= n) {
        return Err("each original node needs an in-range group".into());
    }
    if voltages.len() != n || !voltages.iter().all(|v| v.is_finite()) {
        return Err("each lumped node needs a finite voltage".into());
    }
    let mut expected = vec![0.0; n];
    let mut occupied = vec![false; n];
    for (row, &g) in original.iter().zip(groups) {
        occupied[g] = true;
        expected[g] += row
            .iter()
            .zip(groups)
            .map(|(c, &j)| c * voltages[j])
            .sum::<f64>();
    }
    for (g, row) in lumped.iter().enumerate() {
        if !occupied[g] {
            return Err(format!("group {g} contains no original nodes"));
        }
        let actual: f64 = row.iter().zip(voltages).map(|(c, v)| c * v).sum();
        let error = (actual - expected[g]).abs();
        if !error.is_finite() || error > tol {
            return Err(format!(
                "group {g} charge is {actual} C, expected {} C",
                expected[g]
            ));
        }
    }
    Ok(())
}
