//! Checks for full conductance Laplacians and grounded Maxwell capacitances.
//! Matrices are dense and row-major. Supply a finite, non-negative absolute tolerance
//! in the units being compared (siemens or farads). Zero requests an exact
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
