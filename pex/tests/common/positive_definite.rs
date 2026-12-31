/// Whether the symmetric part of `matrix` is positive definite: its
/// Cholesky factorisation finds every pivot above 1e-12 of its diagonal.
pub(super) fn positive_definite(matrix: &[Vec<f64>]) -> bool {
    let n = matrix.len();
    let mut lower = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let dot: f64 = (0..j).map(|k| lower[i][k] * lower[j][k]).sum();
            let entry = 0.5 * (matrix[i][j] + matrix[j][i]) - dot;
            if i == j {
                if entry.is_nan() || entry <= 1e-12 * matrix[i][i] {
                    return false;
                }
                lower[i][i] = entry.sqrt();
            } else {
                lower[i][j] = entry / lower[j][j];
            }
        }
    }
    true
}
