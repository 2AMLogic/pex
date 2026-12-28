use pex::capacitance::Admittance;

/// Reciprocity of an admittance matrix: `|Y[i][j] - Y[j][i]|` against
/// `sqrt(|Y[i][i]| |Y[j][j]|)`. The complex potential matrix is assembled
/// symmetric and factored as `L D Lᵀ`, so what is left is the rounding of
/// the substitutions, which a small conductance beside a large susceptance
/// feels at the scale of the susceptance.
const ADMITTANCE_RECIPROCITY_RTOL: f64 = 1e-12;

pub fn check_reciprocity(y: &Admittance, what: &str) {
    let (g, c) = (&y.conductance, &y.capacitance);
    let omega = y.omega();
    let size = |i: usize| g[i][i].hypot(omega * c[i][i]);
    for i in 0..y.conductors.len() {
        for j in 0..i {
            let asymmetry = (g[i][j] - g[j][i]).hypot(omega * (c[i][j] - c[j][i]));
            assert!(
                asymmetry <= ADMITTANCE_RECIPROCITY_RTOL * (size(i) * size(j)).sqrt(),
                "{what}: Y[{i}][{j}] and Y[{j}][{i}] differ by {asymmetry:e} S"
            );
        }
    }
}
