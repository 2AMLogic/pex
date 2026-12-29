//! Electrostatic Green function for a stack of planar lossless dielectrics.
//!
//! The same recursion on complex permittivities gives the quasi-static
//! Green function of slabs that conduct or have a dielectric loss, the model
//! of
//! [`crate::capacitance::admittance`]. Everything below is written for
//! real permittivities and holds for complex ones with the same formulas.
//!
//! After a lateral Fourier transform with radial wavenumber `k`, Laplace's
//! equation in each slab becomes `φ'' = k²φ`. Matching `φ` and `εφ'`
//! gives the potential reflection coefficient `r = (ε₁−ε₂)/(ε₁+ε₂)`
//! and transmission `1+r`. An open termination reflects zero and ground
//! reflects −1. Looking through the next slab of thickness `d`, put
//! `s = R_next exp(−2kd)`. The reflected and transmitted amplitudes are
//! `R = (r+s)/(1+r s)` and `T = (1+r)/(1+r s)`. This is the evanescent
//! limit of W. C. Chew, [*Waves in Layered Media*, eq. 16.1.2](https://engineering.purdue.edu/wcchew/ece604s21/Lecture%20Notes/Lect16.pdf).
//!
//! Sweep from each termination to obtain lower and upper reflections L,U.
//! A source launches waves in both directions, normalized by `1/ε_source`.
//! Successive round trips in its layer sum to `1/(1−LU exp(−2kd))`.
//! Between distinct layers multiply by each intervening T. Each path of
//! vertical length h then contributes its coefficient times
//! `∫₀^∞ exp(−kh) J₀(kρ) dk` to `4π ε₀ G`, where ρ is lateral separation.
//! The large-k limit of each coefficient is constant and inverts to a
//! Coulomb image, since `∫ exp(−kh) J₀(kρ) dk = 1/√(ρ²+h²)` over
//! positive k. These are the direct, locally reflected and transmitted
//! waves, including the two translated images for a round trip within one
//! layer. Their Galerkin integrals use the polygon self and near-field
//! rules of [`crate::capacitance::solve`]. A sheet on an interface is evaluated from above.
//! Its coincident direct and reflected singularities have total coefficient
//! `2/(ε₁+ε₂)`.
//!
//! # Quadrature
//!
//! After subtraction, each spectral coefficient contains at least one
//! round-trip factor. For shortest active slab thickness d, integrate up
//! to `k = 48/d` with eight-point Gauss–Legendre blocks. The initial
//! block resolves the stack height and dielectric contrast. Block widths
//! double up to four radians of lateral phase. More than 8192 blocks
//! returns [`SolveError::IntegralNotConverged`]. A uniform medium uses the
//! original image or free-space solve directly.
//!
//! At fixed heights the smooth inverse is interpolated in lateral
//! distance by degree-seven polynomials. A facet is an *aligned rectangle*
//! when it is horizontal or vertical with its edges along the x, y and z
//! axes: the faces, side walls and end caps of a wire drawn along an axis.
//! For two of them the double average in x, and likewise in y, reduces to
//! one integral over the difference of coordinates, taken by eight-point
//! Gauss rules split at the corners of its weight and at distances
//! d, 2d, 4d, … from zero. This resolves the near field of a thin slab
//! below or beside a panel many times longer than d. The heights on
//! vertical rectangles are integrated by Gauss rules of increasing order.
//! Every other pair uses tensor Gauss rules of increasing order over both
//! facets. In both cases the order goes up to 16, and consecutive
//! estimates must agree within [`SolveControl::integral_tolerance`] times
//! the sum of the magnitudes of the image and remainder integrals.
//!
//! The tensor rule over whole facets can fail this, as
//! [`SolveError::IntegralNotConverged`], for a pair with a facet that is
//! not horizontal and a facet that is not an aligned rectangle, when a
//! panel is many times longer
//! than d. A wire at 45° is such a case: [`mesh`](crate::capacitance::mesh)
//! cuts it into parallelograms. A smaller
//! [`MeshControl::max_edge_um`](crate::capacitance::MeshControl::max_edge_um)
//! shortens the panels.
//!
//! # Verification
//!
//! Run `cargo test --lib capacitance -- --nocapture` for point kernels,
//! one-sided interface potential and displacement, reciprocity and Bessel
//! quadrature. Run `cargo test --test capacitance stratified -- --nocapture`
//! for the panel integrals and matrices below with default solve settings.
//! Equal-permittivity and single-interface identities compare each Maxwell
//! entry to an absolute tolerance of `1e-6 √(Cᵢᵢ Cⱼⱼ)`, including weak
//! couplings. The invariant checks require reciprocity to `1e-12` on
//! that scale, positive Cholesky pivots above `1e-12 Cᵢᵢ`, nonnegative
//! pairwise and ground branches to `1e-12 max Cᵢᵢ`, and conservation of
//! conductor charge under summation of the panel charges.
//!
//! | Geometry and reference | Mesh sequence | Measured result |
//! | --- | --- | --- |
//! | Square plate on 0.4 µm of εᵣ 8 and 0.6 µm of εᵣ 3 over ground, air above. Series limit `ε₀ A / Σ(dᵢ/εᵣᵢ)` | 2 × 2 panels, widths 8, 16, 32, 64 µm | Excess over the limit 21.88%, 11.63%, 6.29%, 3.42% |
//! | 18 × 12 µm sheet on 0.2 µm of εᵣ 2 over ground, air above. Analytic aligned-rectangle image integrals | One panel | Relative pair-integral error below 3e-11 |
//! | Benchmark coupled strips, width and grounded εᵣ 10 substrate height 500 µm, gap 250 µm, air above. Published self and mutual references 185.02 and 32.473 pF/m | Difference of 16- and 8-width lengths, cells one width long. Bisect the two edge cells across each strip 0, 2, 4, 6 times | Self 172.283, 181.495, 184.014, 184.662 pF/m. Mutual 25.907, 30.654, 31.912, 32.228 pF/m |

use super::{
    gauss_legendre, leads, minus, norm, pair_integral, solve_with, Facet, Maxwell, PanelMesh,
    Rules, SolveControl, SolveError, Stackup, MICROMETRE, PI,
};
use std::collections::BTreeMap;
use std::ops::{Add, Div, Mul, Sub};

/// A spectral amplitude: real between lossless slabs, complex once a slab
/// conducts. The Green function is the same rational function of the
/// permittivities either way, so one kernel serves both.
pub(super) trait Scalar:
    Copy
    + Default
    + PartialEq
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Mul<f64, Output = Self>
    + Div<f64, Output = Self>
{
    const ZERO: Self;
    const ONE: Self;
    /// The absolute value; not finite when any part is not.
    fn modulus(self) -> f64;
    /// The real part.
    fn real(self) -> f64;
}

impl Scalar for f64 {
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    fn modulus(self) -> f64 {
        self.abs()
    }
    fn real(self) -> f64 {
        self
    }
}

/// Reference below the lowest slab.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Backside {
    /// Open half-space; voltages are referred to infinity.
    Open { epsilon_r: f64 },
    /// The bottom face of the lowest dielectric is at zero volts.
    Ground,
}

/// A validated stack in increasing height. Coordinates used by the kernel are metres.
#[derive(Clone, Debug)]
pub struct StratifiedMedium {
    // bounds[i] separates region i from region i+1. Ground terminates region 0.
    pub(super) bounds: Vec<f64>,
    pub(super) eps: Vec<f64>,
    // Conductivity of each region in S/m; zero in both exterior half-spaces.
    sigma: Vec<f64>,
    // Dielectric loss ε'' = ε_r tan δ of each region; zero in both exterior
    // half-spaces.
    loss: Vec<f64>,
    pub(super) ground: Option<f64>,
}

fn same_height(a: f64, b: f64) -> bool {
    (a - b).abs() <= 16.0 * f64::EPSILON * a.abs().max(b.abs()).max(MICROMETRE)
}

impl StratifiedMedium {
    /// Resolve the dielectric slabs in a stackup and the two exterior conditions.
    /// Adjacent faces may differ by 16 machine epsilons times the larger of
    /// 1 µm and their absolute heights. The upper slab's bottom fixes the
    /// shared height. Neighbors equal in permittivity, in conductivity and
    /// in dielectric loss form one region. Both exterior half-spaces are
    /// lossless. A slab's `conductivity_s_per_m` must be finite and not
    /// negative, or the stack is a [`SolveError::InvalidConductivity`]; its
    /// `loss_tangent`, and `epsilon_r` times it, likewise, or the stack is a
    /// [`SolveError::InvalidLossTangent`].
    pub fn new(
        stackup: &Stackup,
        top_epsilon_r: f64,
        backside: Backside,
    ) -> Result<Self, SolveError> {
        let check_eps = |e: f64| {
            if e.is_finite() && e > 0.0 {
                Ok(e)
            } else {
                Err(SolveError::InvalidPermittivity(e))
            }
        };
        check_eps(top_epsilon_r)?;
        let mut slabs: Vec<_> = stackup.dielectrics.iter().enumerate().collect();
        slabs.sort_by(|a, b| a.1.z_bottom_um.total_cmp(&b.1.z_bottom_um));
        let (_, first) = slabs.first().ok_or(SolveError::NoDielectrics)?;
        let (base, base_sigma, base_loss, ground) = match backside {
            Backside::Open { epsilon_r } => (check_eps(epsilon_r)?, 0.0, 0.0, None),
            Backside::Ground => (
                first.epsilon_r,
                first.conductivity_s_per_m,
                first.epsilon_r * first.loss_tangent,
                Some(first.z_bottom_um * MICROMETRE),
            ),
        };
        let mut medium = Self {
            eps: vec![base],
            sigma: vec![base_sigma],
            loss: vec![base_loss],
            bounds: vec![],
            ground,
        };
        let mut previous = None;
        let mut previous_bottom = f64::NEG_INFINITY;
        for (index, slab) in slabs {
            check_eps(slab.epsilon_r)?;
            let sigma = slab.conductivity_s_per_m;
            if !(sigma.is_finite() && sigma >= 0.0) {
                return Err(SolveError::InvalidConductivity(sigma));
            }
            let tangent = slab.loss_tangent;
            let loss = slab.epsilon_r * tangent;
            if !(loss.is_finite() && tangent >= 0.0) {
                return Err(SolveError::InvalidLossTangent(tangent));
            }
            let bottom = slab.z_bottom_um * MICROMETRE;
            let top = (slab.z_bottom_um + slab.thickness_um) * MICROMETRE;
            if !bottom.is_finite() || !top.is_finite() || top <= bottom || bottom <= previous_bottom
            {
                return Err(SolveError::InvalidSlab { slab: index });
            }
            if let Some(last) = previous {
                if !same_height(bottom, last) {
                    return Err(SolveError::SlabDiscontinuity {
                        top_um: last / MICROMETRE,
                        bottom_um: slab.z_bottom_um,
                    });
                }
            }
            medium.interface(bottom, slab.epsilon_r, sigma, loss);
            previous_bottom = bottom;
            previous = Some(top);
        }
        medium.interface(previous.unwrap(), top_epsilon_r, 0.0, 0.0);
        Ok(medium)
    }

    // Epi and bulk silicon share a permittivity and differ in conductivity
    // alone, and two slabs may differ in dielectric loss alone, so a face is
    // dropped only when none of the three changes across it.
    fn interface(&mut self, z: f64, epsilon: f64, sigma: f64, loss: f64) {
        if Some(&epsilon) != self.eps.last()
            || Some(&sigma) != self.sigma.last()
            || Some(&loss) != self.loss.last()
        {
            self.bounds.push(z);
            self.eps.push(epsilon);
            self.sigma.push(sigma);
            self.loss.push(loss);
        }
    }

    /// Whether no region conducts.
    pub(crate) fn is_insulating(&self) -> bool {
        self.sigma.iter().all(|&sigma| sigma == 0.0)
    }

    /// Whether some region has a dielectric loss.
    pub(crate) fn has_dielectric_loss(&self) -> bool {
        self.loss.iter().any(|&loss| loss != 0.0)
    }

    /// Whether every region has a real permittivity at every frequency: none
    /// conducts and none has a dielectric loss.
    pub(crate) fn is_lossless(&self) -> bool {
        self.is_insulating() && !self.has_dielectric_loss()
    }

    /// The same stack with every conductivity and dielectric loss set to
    /// zero: the regions an electrostatic solve sees, in which neighbors of
    /// one permittivity are one region whatever their losses.
    pub(super) fn electrostatic(&self) -> Self {
        let mut medium = Self {
            eps: vec![self.eps[0]],
            sigma: vec![0.0],
            loss: vec![0.0],
            bounds: vec![],
            ground: self.ground,
        };
        for (i, &z) in self.bounds.iter().enumerate() {
            medium.interface(z, self.eps[i + 1], 0.0, 0.0);
        }
        medium
    }

    /// Relative permittivity, conductivity in S/m and dielectric loss `ε''`
    /// of each region, from the lowest up.
    pub(super) fn regions(&self) -> impl Iterator<Item = (f64, f64, f64)> + '_ {
        self.eps
            .iter()
            .zip(&self.sigma)
            .zip(&self.loss)
            .map(|((&eps, &sigma), &loss)| (eps, sigma, loss))
    }

    pub(super) fn ground(&self) -> Option<f64> {
        self.ground
    }

    pub(super) fn validate_panel(
        &self,
        panel: usize,
        vertices: &[[f64; 3]],
    ) -> Result<(), SolveError> {
        for (i, &z) in self.bounds.iter().enumerate() {
            let below = vertices
                .iter()
                .any(|q| q[2] < z && !self.on_interface(q[2], i));
            let above = vertices
                .iter()
                .any(|q| q[2] > z && !self.on_interface(q[2], i));
            if below && above {
                return Err(SolveError::CrossesInterface {
                    panel,
                    z_um: z / MICROMETRE,
                });
            }
        }
        Ok(())
    }

    fn on_interface(&self, z: f64, i: usize) -> bool {
        let face = self.bounds[i];
        same_height(z, face) && (z - face).abs() <= 0.25 * self.depth(i).min(self.depth(i + 1))
    }

    fn region(&self, z: f64) -> usize {
        let i = self.bounds.partition_point(|&b| z >= b);
        i + usize::from(i < self.bounds.len() && self.on_interface(z, i))
    }

    fn lower(&self, i: usize) -> Option<f64> {
        if i == 0 {
            self.ground
        } else {
            Some(self.bounds[i - 1])
        }
    }

    fn upper(&self, i: usize) -> Option<f64> {
        self.bounds.get(i).copied()
    }

    fn depth(&self, i: usize) -> f64 {
        self.upper(i)
            .zip(self.lower(i))
            .map_or(f64::INFINITY, |(t, b)| t - b)
    }
}

/// Solve the same panel excitations as [`crate::capacitance::solve`] with stratified dielectric
/// Green functions. A panel may lie on an interface or end there. A panel
/// straddling a permittivity jump must be split by the caller. Contiguous
/// slabs with the same permittivity form a single dielectric region.
///
/// This is the electrostatic solve with the real permittivities. A slab's
/// conductivity and dielectric loss are ignored, and with them a face across
/// which they alone change.
/// [`solve_admittance`](crate::capacitance::solve_admittance) accounts for
/// conduction at a positive frequency.
pub fn solve_stratified(
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    control: &SolveControl,
) -> Result<Maxwell, SolveError> {
    let insulating;
    let medium = if medium.is_lossless() {
        medium
    } else {
        insulating = medium.electrostatic();
        &insulating
    };
    if medium.bounds.is_empty() {
        return solve_with(panels, control, medium.ground, medium.eps[0], None);
    }
    solve_with(panels, control, medium.ground, 1.0, Some(medium))
}

fn reflection<T: Scalar>(a: T, b: T) -> T {
    let scale = a.modulus().max(b.modulus());
    (a / scale - b / scale) / (a / scale + b / scale)
}

/// For source in lo, receiver in hi: direct, lower bounce, upper bounce,
/// and double bounce. In the same region the direct wave is extracted
/// exactly and the last coefficient applies to both translated images.
/// `eps` is the permittivity of each region, complex where it conducts.
fn coefficients<T: Scalar>(
    m: &StratifiedMedium,
    eps: &[T],
    lo: usize,
    hi: usize,
    k: f64,
) -> [T; 4] {
    let propagation = |i| (-2.0 * k * m.depth(i)).exp();
    let mut lower = if m.ground.is_some() {
        T::ZERO - T::ONE
    } else {
        T::ZERO
    };
    for i in 0..lo {
        let r = reflection(eps[i + 1], eps[i]);
        let s = lower * propagation(i);
        lower = (r + s) / (T::ONE + r * s);
    }
    let mut upper = T::ZERO;
    let mut upper_hi = T::ZERO;
    let mut transmission = T::ONE;
    for i in (lo..m.bounds.len()).rev() {
        if i + 1 == hi {
            upper_hi = upper;
        }
        let s = upper * propagation(i + 1);
        let r = reflection(eps[i], eps[i + 1]);
        if i < hi {
            let scale = eps[i].modulus().max(eps[i + 1].modulus());
            let transmitted = (eps[i] / scale) * 2.0 / (eps[i] / scale + eps[i + 1] / scale);
            transmission = transmission * (transmitted / (T::ONE + r * s));
        }
        upper = (r + s) / (T::ONE + r * s);
    }
    if lo == hi {
        upper_hi = upper;
    }
    let gain = transmission / (eps[lo] * (T::ONE - lower * upper * propagation(lo)));
    [
        if lo == hi { T::ZERO } else { gain },
        gain * lower,
        gain * upper_hi,
        gain * lower * upper_hi,
    ]
}

#[derive(Clone, Copy)]
struct Image {
    // z_image = sign * z_source + shift
    sign: f64,
    shift: f64,
    channel: usize,
}
impl Image {
    fn distance(self, source: f64, receiver: f64) -> f64 {
        (receiver - (self.sign * source + self.shift)).abs()
    }

    fn integral(
        self,
        source: &Facet,
        receiver: &Facet,
        rules: &Rules,
        control: &SolveControl,
        has_remainder: bool,
    ) -> Result<f64, ()> {
        // Over ground, distant direct and reflected potentials almost cancel.
        // Integrate their area averages to the same accuracy as the smooth
        // spectrum; a centroid rule on just the Coulomb part loses the small
        // remaining dipole field. For remote sources use 1/R directly since
        // the closed-form polygon potential itself subtracts large terms.
        let [x, y, z] = source.centroid;
        let center = [x, y, self.sign * z + self.shift];
        let separation = norm(minus(center, receiver.centroid)) / (source.radius + receiver.radius);
        if has_remainder && separation > 2.0 {
            if separation > 20.0 {
                let rule = &rules.far[2];
                return Ok(receiver.integrate(rule, |p| {
                    source.integrate(rule, |[x, y, z]| {
                        1.0 / norm(minus(p, [x, y, self.sign * z + self.shift]))
                    })
                }));
            }
            return Ok(receiver.integrate(&rules.line, |[x, y, z]| {
                source.potential([x, y, self.sign * (z - self.shift)])
            }));
        }
        if self.sign == 1.0 && self.shift == 0.0 {
            return pair_integral(source, receiver, rules, control);
        }
        let points = source
            .corners
            .map(|[x, y, z]| [x, y, self.sign * z + self.shift]);
        let facet = Facet::new(&points[..source.count]).ok_or(())?;
        pair_integral(&facet, receiver, rules, control)
    }
}

fn paths(m: &StratifiedMedium, lo: usize, hi: usize) -> Vec<Image> {
    let mut paths = vec![Image {
        sign: 1.0,
        shift: 0.0,
        channel: 0,
    }];
    if let Some(b) = m.lower(lo) {
        paths.push(Image {
            sign: -1.0,
            shift: 2.0 * b,
            channel: 1,
        });
    }
    if let Some(t) = m.upper(hi) {
        paths.push(Image {
            sign: -1.0,
            shift: 2.0 * t,
            channel: 2,
        });
    }
    if let (Some(b), Some(t)) = (m.lower(lo), m.upper(hi)) {
        // Reflect first at the lower, then the upper boundary. For
        // different regions this path length is 2(t-b) + z_source-z_test.
        paths.push(Image {
            sign: 1.0,
            shift: 2.0 * (t - b),
            channel: 3,
        });
        if lo == hi {
            paths.push(Image {
                sign: 1.0,
                shift: -2.0 * (t - b),
                channel: 3,
            });
        }
    }
    paths
}

// NIST DLMF 10.2.2 and 10.17.1–3. Both series use their coefficient
// recurrence; stop the asymptotic expansion before its terms grow.
fn j0(x: f64) -> f64 {
    if x < 12.0 {
        let t = -0.25 * x * x;
        let (mut sum, mut term) = (1.0, 1.0);
        for i in 1..64 {
            term *= t / f64::from(i * i);
            sum += term;
            if term.abs() < 1e-16 {
                break;
            }
        }
        return sum;
    }
    let (mut p, mut q, mut term) = (1.0, 0.0, 1.0_f64);
    for i in 1..48 {
        let next = -term * f64::from((2 * i - 1) * (2 * i - 1)) / (8.0 * f64::from(i) * x);
        if next.abs() >= term.abs() {
            break;
        }
        term = next;
        let signed = if i / 2 % 2 == 0 { term } else { -term };
        if i % 2 == 0 {
            p += signed;
        } else {
            q += signed;
        }
        if term.abs() < 1e-16 {
            break;
        }
    }
    let (sin, cos) = (x - PI / 4.0).sin_cos();
    (2.0 / (PI * x)).sqrt() * (p * cos - q * sin)
}

struct Spectrum<T> {
    paths: Vec<Image>,
    constant: [T; 4],
    // (wavenumber, quadrature-weighted four residual coefficients)
    nodes: Vec<(f64, [T; 4])>,
}

impl<T: Scalar> Spectrum<T> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        m: &StratifiedMedium,
        eps: &[T],
        lo: usize,
        hi: usize,
        length: f64,
        lateral_span: f64,
        height_span: f64,
        rule: &[(f64, f64)],
    ) -> Result<Self, ()> {
        let constant = coefficients(m, eps, lo, hi, f64::INFINITY);
        if !constant.iter().all(|c| c.modulus().is_finite()) {
            return Err(());
        }
        let mut spectrum = Self {
            paths: paths(m, lo, hi),
            constant,
            nodes: Vec::new(),
        };
        if !length.is_finite() {
            return Ok(spectrum);
        }
        // Shortest remaining round trip is 2*length. Its exponential
        // is below 2e-42 at the upper limit. Resolve long paths near
        // the origin and keep k*rho to at most four radians per block.
        let end = 48.0 / length;
        let max_step = 4.0 / lateral_span.max(length);
        let moduli = || eps.iter().map(|e| e.modulus());
        let contrast = moduli().fold(0.0, f64::max) / moduli().fold(f64::INFINITY, f64::min);
        const MAX_BLOCKS: usize = 8192;
        if end / max_step > MAX_BLOCKS as f64 {
            return Err(());
        }
        let mut step = max_step.min(1.0 / height_span) / contrast;
        let mut blocks = 0;
        let mut a = 0.0;
        while a < end {
            let b = (a + step).min(end);
            blocks += 1;
            if !b.is_finite() || b <= a || blocks > MAX_BLOCKS {
                return Err(());
            }
            for &(t, w) in rule {
                let k = a + t * (b - a);
                let c = coefficients(m, eps, lo, hi, k);
                let weights: [T; 4] = std::array::from_fn(|i| (c[i] - constant[i]) * (w * (b - a)));
                if weights.iter().any(|v| !v.modulus().is_finite()) {
                    return Err(());
                }
                if weights.iter().any(|&v| v != T::ZERO) {
                    spectrum.nodes.push((k, weights));
                }
            }
            a = b;
            step = (2.0 * step).min(max_step);
        }
        Ok(spectrum)
    }

    fn at_heights(&self, a: f64, b: f64) -> Vec<(f64, T)> {
        self.nodes
            .iter()
            .map(|&(k, weights)| {
                let w = self.paths.iter().fold(T::ZERO, |sum, p| {
                    sum + weights[p.channel] * (-k * p.distance(a, b)).exp()
                });
                (k, w)
            })
            .collect()
    }

    fn correction(&self, a: [f64; 3], b: [f64; 3]) -> T {
        let rho = (a[0] - b[0]).hypot(a[1] - b[1]);
        let mut heights = [(0, 0.0); 5];
        for (slot, path) in heights.iter_mut().zip(&self.paths) {
            *slot = (path.channel, path.distance(a[2], b[2]));
        }
        let heights = &heights[..self.paths.len()];
        self.nodes.iter().fold(T::ZERO, |sum, &(k, w)| {
            let amplitude = heights
                .iter()
                .fold(T::ZERO, |sum, &(c, h)| sum + w[c] * (-k * h).exp());
            sum + amplitude * j0(k * rho)
        })
    }
}

// On parallel sheets the smooth remainder depends on lateral distance
// alone. Tabulate it once per height pair. Intervals grow with distance
// at most as one eighth of (rho + shortest slab thickness).
struct RadialTable<T> {
    ends: Vec<f64>,
    polynomials: Vec<[T; 8]>,
}
impl<T: Scalar> RadialTable<T> {
    fn new(nodes: &[(f64, T)], length: f64, reach: f64) -> Self {
        let mut table = Self {
            ends: vec![0.0],
            polynomials: vec![],
        };
        let mut lo = 0.0;
        while lo <= reach {
            let width = 0.125 * (length + lo);
            let samples = std::array::from_fn(|i| {
                let rho = lo + width * (i as f64 / 7.0);
                nodes
                    .iter()
                    .fold(T::ZERO, |sum, &(k, w)| sum + w * j0(k * rho))
            });
            let mut diff: [T; 8] = samples;
            // Newton coefficients on the equidistant nodes 0..7.
            for n in 1..8 {
                for j in (n..8).rev() {
                    diff[j] = (diff[j] - diff[j - 1]) / n as f64;
                }
            }
            table.polynomials.push(diff);
            lo += width;
            table.ends.push(lo);
        }
        table
    }
    fn at(&self, rho: f64) -> T {
        let i = self.ends[1..]
            .partition_point(|&end| end < rho)
            .min(self.polynomials.len() - 1);
        let t = 7.0 * (rho - self.ends[i]) / (self.ends[i + 1] - self.ends[i]);
        let p = &self.polynomials[i];
        (0..7).rev().fold(p[7], |v, j| p[j] + v * (t - j as f64))
    }
}

fn flat_z(f: &Facet) -> Option<f64> {
    let z = f.corners[0][2];
    f.corners.iter().all(|p| p[2] == z).then_some(z)
}

/// The intervals in (x, y, z) of a horizontal or vertical rectangle with
/// its edges along the axes; one of them has zero width. `None` for any
/// other facet.
fn aligned(f: &Facet) -> Option<[[f64; 2]; 3]> {
    if f.count != 4 {
        return None;
    }
    let sides: [[f64; 2]; 3] = std::array::from_fn(|i| {
        let values = f.corners.map(|p| p[i]);
        [
            values.into_iter().fold(f64::INFINITY, f64::min),
            values.into_iter().fold(f64::NEG_INFINITY, f64::max),
        ]
    });
    // Each edge of such a rectangle changes exactly one coordinate, from
    // one end of its interval to the other.
    for k in 0..4 {
        let (p, q) = (f.corners[k], f.corners[(k + 1) % 4]);
        let mut changed = 0;
        for (i, [lo, hi]) in sides.into_iter().enumerate() {
            if p[i] != lo && p[i] != hi {
                return None;
            }
            changed += usize::from(p[i] != q[i]);
        }
        if changed != 1 {
            return None;
        }
    }
    Some(sides)
}

/// Gauss nodes and weights over an interval of heights; a horizontal facet
/// is the single node of unit weight.
fn height_rule([lo, hi]: [f64; 2], rule: &[(f64, f64)]) -> Vec<(f64, f64)> {
    if lo == hi {
        return vec![(lo, 1.0)];
    }
    rule.iter()
        .map(|&(t, w)| (lo + t * (hi - lo), w * (hi - lo)))
        .collect()
}

// The distribution of x-x' for two uniform intervals is a trapezoid; for an
// interval and a point it is uniform, and for two points a single value.
// Split at its corners and at geometric distances from zero so a thin
// slab is resolved even when the rectangle is much wider than the slab.
fn overlap_rule(a: [f64; 2], b: [f64; 2], length: f64, rule: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let point = |s: [f64; 2]| s[0] == s[1];
    if point(a) && point(b) {
        return vec![(a[0] - b[0], 1.0)];
    }
    let mut cuts = vec![a[0] - b[1], a[0] - b[0], a[1] - b[0], a[1] - b[1]];
    let (min, max) = (cuts[0], cuts[2]);
    if min < 0.0 && max > 0.0 {
        cuts.push(0.0);
    }
    let mut offset = length;
    while offset < max.max(-min) {
        for x in [offset, -offset] {
            if x > min && x < max {
                cuts.push(x);
            }
        }
        offset *= 2.0;
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    cuts.windows(2)
        .flat_map(|ab| {
            rule.iter().map(move |&(t, w)| {
                let dx = ab[1] - ab[0];
                let x = ab[0] + t * dx;
                let overlap = if point(a) || point(b) {
                    1.0
                } else {
                    a[1].min(b[1] + x) - a[0].max(b[0] + x)
                };
                (x, w * dx * overlap.max(0.0))
            })
        })
        .collect()
}

pub(super) struct Kernel<'a, T> {
    medium: &'a StratifiedMedium,
    // Permittivity of each region of `medium`, relative to vacuum.
    eps: Vec<T>,
    length: f64,
    lateral_span: f64,
    height_span: f64,
    spectra: BTreeMap<(usize, usize), Spectrum<T>>,
    tables: BTreeMap<(usize, usize, u64, u64), RadialTable<T>>,
    radial_rule: Vec<(f64, f64)>,
}
impl<'a> Kernel<'a, f64> {
    /// The electrostatic kernel of the real permittivities.
    pub(super) fn lossless(medium: &'a StratifiedMedium, facets: &[Facet]) -> Self {
        Self::new(medium, medium.eps.clone(), facets)
    }
}
impl<'a, T: Scalar> Kernel<'a, T> {
    /// `eps` holds one permittivity for each region of `medium`.
    pub(super) fn new(medium: &'a StratifiedMedium, eps: Vec<T>, facets: &[Facet]) -> Self {
        let length = (0..medium.eps.len())
            .map(|i| medium.depth(i))
            .fold(f64::INFINITY, f64::min);
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for p in facets.iter().flat_map(|f| &f.corners) {
            for i in 0..3 {
                min[i] = min[i].min(p[i]);
                max[i] = max[i].max(p[i]);
            }
        }
        for &z in medium.bounds.iter().chain(medium.ground.iter()) {
            min[2] = min[2].min(z);
            max[2] = max[2].max(z);
        }
        Self {
            medium,
            eps,
            length,
            lateral_span: (max[0] - min[0]).hypot(max[1] - min[1]),
            height_span: max[2] - min[2],
            spectra: BTreeMap::new(),
            tables: BTreeMap::new(),
            radial_rule: gauss_legendre(8),
        }
    }

    /// Sizes the quadrature and the radial tables for lateral separations
    /// up to `span` metres, rather than the span of the facets of
    /// [`Self::new`]: for a solve that never pairs facets farther apart.
    /// Call it before the first integral.
    pub(super) fn with_lateral_span(mut self, span: f64) -> Self {
        debug_assert!(self.spectra.is_empty() && self.tables.is_empty());
        self.lateral_span = span;
        self
    }

    pub(super) fn integral(
        &mut self,
        a: &Facet,
        b: &Facet,
        rules: &Rules,
        control: &SolveControl,
    ) -> Result<T, ()> {
        let (a, b) =
            if a.centroid[2] < b.centroid[2] || (a.centroid[2] == b.centroid[2] && leads(a, b)) {
                (a, b)
            } else {
                (b, a)
            };
        let lo = self.medium.region(a.centroid[2]);
        let hi = self.medium.region(b.centroid[2]);
        // Limit auxiliary storage when every conductor has a different
        // height. Eviction only recomputes a deterministic quadrature.
        if self.spectra.len() >= 16 && !self.spectra.contains_key(&(lo, hi)) {
            self.spectra.clear();
        }
        let spec = match self.spectra.entry((lo, hi)) {
            std::collections::btree_map::Entry::Vacant(e) => e.insert(Spectrum::new(
                self.medium,
                &self.eps,
                lo,
                hi,
                self.length,
                self.lateral_span,
                self.height_span,
                &self.radial_rule,
            )?),
            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
        };
        let mut result = T::ZERO;
        for &p in &spec.paths {
            let weight = if lo == hi && p.channel == 0 {
                T::ONE / self.eps[lo]
            } else {
                spec.constant[p.channel]
            };
            if weight != T::ZERO {
                result =
                    result + weight * p.integral(a, b, rules, control, !spec.nodes.is_empty())?;
            }
        }
        if spec.nodes.is_empty() {
            return Ok(result);
        }
        if let Some((ra, rb)) = aligned(a).zip(aligned(b)) {
            let xs = overlap_rule(ra[0], rb[0], self.length, &self.radial_rule);
            let ys = overlap_rule(ra[1], rb[1], self.length, &self.radial_rule);
            let tables = &mut self.tables;
            let (length, reach) = (self.length, self.lateral_span);
            // The lateral average at one height on each facet.
            let mut lateral = |za: f64, zb: f64| {
                let table = radial_table(tables, spec, (lo, hi), (za, zb), length, reach);
                xs.iter().fold(T::ZERO, |sum, &(x, wx)| {
                    let column = ys
                        .iter()
                        .fold(T::ZERO, |sum, &(y, wy)| sum + table.at(x.hypot(y)) * wy);
                    sum + column * wx
                })
            };
            let mut heights = |rule: &[(f64, f64)]| {
                let bs = height_rule(rb[2], rule);
                height_rule(ra[2], rule)
                    .into_iter()
                    .fold(T::ZERO, |sum, (za, wa)| {
                        bs.iter()
                            .fold(sum, |sum, &(zb, wb)| sum + lateral(za, zb) * (wa * wb))
                    })
            };
            if ra[2][0] == ra[2][1] && rb[2][0] == rb[2][1] {
                return Ok(result + heights(&[]));
            }
            return converged(result, control, |order| heights(&gauss_legendre(order)));
        }
        // Smooth remainder on any other pair. Increase both tensor rules
        // together; a near-singular correction that the rules cannot
        // resolve is an integral error, never a silently accepted self term.
        let table = flat_z(a).zip(flat_z(b)).map(|heights| {
            radial_table(
                &mut self.tables,
                spec,
                (lo, hi),
                heights,
                self.length,
                self.lateral_span,
            )
        });
        converged(result, control, |order| {
            let rule = gauss_legendre(order);
            a.integrate(&rule, |p| {
                b.integrate(&rule, |q| match table {
                    Some(t) => t.at((p[0] - q[0]).hypot(p[1] - q[1])),
                    None => spec.correction(p, q),
                })
            })
        })
    }
}

/// The table of the smooth remainder between heights `za` and `zb`.
fn radial_table<'t, T: Scalar>(
    tables: &'t mut BTreeMap<(usize, usize, u64, u64), RadialTable<T>>,
    spec: &Spectrum<T>,
    (lo, hi): (usize, usize),
    (za, zb): (f64, f64),
    length: f64,
    reach: f64,
) -> &'t RadialTable<T> {
    let key = (lo, hi, za.to_bits(), zb.to_bits());
    if tables.len() >= 256 && !tables.contains_key(&key) {
        tables.clear();
    }
    tables
        .entry(key)
        .or_insert_with(|| RadialTable::new(&spec.at_heights(za, zb), length, reach))
}

/// `image` plus the remainder that `estimate` returns at increasing
/// quadrature order, once consecutive estimates agree.
fn converged<T: Scalar>(
    image: T,
    control: &SolveControl,
    mut estimate: impl FnMut(usize) -> T,
) -> Result<T, ()> {
    let mut previous = estimate(2);
    for order in [4, 6, 8, 12, 16] {
        let next = estimate(order);
        if (previous - next).modulus()
            <= control.integral_tolerance * (image.modulus() + next.modulus())
        {
            return Ok(image + next);
        }
        previous = next;
    }
    Err(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::capacitance::admittance::Complex;
    use crate::capacitance::gauss;
    use crate::stackup::DielectricLayer;

    // Unit-length layers for the kernel tests; this bypasses µm conversion.
    fn medium(bounds: Vec<f64>, eps: Vec<f64>, ground: Option<f64>) -> StratifiedMedium {
        StratifiedMedium {
            sigma: vec![0.0; eps.len()],
            loss: vec![0.0; eps.len()],
            bounds,
            eps,
            ground,
        }
    }
    // Invert the point kernel independently of panel averaging/tabulation.
    fn green(m: &StratifiedMedium, a: f64, b: f64, rho: f64) -> f64 {
        green_with(m, &m.eps, a, b, rho)
    }
    // The same with the permittivity of each region given, real or complex.
    fn green_with<T: Scalar>(m: &StratifiedMedium, eps: &[T], a: f64, b: f64, rho: f64) -> T {
        let (a, b) = (a.min(b), a.max(b));
        let (lo, hi) = (m.region(a), m.region(b));
        let length = (0..m.eps.len())
            .map(|i| m.depth(i))
            .fold(f64::INFINITY, f64::min);
        let spec = Spectrum::new(m, eps, lo, hi, length, 8.0, 8.0, &gauss_legendre(8)).unwrap();
        let mut g = spec.correction([0., 0., a], [rho, 0., b]);
        for p in &spec.paths {
            let weight = if p.channel == 0 && lo == hi {
                T::ONE / eps[lo]
            } else {
                spec.constant[p.channel]
            };
            g = g + weight / rho.hypot(p.distance(a, b));
        }
        g
    }
    fn c(re: f64, im: f64) -> Complex {
        Complex { re, im }
    }
    fn close_complex(x: Complex, y: Complex, rtol: f64) {
        assert!(
            (x - y).modulus() <= rtol * x.modulus().max(y.modulus()),
            "{x:?} vs {y:?}"
        );
    }
    fn close(x: f64, y: f64, rtol: f64) {
        assert!(
            (x - y).abs() <= rtol * x.abs().max(y.abs()),
            "{x:e} vs {y:e}"
        );
    }

    #[test]
    fn bessel_matches_angular_average() {
        // DLMF 10.9.1. Composite Gauss along the half circle, including
        // both sides of the change from the power to asymptotic series.
        let rule = gauss_legendre(12);
        for x in [0., 0.5, 2.4, 8., 11.99, 12., 12.4, 20., 80., 750.] {
            let reference: f64 = (0..256)
                .map(|i| {
                    gauss(
                        &|t| (x * (PI * t).cos()).cos(),
                        f64::from(i) / 256.,
                        f64::from(i + 1) / 256.,
                        &rule,
                    )
                })
                .sum();
            assert!(
                (j0(x) - reference).abs() < 3e-12,
                "J0({x}) = {}, expected {reference}",
                j0(x)
            );
        }
    }

    #[test]
    fn spectral_interface_potential_flux_and_reciprocity() {
        let m = medium(vec![0., 0.4, 1.], vec![2., 8., 3., 1.], None);
        let flipped = medium(vec![-1., -0.4, 0.], vec![1., 3., 8., 2.], None);
        let source = 0.25;
        for &z in &[-0.2, 0.2, 0.6, 1.2] {
            close(
                green(&m, z, source, 0.31),
                green(&flipped, -z, -source, 0.31),
                5e-12,
            );
        }
        // Independent one-sided extrapolants and second-order one-sided
        // derivatives. No sample of the value exactly on the face.
        let h = 1e-5;
        for (i, &z) in m.bounds.iter().enumerate() {
            let side = |h: f64| {
                let [v1, v2, v3] = [1., 2., 3.].map(|n| green(&m, z + n * h, source, 0.31));
                (
                    3. * v1 - 3. * v2 + v3,
                    (-5. * v1 + 8. * v2 - 3. * v3) / (2. * h),
                )
            };
            let (a, da) = side(-h);
            let (b, db) = side(h);
            close(a, b, 1e-10);
            close(m.eps[i] * da, m.eps[i + 1] * db, 2e-7);
        }
    }

    #[test]
    fn distant_grounded_sheets_resolve_the_screened_coupling() {
        let h = 0.3;
        let film = medium(vec![h], vec![2., 1.], Some(0.));
        let square =
            |x| Facet::new(&[[x, 0., h], [x + 1., 0., h], [x + 1., 1., h], [x, 1., h]]).unwrap();
        let facets = [square(0.), square(50.)];
        let value = Kernel::lossless(&film, &facets)
            .integral(
                &facets[0],
                &facets[1],
                &Rules::new(),
                &SolveControl::default(),
            )
            .unwrap();
        let rule = gauss_legendre(6);
        let expected = facets[0].integrate(&rule, |a| {
            facets[1].integrate(&rule, |b| {
                let rho = (a[0] - b[0]).hypot(a[1] - b[1]);
                let r: f64 = -1. / 3.;
                (1..48)
                    .map(|n| {
                        let height = 2. * f64::from(n) * h;
                        let image = rho.hypot(height);
                        (1. - r * r) * r.powi(n - 1) * height * height
                            / (rho * image * (rho + image))
                    })
                    .sum()
            })
        });
        close(value, expected, 1e-5);
    }

    // The remainder is additive over pieces of the panels, and on pieces no
    // longer than the slab depth the tensor rule over the point kernel, with
    // no table or overlap weights, resolves it.
    #[test]
    fn long_aligned_rectangles_match_sums_over_short_pieces() {
        let m = medium(vec![1., 1.4], vec![3.9, 4.2, 1.], Some(0.));
        let (x, y, z) = (4.0, 0.2, [1.0, 1.2]);
        // The top face, a side wall, an end cap and a face in the upper region.
        let face = |[x0, x1]: [f64; 2], z: f64| {
            Facet::new(&[[x0, 0., z], [x1, 0., z], [x1, y, z], [x0, y, z]]).unwrap()
        };
        let wall = |[x0, x1]: [f64; 2]| {
            Facet::new(&[
                [x0, 0., z[0]],
                [x1, 0., z[0]],
                [x1, 0., z[1]],
                [x0, 0., z[1]],
            ])
            .unwrap()
        };
        let cap =
            Facet::new(&[[0., 0., z[0]], [0., y, z[0]], [0., y, z[1]], [0., 0., z[1]]]).unwrap();
        let pieces: Vec<[f64; 2]> = (0..8)
            .map(|i| [f64::from(i), f64::from(i + 1)].map(|n| n * x / 8.))
            .collect();
        let tops: Vec<_> = pieces.iter().map(|&p| face(p, z[1])).collect();
        let walls: Vec<_> = pieces.iter().map(|&p| wall(p)).collect();
        let uppers: Vec<_> = pieces.iter().map(|&p| face(p, 1.6)).collect();
        let cases = [
            (face([0., x], z[1]), tops, wall([0., x]), walls.clone()),
            (wall([0., x]), walls.clone(), wall([0., x]), walls.clone()),
            (cap.clone(), vec![cap], wall([0., x]), walls.clone()),
            (wall([0., x]), walls, face([0., x], 1.6), uppers),
        ];
        let rules = Rules::new();
        let control = SolveControl::default();
        let rule = gauss_legendre(6);
        for (case, (a, a_pieces, b, b_pieces)) in cases.into_iter().enumerate() {
            let all = [a.clone(), b.clone()];
            let mut kernel = Kernel::lossless(&m, &all);
            let value = kernel.integral(&a, &b, &rules, &control).unwrap();
            let (a, b) = if a.centroid[2] <= b.centroid[2] {
                ((a, a_pieces), (b, b_pieces))
            } else {
                ((b, b_pieces), (a, a_pieces))
            };
            let spec = &kernel.spectra[&(m.region(a.0.centroid[2]), m.region(b.0.centroid[2]))];
            let images: f64 = spec
                .paths
                .iter()
                .map(|p| {
                    let lo = m.region(a.0.centroid[2]);
                    let weight = if lo == m.region(b.0.centroid[2]) && p.channel == 0 {
                        1. / m.eps[lo]
                    } else {
                        spec.constant[p.channel]
                    };
                    weight * p.integral(&a.0, &b.0, &rules, &control, true).unwrap()
                })
                .sum();
            let expected: f64 = a
                .1
                .iter()
                .flat_map(|a| b.1.iter().map(move |b| (a, b)))
                .map(|(a, b)| a.integrate(&rule, |p| b.integrate(&rule, |q| spec.correction(p, q))))
                .sum();
            let remainder = value - images;
            // The remainder must matter for the comparison to test it.
            assert!(remainder.abs() > 1e-3 * value, "case {case}: {remainder:e}");
            assert!(
                (remainder - expected).abs() < 1e-7 * value,
                "case {case}: {remainder:e} vs {expected:e} of {value:e}"
            );
        }
    }

    #[test]
    fn point_kernel_matches_half_spaces_and_grounded_film() {
        let m = medium(vec![0.], vec![8., 2.], None);
        let rho: f64 = 0.7;
        for (a, b, z, eps, r) in [(0.1, 0.5, 0.6, 2., -0.6), (-0.7, -0.3, 1., 8., 0.6)] {
            close(
                green(&m, a, b, rho),
                (1. / rho.hypot(a - b) + r / rho.hypot(z)) / eps,
                1e-12,
            );
        }
        close(
            green(&m, -0.3, 0.5, rho),
            2. / (10. * rho.hypot(0.8)),
            1e-12,
        );

        // A grounded uniform film of depth one, observed from air. Expand
        // the single-film denominator geometrically for an independent oracle.
        let film = medium(vec![1.], vec![3., 1.], Some(0.));
        let r: f64 = -0.5;
        for rho in [0.01_f64, 0.2, 1., 3.] {
            let mut g = (1. + r) / rho;
            for n in 1..90 {
                g -= (1. - r * r) * r.powi(n - 1) / rho.hypot(f64::from(2 * n));
            }
            close(green(&film, 1., 1., rho), g, 1e-10);
            assert!(green(&film, 0., 1.2, rho).abs() < 5e-14);
        }
    }

    #[test]
    fn complex_point_kernel_matches_half_spaces_and_grounded_film() {
        // The real fixtures of the test above with a conductive lower
        // region: every image weight is the same rational function of the
        // permittivities, now complex.
        let m = medium(vec![0.], vec![8., 2.], None);
        let (below, above) = (c(8., -3.), c(2., 0.));
        let eps = [below, above];
        let r = (above - below) / (above + below);
        let rho: f64 = 0.7;
        for (a, b, z, e, sign) in [(0.1, 0.5, 0.6, above, 1.), (-0.7, -0.3, 1., below, -1.)] {
            let expected = (Complex::ONE / rho.hypot(a - b) + r * sign / rho.hypot(z)) / e;
            close_complex(green_with(&m, &eps, a, b, rho), expected, 1e-12);
        }
        close_complex(
            green_with(&m, &eps, -0.3, 0.5, rho),
            c(2., 0.) / (above + below) / rho.hypot(0.8),
            1e-12,
        );

        // A grounded conductive film of depth one, observed from air: the
        // geometric series of its images, |r| = 0.79.
        let film = medium(vec![1.], vec![3., 1.], Some(0.));
        let eps = [c(3., -4.), c(1., 0.)];
        let r = (eps[1] - eps[0]) / (eps[1] + eps[0]);
        assert_eq!(r, c(-0.75, 0.25));
        for rho in [0.01_f64, 0.2, 1., 3.] {
            let mut g = (Complex::ONE + r) / rho;
            let mut power = Complex::ONE;
            for n in 1..400 {
                g = g - (Complex::ONE - r * r) * power / rho.hypot(f64::from(2 * n));
                power = power * r;
            }
            close_complex(green_with(&film, &eps, 1., 1., rho), g, 1e-10);
            assert!(green_with(&film, &eps, 0., 1.2, rho).modulus() < 5e-14);
        }
        // With no conduction the complex kernel is the real one.
        let real = [c(3., 0.), c(1., 0.)];
        for rho in [0.2, 3.] {
            let g = green_with(&film, &real, 0.4, 1.3, rho);
            close(g.re, green(&film, 0.4, 1.3, rho), 1e-14);
            assert_eq!(g.im, 0.0);
        }
    }

    #[test]
    fn slabs_that_differ_in_conductivity_alone_stay_apart() {
        let stack = |slabs: &[(f64, f64, f64, f64)]| Stackup {
            dielectrics: slabs
                .iter()
                .map(
                    |&(z_bottom_um, thickness_um, epsilon_r, conductivity_s_per_m)| {
                        DielectricLayer {
                            z_bottom_um,
                            thickness_um,
                            epsilon_r,
                            conductivity_s_per_m,
                            loss_tangent: 0.0,
                        }
                    },
                )
                .collect(),
            conductors: vec![],
            vias: vec![],
            reference_temperature_c: None,
        };
        // Bulk and epi silicon under an oxide, written out of order.
        let epi_on_bulk = stack(&[(3., 2., 11.9, 10.), (5., 1., 3.9, 0.), (0., 3., 11.9, 1e4)]);
        let m = StratifiedMedium::new(&epi_on_bulk, 1., Backside::Ground).unwrap();
        assert_eq!(m.bounds, [3., 5., 6.].map(|z| z * MICROMETRE));
        assert_eq!(
            m.regions().collect::<Vec<_>>(),
            [
                (11.9, 1e4, 0.),
                (11.9, 10., 0.),
                (3.9, 0., 0.),
                (1., 0., 0.)
            ]
        );
        assert_eq!(m.ground(), Some(0.));
        assert!(!m.is_lossless());
        // The electrostatic solve sees one silicon region.
        let insulating = m.electrostatic();
        assert_eq!(insulating.bounds, [5., 6.].map(|z| z * MICROMETRE));
        assert_eq!(
            insulating.regions().collect::<Vec<_>>(),
            [(11.9, 0., 0.), (3.9, 0., 0.), (1., 0., 0.)]
        );
        assert!(insulating.is_lossless());

        // Equal in both, two slabs are one region; an open backside and
        // the upper half-space are lossless.
        let split = stack(&[(0., 1., 11.9, 10.), (1., 1., 11.9, 10.), (2., 1., 11.9, 0.)]);
        let m = StratifiedMedium::new(&split, 11.9, Backside::Open { epsilon_r: 11.9 }).unwrap();
        assert_eq!(m.bounds, [0., 2. * MICROMETRE]);
        assert_eq!(
            m.regions().collect::<Vec<_>>(),
            [(11.9, 0., 0.), (11.9, 10., 0.), (11.9, 0., 0.)]
        );
        assert!(m.electrostatic().bounds.is_empty());

        for sigma in [-1., -1e-300, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let error = StratifiedMedium::new(&stack(&[(0., 1., 3., sigma)]), 1., Backside::Ground)
                .unwrap_err();
            assert!(
                matches!(error, SolveError::InvalidConductivity(s) if s.to_bits() == sigma.to_bits()),
                "{sigma}: {error:?}"
            );
        }
    }

    #[test]
    fn slabs_that_differ_in_dielectric_loss_alone_stay_apart() {
        let slab = |z_bottom_um, loss_tangent| DielectricLayer {
            z_bottom_um,
            thickness_um: 1.,
            epsilon_r: 4.,
            conductivity_s_per_m: 0.,
            loss_tangent,
        };
        let mut stack = Stackup {
            dielectrics: vec![slab(0., 0.5), slab(1., 0.25), slab(2., 0.25)],
            conductors: vec![],
            vias: vec![],
            reference_temperature_c: None,
        };
        let m = StratifiedMedium::new(&stack, 4., Backside::Ground).unwrap();
        assert_eq!(m.bounds, [1., 3.].map(|z| z * MICROMETRE));
        assert_eq!(
            m.regions().collect::<Vec<_>>(),
            [(4., 0., 2.), (4., 0., 1.), (4., 0., 0.)]
        );
        assert!(m.is_insulating() && m.has_dielectric_loss() && !m.is_lossless());
        let insulating = m.electrostatic();
        assert!(insulating.bounds.is_empty() && insulating.is_lossless());

        for tangent in [-1., -1e-300, f64::NAN, f64::INFINITY, f64::MAX] {
            stack.dielectrics = vec![slab(0., tangent)];
            let error = StratifiedMedium::new(&stack, 1., Backside::Ground).unwrap_err();
            assert!(
                matches!(error, SolveError::InvalidLossTangent(t) if t.to_bits() == tangent.to_bits()),
                "{tangent}: {error:?}"
            );
        }
    }
}
