//! Electrostatic Green function for a stack of planar lossless dielectrics.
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
//! For horizontal sheets the smooth inverse is interpolated in lateral
//! distance by degree-seven polynomials. For two axis-aligned rectangles
//! the double panel average reduces to the product of the overlap lengths
//! in x and y, integrated by eight-point Gauss rules split at trapezoid
//! corners and at distances d, 2d, 4d, … from zero. This resolves the
//! near field of a thin slab below a wide panel. Other facets use tensor
//! Gauss rules of increasing order up to 16 and require consecutive
//! estimates to agree within [`SolveControl::integral_tolerance`] times
//! the sum of the magnitudes of the image and remainder integrals.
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
    // bounds[i] separates eps[i] and eps[i+1]. Ground terminates region 0.
    bounds: Vec<f64>,
    eps: Vec<f64>,
    ground: Option<f64>,
}

fn same_height(a: f64, b: f64) -> bool {
    (a - b).abs() <= 16.0 * f64::EPSILON * a.abs().max(b.abs()).max(MICROMETRE)
}

impl StratifiedMedium {
    /// Resolve the insulating slabs in a stackup and the two exterior conditions.
    /// Adjacent faces may differ by 16 machine epsilons times the larger of
    /// 1 µm and their absolute heights. The upper slab's bottom fixes the
    /// shared height. Equal-permittivity neighbors have zero reflection.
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
        let (base, ground) = match backside {
            Backside::Open { epsilon_r } => (check_eps(epsilon_r)?, None),
            Backside::Ground => (first.epsilon_r, Some(first.z_bottom_um * MICROMETRE)),
        };
        let mut medium = Self {
            eps: vec![base],
            bounds: vec![],
            ground,
        };
        let mut previous = None;
        let mut previous_bottom = f64::NEG_INFINITY;
        for (index, slab) in slabs {
            check_eps(slab.epsilon_r)?;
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
            medium.interface(bottom, slab.epsilon_r);
            previous_bottom = bottom;
            previous = Some(top);
        }
        medium.interface(previous.unwrap(), top_epsilon_r);
        Ok(medium)
    }

    fn interface(&mut self, z: f64, epsilon: f64) {
        if Some(&epsilon) != self.eps.last() {
            self.bounds.push(z);
            self.eps.push(epsilon);
        }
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
pub fn solve_stratified(
    panels: &PanelMesh,
    medium: &StratifiedMedium,
    control: &SolveControl,
) -> Result<Maxwell, SolveError> {
    if medium.bounds.is_empty() {
        return solve_with(panels, control, medium.ground, medium.eps[0], None);
    }
    solve_with(panels, control, medium.ground, 1.0, Some(medium))
}

fn reflection(a: f64, b: f64) -> f64 {
    let scale = a.max(b);
    (a / scale - b / scale) / (a / scale + b / scale)
}

/// For source in lo, receiver in hi: direct, lower bounce, upper bounce,
/// and double bounce. In the same region the direct wave is extracted
/// exactly and the last coefficient applies to both translated images.
fn coefficients(m: &StratifiedMedium, lo: usize, hi: usize, k: f64) -> [f64; 4] {
    let propagation = |i| (-2.0 * k * m.depth(i)).exp();
    let mut lower = if m.ground.is_some() { -1.0 } else { 0.0 };
    for i in 0..lo {
        let r = reflection(m.eps[i + 1], m.eps[i]);
        let s = lower * propagation(i);
        lower = (r + s) / (1.0 + r * s);
    }
    let mut upper = 0.0;
    let mut upper_hi = 0.0;
    let mut transmission = 1.0;
    for i in (lo..m.bounds.len()).rev() {
        if i + 1 == hi {
            upper_hi = upper;
        }
        let s = upper * propagation(i + 1);
        let r = reflection(m.eps[i], m.eps[i + 1]);
        if i < hi {
            let scale = m.eps[i].max(m.eps[i + 1]);
            let transmitted = 2.0 * (m.eps[i] / scale) / (m.eps[i] / scale + m.eps[i + 1] / scale);
            transmission *= transmitted / (1.0 + r * s);
        }
        upper = (r + s) / (1.0 + r * s);
    }
    if lo == hi {
        upper_hi = upper;
    }
    let gain = transmission / (m.eps[lo] * (1.0 - lower * upper * propagation(lo)));
    [
        if lo == hi { 0.0 } else { gain },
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

struct Spectrum {
    paths: Vec<Image>,
    constant: [f64; 4],
    // (wavenumber, quadrature-weighted four residual coefficients)
    nodes: Vec<(f64, [f64; 4])>,
}

impl Spectrum {
    fn new(
        m: &StratifiedMedium,
        lo: usize,
        hi: usize,
        length: f64,
        lateral_span: f64,
        height_span: f64,
        rule: &[(f64, f64)],
    ) -> Result<Self, ()> {
        let constant = coefficients(m, lo, hi, f64::INFINITY);
        if !constant.iter().all(|c| c.is_finite()) {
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
        let contrast = m.eps.iter().copied().fold(0.0, f64::max)
            / m.eps.iter().copied().fold(f64::INFINITY, f64::min);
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
                let c = coefficients(m, lo, hi, k);
                let weights = std::array::from_fn(|i| w * (b - a) * (c[i] - constant[i]));
                if weights.iter().any(|v| !v.is_finite()) {
                    return Err(());
                }
                if weights.iter().any(|&v| v != 0.0) {
                    spectrum.nodes.push((k, weights));
                }
            }
            a = b;
            step = (2.0 * step).min(max_step);
        }
        Ok(spectrum)
    }

    fn at_heights(&self, a: f64, b: f64) -> Vec<(f64, f64)> {
        self.nodes
            .iter()
            .map(|&(k, weights)| {
                let w = self
                    .paths
                    .iter()
                    .map(|p| weights[p.channel] * (-k * p.distance(a, b)).exp())
                    .sum();
                (k, w)
            })
            .collect()
    }

    fn correction(&self, a: [f64; 3], b: [f64; 3]) -> f64 {
        let rho = (a[0] - b[0]).hypot(a[1] - b[1]);
        let mut heights = [(0, 0.0); 5];
        for (slot, path) in heights.iter_mut().zip(&self.paths) {
            *slot = (path.channel, path.distance(a[2], b[2]));
        }
        let heights = &heights[..self.paths.len()];
        self.nodes
            .iter()
            .map(|&(k, w)| {
                let amplitude: f64 = heights.iter().map(|&(c, h)| w[c] * (-k * h).exp()).sum();
                j0(k * rho) * amplitude
            })
            .sum()
    }
}

// On parallel sheets the smooth remainder depends on lateral distance
// alone. Tabulate it once per height pair. Intervals grow with distance
// at most as one eighth of (rho + shortest slab thickness).
struct RadialTable {
    ends: Vec<f64>,
    polynomials: Vec<[f64; 8]>,
}
impl RadialTable {
    fn new(nodes: &[(f64, f64)], length: f64, reach: f64) -> Self {
        let mut table = Self {
            ends: vec![0.0],
            polynomials: vec![],
        };
        let mut lo = 0.0;
        while lo <= reach {
            let width = 0.125 * (length + lo);
            let samples = std::array::from_fn(|i| {
                let rho = lo + width * (i as f64 / 7.0);
                nodes.iter().map(|&(k, w)| w * j0(k * rho)).sum::<f64>()
            });
            let mut diff: [f64; 8] = samples;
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
    fn at(&self, rho: f64) -> f64 {
        let i = self.ends[1..]
            .partition_point(|&end| end < rho)
            .min(self.polynomials.len() - 1);
        let t = 7.0 * (rho - self.ends[i]) / (self.ends[i + 1] - self.ends[i]);
        let p = &self.polynomials[i];
        (0..7).rev().fold(p[7], |v, j| p[j] + (t - j as f64) * v)
    }
}

fn flat_z(f: &Facet) -> Option<f64> {
    let z = f.corners[0][2];
    f.corners.iter().all(|p| p[2] == z).then_some(z)
}

fn rect_xy(f: &Facet) -> Option<[[f64; 2]; 2]> {
    if f.count != 4 || flat_z(f).is_none() {
        return None;
    }
    for i in 0..4 {
        let (a, b) = (f.corners[i], f.corners[(i + 1) % 4]);
        if a[0] != b[0] && a[1] != b[1] {
            return None;
        }
    }
    Some(std::array::from_fn(|i| {
        let a = f.corners[0][i];
        let b = f.corners[2][i];
        [a.min(b), a.max(b)]
    }))
}

// The distribution of x-x' for two uniform intervals is a trapezoid.
// Split at its corners and at geometric distances from zero so a thin
// slab is resolved even when the rectangle is much wider than the slab.
fn overlap_rule(a: [f64; 2], b: [f64; 2], length: f64, rule: &[(f64, f64)]) -> Vec<(f64, f64)> {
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
                let overlap = a[1].min(b[1] + x) - a[0].max(b[0] + x);
                (x, w * dx * overlap.max(0.0))
            })
        })
        .collect()
}

pub(super) struct Kernel<'a> {
    medium: &'a StratifiedMedium,
    length: f64,
    lateral_span: f64,
    height_span: f64,
    spectra: BTreeMap<(usize, usize), Spectrum>,
    tables: BTreeMap<(usize, usize, u64, u64), RadialTable>,
    radial_rule: Vec<(f64, f64)>,
}
impl<'a> Kernel<'a> {
    pub(super) fn new(medium: &'a StratifiedMedium, facets: &[Facet]) -> Self {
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
            length,
            lateral_span: (max[0] - min[0]).hypot(max[1] - min[1]),
            height_span: max[2] - min[2],
            spectra: BTreeMap::new(),
            tables: BTreeMap::new(),
            radial_rule: gauss_legendre(8),
        }
    }

    pub(super) fn integral(
        &mut self,
        a: &Facet,
        b: &Facet,
        rules: &Rules,
        control: &SolveControl,
    ) -> Result<f64, ()> {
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
                lo,
                hi,
                self.length,
                self.lateral_span,
                self.height_span,
                &self.radial_rule,
            )?),
            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
        };
        let mut result = 0.0;
        for &p in &spec.paths {
            let weight = if lo == hi && p.channel == 0 {
                1.0 / self.medium.eps[lo]
            } else {
                spec.constant[p.channel]
            };
            if weight != 0.0 {
                result += weight * p.integral(a, b, rules, control, !spec.nodes.is_empty())?;
            }
        }
        if spec.nodes.is_empty() {
            return Ok(result);
        }
        let horizontal = flat_z(a).zip(flat_z(b));
        let table = horizontal.map(|(za, zb)| {
            let key = (lo, hi, za.to_bits(), zb.to_bits());
            if self.tables.len() >= 256 && !self.tables.contains_key(&key) {
                self.tables.clear();
            }
            &*self.tables.entry(key).or_insert_with(|| {
                RadialTable::new(&spec.at_heights(za, zb), self.length, self.lateral_span)
            })
        });
        if let (Some(table), Some(ra), Some(rb)) = (table, rect_xy(a), rect_xy(b)) {
            let xs = overlap_rule(ra[0], rb[0], self.length, &self.radial_rule);
            let ys = overlap_rule(ra[1], rb[1], self.length, &self.radial_rule);
            for (x, wx) in xs {
                result += wx
                    * ys.iter()
                        .map(|&(y, wy)| wy * table.at(x.hypot(y)))
                        .sum::<f64>();
            }
            return Ok(result);
        }
        // Smooth remainder on general facets. Increase both tensor rules
        // together; a near-singular correction that the rules cannot
        // resolve is an integral error, never a silently accepted self term.
        let spatial = |order| {
            let rule = gauss_legendre(order);
            a.integrate(&rule, |p| {
                b.integrate(&rule, |q| match table {
                    Some(t) => t.at((p[0] - q[0]).hypot(p[1] - q[1])),
                    None => spec.correction(p, q),
                })
            })
        };
        let mut previous = spatial(2);
        for order in [4, 6, 8, 12, 16] {
            let next = spatial(order);
            if (previous - next).abs() <= control.integral_tolerance * (result.abs() + next.abs()) {
                return Ok(result + next);
            }
            previous = next;
        }
        Err(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::capacitance::gauss;

    // Unit-length layers for the kernel tests; this bypasses µm conversion.
    fn medium(bounds: Vec<f64>, eps: Vec<f64>, ground: Option<f64>) -> StratifiedMedium {
        StratifiedMedium {
            bounds,
            eps,
            ground,
        }
    }
    // Invert the point kernel independently of panel averaging/tabulation.
    fn green(m: &StratifiedMedium, a: f64, b: f64, rho: f64) -> f64 {
        let (a, b) = (a.min(b), a.max(b));
        let (lo, hi) = (m.region(a), m.region(b));
        let length = (0..m.eps.len())
            .map(|i| m.depth(i))
            .fold(f64::INFINITY, f64::min);
        let spec = Spectrum::new(m, lo, hi, length, 8.0, 8.0, &gauss_legendre(8)).unwrap();
        let mut g = spec.correction([0., 0., a], [rho, 0., b]);
        for p in &spec.paths {
            let weight = if p.channel == 0 && lo == hi {
                1. / m.eps[lo]
            } else {
                spec.constant[p.channel]
            };
            g += weight / rho.hypot(p.distance(a, b));
        }
        g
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
        let value = Kernel::new(&film, &facets)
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
}
