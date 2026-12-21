//! Canonical RC geometries with independently recorded reference values.
//! Load them with [`suite`]. Use [`Case::evaluate`] to exercise the analytic
//! models, or [`Reference::compare`] to check an extraction in the same units.
//!
//! The square-count bend correction is `1 − 2 ln(2)/π` squares
//! ([Hall, 1968](https://doi.org/10.1016/0040-6090(68)90046-1)). Finite rectangular
//! plates use the [Palmer edge factors, Eq. 2](https://doi.org/10.1186/s43067-020-00022-7).
//! Microstrips use the quasi-static Hammerstad–Jensen equations reproduced in
//! M. Steer, *Microwave and RF Design II*, [§3.5] and [§5.6]. The modal capacitance
//! is `C′ = √ε_eff/(c Z)`. The RC ladder uses Elmore's first moment
//! `Σ R_common C` ([Elmore, 1948](https://doi.org/10.1063/1.1697872)).
//! Each fixture records its geometry, contacts, equation and acceptance band.
//!
//! [§3.5]: https://eng.libretexts.org/Bookshelves/Electrical_Engineering/Electronics/Microwave_and_RF_Design_II_-_Transmission_Lines_(Steer)/03%3A_Planar_Transmission_Lines/3.05%3A_Microstrip_Transmission_Lines
//! [§5.6]: https://eng.libretexts.org/Bookshelves/Electrical_Engineering/Electronics/Microwave_and_RF_Design_II_-_Transmission_Lines_(Steer)/05%3A_Coupled_Lines_and_Applications/5.06%3A_Formulas_for_Impedance_of_Coupled_Microstrip_Lines

use serde::{Deserialize, Serialize};
use std::f64::consts::{LN_2, PI};
use std::num::NonZeroU16;

/// Deserialize the bundled JSON, also available in the repository's `benchmarks/`.
pub fn suite() -> serde_json::Result<Vec<Case>> {
    serde_json::from_str(include_str!("../benchmarks/analytic-rc.json"))
}

#[derive(Debug, Deserialize)]
pub struct Case {
    pub id: String,
    pub geometry: String,
    pub terminals: String,
    pub source: String,
    pub inputs: Inputs,
    pub expected: Vec<Reference>,
}

/// Lengths are in micrometres. Sheet resistance is in ohms per square.
#[derive(Debug, Deserialize)]
#[serde(tag = "model", rename_all = "snake_case", deny_unknown_fields)]
pub enum Inputs {
    Bar {
        length_um: f64,
        width_um: f64,
        sheet_ohm: f64,
    },
    Bend {
        leg_a_um: f64,
        leg_b_um: f64,
        width_um: f64,
        sheet_ohm: f64,
    },
    ViaChain {
        banks: NonZeroU16,
        cuts_per_bank: NonZeroU16,
        cut_ohm: f64,
        link_length_um: f64,
        link_width_um: f64,
        sheet_ohm: f64,
    },
    SlottedStrap {
        length_um: f64,
        width_um: f64,
        slot_width_um: f64,
        sheet_ohm: f64,
    },
    Plates {
        width_um: f64,
        length_um: f64,
        gap_um: f64,
        epsilon_r: f64,
    },
    Microstrip {
        width_um: f64,
        height_um: f64,
        epsilon_r: f64,
    },
    /// Steer's equal-width pair specialized to strip width = substrate height.
    CoupledStrips {
        width_and_height_um: f64,
        gap_um: f64,
        epsilon_r: f64,
    },
    Crossing {
        lower_width_um: f64,
        upper_width_um: f64,
        gap_um: f64,
        epsilon_r: f64,
    },
    RcLine {
        length_um: f64,
        ohm_per_um: f64,
        ff_per_um: f64,
        segments: NonZeroU16,
    },
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum Tolerance {
    /// Maximum absolute error in the reference's units.
    Absolute(f64),
    /// Maximum error as a fraction of the absolute reference value.
    Relative(f64),
}

#[derive(Debug, Deserialize)]
pub struct Reference {
    pub quantity: String,
    pub value: f64,
    pub unit: String,
    pub tolerance: Tolerance,
}

#[derive(Debug, Serialize, Deserialize, PartialEq)]
pub struct Measurement {
    pub case_id: String,
    pub quantity: String,
    pub actual: f64,
    pub reference: f64,
    pub unit: String,
    pub tolerance: Tolerance,
    pub passed: bool,
}

#[derive(Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct BenchmarkReport {
    pub measurements: Vec<Measurement>,
}

impl Reference {
    /// Compare a finite result against the inclusive band in this reference's units.
    pub fn compare(&self, case_id: &str, actual: f64) -> Result<Measurement, String> {
        let (tol, bound) = match self.tolerance {
            Tolerance::Absolute(t) => (t, t),
            Tolerance::Relative(t) => (t, t * self.value.abs()),
        };
        if !actual.is_finite() || !self.value.is_finite() || tol < 0.0 || !bound.is_finite() {
            return Err(format!(
                "{case_id}/{} has an invalid value or tolerance",
                self.quantity
            ));
        }
        Ok(Measurement {
            case_id: case_id.into(),
            quantity: self.quantity.clone(),
            actual,
            reference: self.value,
            unit: self.unit.clone(),
            tolerance: self.tolerance,
            passed: (actual - self.value).abs() <= bound,
        })
    }
}

impl Case {
    /// Evaluate every model output against its named reference, checking units.
    pub fn evaluate(&self) -> Result<Vec<Measurement>, String> {
        let outputs = self.inputs.outputs();
        if outputs.len() != self.expected.len() {
            return Err(format!("{} has the wrong number of references", self.id));
        }
        outputs
            .into_iter()
            .map(|(name, unit, value)| {
                let reference = self
                    .expected
                    .iter()
                    .find(|r| r.quantity == name && r.unit == unit)
                    .ok_or_else(|| format!("{} lacks a reference for {name} in {unit}", self.id))?;
                reference.compare(&self.id, value)
            })
            .collect()
    }
}

// ε₀ (F/m) × 10⁻⁶ m/µm × 10¹⁵ fF/F.
const EPSILON_0_FF_PER_UM: f64 = 8.854_187_812_8e-3;
const C_M_PER_S: f64 = 299_792_458.0;

impl Inputs {
    fn outputs(&self) -> Vec<(&'static str, &'static str, f64)> {
        use Inputs::*;
        let resistance = |r| vec![("resistance", "ohm", r)];
        match *self {
            Bar {
                length_um,
                width_um,
                sheet_ohm,
            } => resistance(sheet_ohm * length_um / width_um),
            Bend {
                leg_a_um,
                leg_b_um,
                width_um,
                sheet_ohm,
            } => {
                let corner = 1.0 - 2.0 * LN_2 / PI;
                resistance(sheet_ohm * ((leg_a_um + leg_b_um) / width_um + corner))
            }
            ViaChain {
                banks,
                cuts_per_bank,
                cut_ohm,
                link_length_um,
                link_width_um,
                sheet_ohm,
            } => {
                let banks = f64::from(banks.get());
                let bank = cut_ohm / f64::from(cuts_per_bank.get());
                let link = sheet_ohm * link_length_um / link_width_um;
                resistance(banks * bank + (banks - 1.0) * link)
            }
            SlottedStrap {
                length_um,
                width_um,
                slot_width_um,
                sheet_ohm,
            } => resistance(sheet_ohm * length_um / (width_um - slot_width_um)),
            Plates {
                width_um,
                length_um,
                gap_um,
                epsilon_r,
            } => {
                let area = EPSILON_0_FF_PER_UM * epsilon_r * width_um * length_um / gap_um;
                let edge = |side_um: f64| {
                    let ratio = PI * side_um / gap_um;
                    1.0 + (1.0 + (2.0 * ratio).ln()) / ratio
                };
                vec![
                    ("area_capacitance", "fF", area),
                    (
                        "finite_capacitance",
                        "fF",
                        area * edge(width_um) * edge(length_um),
                    ),
                ]
            }
            Microstrip {
                width_um,
                height_um,
                epsilon_r,
            } => {
                let u = width_um / height_um;
                let (z_air, ab) = strip_parameters(u, epsilon_r);
                let effective = effective_permittivity(epsilon_r, (1.0 + 10.0 / u).powf(-ab));
                vec![(
                    "capacitance_per_length",
                    "pF/m",
                    1e12 * effective / (C_M_PER_S * z_air),
                )]
            }
            CoupledStrips {
                width_and_height_um,
                gap_um,
                epsilon_r,
            } => {
                let (even, odd) = coupled_modes(gap_um / width_and_height_um, epsilon_r);
                vec![
                    ("self_per_length", "pF/m", (even + odd) / 2.0),
                    ("mutual_per_length", "pF/m", (odd - even) / 2.0),
                ]
            }
            Crossing {
                lower_width_um,
                upper_width_um,
                gap_um,
                epsilon_r,
            } => {
                let c = EPSILON_0_FF_PER_UM * epsilon_r * lower_width_um * upper_width_um / gap_um;
                vec![("coupling", "fF", c)]
            }
            RcLine {
                length_um,
                ohm_per_um,
                ff_per_um,
                segments,
            } => {
                let n = segments.get();
                let segment_um = length_um / f64::from(n);
                let r = segment_um * ohm_per_um;
                let c = segment_um * ff_per_um;
                let delay: f64 = (0..n).map(|i| (f64::from(i) + 0.5) * r * c).sum();
                vec![("elmore_delay", "ps", delay * 1e-3)]
            }
        }
    }
}

// Hammerstad–Jensen, Steer §3.5, Eqs. 9–14. Return the free-space
// characteristic impedance and the dielectric filling-factor exponent a*b.
fn strip_parameters(u: f64, er: f64) -> (f64, f64) {
    let a = 1.0
        + ((u.powi(4) + (u / 52.0).powi(2)) / (u.powi(4) + 0.432)).ln() / 49.0
        + (u / 18.1).powi(3).ln_1p() / 18.7;
    let b = 0.564 * ((er - 0.9) / (er + 3.0)).powf(0.053);
    let f = 6.0 + (2.0 * PI - 6.0) * (-(30.666 / u).powf(0.7528)).exp();
    let z_air = 60.0 * (f / u + 1.0_f64.hypot(2.0 / u)).ln();
    (z_air, a * b)
}

fn effective_permittivity(er: f64, filling_factor: f64) -> f64 {
    ((er + 1.0) + (er - 1.0) * filling_factor) / 2.0
}

// Steer §5.6, Eqs. 2–26, specialized to u = w/h = 1 (ln u = 0).
// g = gap/h. For each mode C′ = ε_eff/(c Z_air,mode), converted to pF/m.
fn coupled_modes(g: f64, er: f64) -> (f64, f64) {
    let (z_air, ab) = strip_parameters(1.0, er);
    let mu = g * (-g).exp() + (20.0 + g * g) / (10.0 + g * g);
    let even_filling = (1.0 + 10.0 / mu).powf(-ab);
    let r = 1.0 + 0.15 * (1.0 - (1.0 - (er - 1.0).powi(2) / 8.2).exp() / (1.0 + g.powi(-6)));
    let f_o1 = 1.0
        - (-0.179 * g.powf(0.15)
            - 0.328 * g.powf(r) / (std::f64::consts::E + (g / 7.0).powf(2.8)).ln())
        .exp();
    let odd_filling = f_o1 * 11.0_f64.powf(-ab);

    let psi = 1.0 + g / 1.45 + g.powf(2.09) / 3.95;
    let phi_even = 0.8645 / psi;
    let theta = 1.729 + 1.175 * (0.627 / (g + 0.327 * g.powf(2.17))).ln_1p();
    let phi_odd = phi_even - theta / psi;
    let modal_c = |filling, phi| {
        1e12 * effective_permittivity(er, filling) * (1.0 / z_air - phi / 376.73) / C_M_PER_S
    };
    (
        modal_c(even_filling, phi_even),
        modal_c(odd_filling, phi_odd),
    )
}
