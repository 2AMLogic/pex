//! Planar process stackups: the dielectric, conductor and via layers a layout
//! is drawn against.
//!
//! A stackup document is a table with three arrays, `dielectrics`, `conductors`
//! and `vias`, written in TOML or JSON. All three keys must be present, though
//! any of them may be empty. Both forms load into the same [`Stackup`], and
//! [`Stackup::from_toml`] and [`Stackup::from_json`] refuse a document that
//! breaks any of these rules:
//!
//! * every number is finite;
//! * `thickness_um`, `epsilon_r`, `sheet_resistance_ohm_per_sq`,
//!   `resistance_per_cut_ohm` and `cut_width_um` are positive;
//! * a dielectric's `conductivity_s_per_m` is zero or positive, and its
//!   `resistivity_ohm_cm` is positive;
//! * a dielectric gives at most one of those two keys;
//! * a dielectric's `loss_tangent` and `epsilon_r_loss` are zero or
//!   positive, and it gives at most one of them;
//! * conductor names are unique, and so is every `(gds_layer, gds_datatype)`
//!   pair;
//! * a via names two existing, distinct conductors in `lower` and `upper`.
//!
//! `etch_bias_um` is signed and has no range rule: it is kept exactly as
//! written, so a negative bias survives loading. It is how far the etch
//! moves each edge of a shape drawn on the layer, in micrometres, positive
//! outwards: a line drawn `W` wide is `W + 2 · etch_bias_um` wide as
//! etched, and a slot drawn `S` wide is `S − 2 · etch_bias_um` wide. That
//! is the per-edge biasing [`pex::bias`](crate::bias) states with its
//! sources, and which [`capacitance::mesh`](crate::capacitance::mesh) and
//! [`resistance::extract_biased`](crate::resistance::extract_biased)
//! apply; loading only keeps the number. `tc1`, `tc2` and
//! `reference_temperature_c` are signed and optional as well, and are kept
//! as written for [`Stackup::at_temperature`] to apply: see
//! [Temperature](#temperature). Keys beyond the ones listed on each layer
//! are ignored.
//!
//! # Conductive slabs
//!
//! A substrate is a dielectric slab that also conducts. Each entry of
//! `dielectrics` takes an optional bulk conductivity `conductivity_s_per_m`
//! in siemens per metre. A slab without the key is lossless, exactly as one
//! that writes zero, so a document from before the key existed loads to the
//! stackup it always did.
//!
//! Wafer resistivity is usually quoted in ohm centimetres, so a slab may give
//! `resistivity_ohm_cm` in its place. One ohm centimetre is 0.01 Ω·m, and the
//! loaded value is `conductivity_s_per_m = 100 / resistivity_ohm_cm`: silicon
//! of 10 Ω·cm conducts 10 S/m, and silicon of 0.01 Ω·cm conducts 10⁴ S/m. A
//! lossless slab has no finite resistivity; it leaves both keys out.
//!
//! A slab that writes both keys is refused as a
//! [`StackupError::ConflictingConductivity`] whatever the two values are.
//! Two decimals rounded apart seldom satisfy `σ ρ = 100` exactly, and no
//! tolerance on that product is right for every document, so one slab has one
//! source for its conductivity. A resistivity small enough for `100 / ρ` to
//! overflow is refused as a non-finite `conductivity_s_per_m`.
//!
//! ```
//! use pex::stackup::Stackup;
//!
//! let stackup = Stackup::from_toml(r#"
//! conductors = []
//! vias = []
//!
//! [[dielectrics]]
//! z_bottom_um = 0.0
//! thickness_um = 300.0
//! epsilon_r = 11.9
//! resistivity_ohm_cm = 10.0
//!
//! [[dielectrics]]
//! z_bottom_um = 300.0
//! thickness_um = 1.0
//! epsilon_r = 3.9
//! "#).unwrap();
//! assert_eq!(stackup.dielectrics[0].conductivity_s_per_m, 10.0);
//! assert_eq!(stackup.dielectrics[1].conductivity_s_per_m, 0.0);
//! ```
//!
//! # Dielectric loss
//!
//! Polarization loss is separate from conduction, and a slab may have both.
//! It is written as the loss tangent `loss_tangent`, `tan δ`, or as
//! `epsilon_r_loss`, the loss part `ε'' = ε_r tan δ` of the relative
//! permittivity `ε_r − jε''`: both are non-negative and finite, a slab
//! without either is lossless, and one that writes both is a
//! [`StackupError::ConflictingDielectricLoss`]. Either loads into
//! [`DielectricLayer::loss_tangent`], so a [corner] that changes
//! `epsilon_r` keeps `tan δ` and scales `ε''` with it, whichever key the
//! document wrote. The loss is taken as constant over frequency and reaches
//! [`solve_admittance`](crate::capacitance::solve_admittance) at a positive
//! frequency alone.
//!
//! All lengths are in micrometres. `z_bottom_um` is the height of a layer's
//! bottom face above the stackup origin and may be negative; its top face is at
//! `z_bottom_um + thickness_um`.
//!
//! # Temperature
//!
//! A sheet resistance and a resistance per cut hold at one temperature, the
//! reference temperature of the stackup, `reference_temperature_c` in degrees
//! Celsius, and change with it. A conductor or a via layer may carry a linear
//! temperature coefficient `tc1`, per kelvin, and a quadratic one `tc2`, per
//! kelvin squared; each is optional, and a layer that writes neither keeps
//! its resistance at every temperature. A coefficient and a reference
//! temperature are any finite number, negative or zero; loading refuses a
//! number that is not ([`StackupError::NonFinite`],
//! [`StackupError::NonFiniteReferenceTemperature`]) and scales nothing: a
//! document loads to the stackup it always did, and the coefficients are
//! kept as written.
//!
//! [`Stackup::at_temperature`] scales the sheet resistance of every
//! conductor and the resistance per cut of every via layer that carries a
//! coefficient to a temperature `T`, in degrees Celsius, and hands back the
//! stackup at `T`:
//!
//! ```text
//! R(T) = R_ref · (1 + tc1 · (T − T_ref) + tc2 · (T − T_ref)²)
//! ```
//!
//! Nothing else changes, so the capacitance, which reads heights,
//! thicknesses and etch biases, is the same at every temperature. A layer
//! that carries a coefficient needs the reference temperature to apply it
//! from: a stackup without one is refused, never given an assumed value, and
//! so is a factor that is not finite and positive, naming the layer. The
//! layers that carry no coefficient are left as written, and
//! [`pex::pipeline`](crate::pipeline#temperature) warns of each.
//!
//! ```
//! use pex::stackup::Stackup;
//!
//! let stackup = Stackup::from_toml(r#"
//! reference_temperature_c = 25.0
//! dielectrics = []
//!
//! [[conductors]]
//! name = "M1"
//! gds_layer = 68
//! gds_datatype = 20
//! z_bottom_um = 0.5
//! thickness_um = 0.3
//! sheet_resistance_ohm_per_sq = 0.1
//! etch_bias_um = 0.0
//! tc1 = 0.0033
//! tc2 = 0.000001
//!
//! [[conductors]]
//! name = "M2"
//! gds_layer = 69
//! gds_datatype = 20
//! z_bottom_um = 1.1
//! thickness_um = 0.4
//! sheet_resistance_ohm_per_sq = 0.05
//! etch_bias_um = 0.0
//!
//! [[vias]]
//! lower = "M1"
//! upper = "M2"
//! resistance_per_cut_ohm = 5.0
//! cut_width_um = 0.2
//! tc1 = 0.0005
//! "#).unwrap();
//! let hot = stackup.at_temperature(125.0).unwrap();
//! // M1 at 125 °C: 0.1 · (1 + 0.0033 · 100 + 0.000001 · 100²) = 0.134.
//! assert!((hot.conductors[0].sheet_resistance_ohm_per_sq - 0.134).abs() < 1e-15);
//! // The via: 5 · (1 + 0.0005 · 100) = 5.25. M2 carries no coefficient.
//! assert_eq!(hot.vias[0].resistance_per_cut_ohm, 5.25);
//! assert_eq!(hot.conductors[1].sheet_resistance_ohm_per_sq, 0.05);
//! // The stackup given is not touched.
//! assert_eq!(stackup.conductors[0].sheet_resistance_ohm_per_sq, 0.1);
//! ```
//!
//! # Process corners
//!
//! One stackup holds one value of each quantity. A corner file names the
//! values that change at each process corner, and
//! [`Corner::apply`](corner::Corner::apply) hands back the stackup at one:
//! the [`corner`] module states the file and its rules.
//!
//! # The shared structure file
//!
//! A dielectric stack written once for several tools, none of which owns it,
//! is a structure file: JSON, of format version 1.
//! [`Stackup::from_structure_file`] reads the dielectrics of a stack from one
//! and its `conductors` and `vias` from a process table, which is a stackup
//! document of this module whose `dielectrics` is empty, loaded by either
//! loader. The reader is stricter than the loaders, as the file asks: it
//! refuses a key it has never seen and a version other than `1`. The
//! [`structure`] module states its rules.
//!
//! # Example
//!
//! ```
//! use pex::stackup::Stackup;
//!
//! let toml = r#"
//! [[dielectrics]]
//! z_bottom_um = 0.0
//! thickness_um = 0.5
//! epsilon_r = 4.0
//!
//! [[conductors]]
//! name = "M1"
//! gds_layer = 68
//! gds_datatype = 20
//! z_bottom_um = 0.5
//! thickness_um = 0.3
//! sheet_resistance_ohm_per_sq = 0.1
//! etch_bias_um = -0.01
//!
//! [[conductors]]
//! name = "M2"
//! gds_layer = 69
//! gds_datatype = 20
//! z_bottom_um = 1.1
//! thickness_um = 0.4
//! sheet_resistance_ohm_per_sq = 0.05
//! etch_bias_um = 0.0
//!
//! [[vias]]
//! lower = "M1"
//! upper = "M2"
//! resistance_per_cut_ohm = 5.0
//! cut_width_um = 0.2
//! "#;
//!
//! let json = r#"{
//!   "dielectrics": [
//!     { "z_bottom_um": 0.0, "thickness_um": 0.5, "epsilon_r": 4.0 }
//!   ],
//!   "conductors": [
//!     { "name": "M1", "gds_layer": 68, "gds_datatype": 20, "z_bottom_um": 0.5,
//!       "thickness_um": 0.3, "sheet_resistance_ohm_per_sq": 0.1,
//!       "etch_bias_um": -0.01 },
//!     { "name": "M2", "gds_layer": 69, "gds_datatype": 20, "z_bottom_um": 1.1,
//!       "thickness_um": 0.4, "sheet_resistance_ohm_per_sq": 0.05,
//!       "etch_bias_um": 0.0 }
//!   ],
//!   "vias": [
//!     { "lower": "M1", "upper": "M2", "resistance_per_cut_ohm": 5.0,
//!       "cut_width_um": 0.2 }
//!   ]
//! }"#;
//!
//! let from_toml = Stackup::from_toml(toml).unwrap();
//! let from_json = Stackup::from_json(json).unwrap();
//! assert_eq!(from_toml, from_json);
//! assert_eq!(from_toml.conductors[1].z_bottom_um, 1.1);
//! ```

use std::collections::HashMap;
use std::fmt;

use serde::de::value::MapAccessDeserializer;
use serde::de::{self, MapAccess, Visitor};
use serde::Deserialize;

/// Process corners, from a file of their own.
pub mod corner;
/// The reader of the shared dielectric structure file.
pub mod structure;

pub use structure::{StructureError, StructureStackup};

/// Ohm centimetres in one ohm metre: a resistivity `ρ` in Ω·cm is the
/// conductivity `100 / ρ` in S/m.
const OHM_CM_PER_OHM_M: f64 = 100.0;

/// The serialization a stackup document was read from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StackupFormat {
    /// TOML.
    Toml,
    /// JSON.
    Json,
}

impl fmt::Display for StackupFormat {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            StackupFormat::Toml => "TOML",
            StackupFormat::Json => "JSON",
        })
    }
}

/// The array of a stackup document that a layer comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LayerKind {
    /// `dielectrics`.
    Dielectric,
    /// `conductors`.
    Conductor,
    /// `vias`.
    Via,
}

impl fmt::Display for LayerKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            LayerKind::Dielectric => "dielectrics",
            LayerKind::Conductor => "conductors",
            LayerKind::Via => "vias",
        })
    }
}

impl LayerKind {
    /// One layer of the kind, as a message names it: `conductor layer`,
    /// `via layer` or `dielectric layer`.
    pub fn layer(self) -> &'static str {
        match self {
            LayerKind::Dielectric => "dielectric layer",
            LayerKind::Conductor => "conductor layer",
            LayerKind::Via => "via layer",
        }
    }
}

/// A dielectric slab: an insulator, or a substrate that also conducts.
#[derive(Debug, Clone, PartialEq)]
pub struct DielectricLayer {
    /// Height of the bottom face above the stackup origin, in micrometres.
    pub z_bottom_um: f64,
    /// Slab thickness in micrometres. Positive on a loaded stackup.
    pub thickness_um: f64,
    /// Relative permittivity. Positive on a loaded stackup.
    pub epsilon_r: f64,
    /// Bulk conductivity in siemens per metre: zero for an insulator, and
    /// never negative on a loaded stackup. A document writes it as
    /// `conductivity_s_per_m`, or as `resistivity_ohm_cm`, which loads as
    /// `100 / resistivity_ohm_cm`.
    pub conductivity_s_per_m: f64,
    /// Dielectric loss tangent `tan δ`: the permittivity is
    /// `epsilon_r · (1 − j tan δ)`, beside any conduction. Zero for a
    /// lossless slab, and never negative on a loaded stackup. A document
    /// writes it as `loss_tangent`, or as `epsilon_r_loss`, the imaginary
    /// part `ε'' = epsilon_r · tan δ`, which loads as
    /// `epsilon_r_loss / epsilon_r`.
    pub loss_tangent: f64,
}

/// A drawn conductor layer.
#[derive(Debug, Clone, PartialEq)]
pub struct ConductorLayer {
    /// Name that vias refer to. Unique within a stackup.
    pub name: String,
    /// GDS layer number of the drawn polygons.
    pub gds_layer: u32,
    /// GDS datatype of the drawn polygons.
    pub gds_datatype: u32,
    /// Height of the bottom face above the stackup origin, in micrometres.
    pub z_bottom_um: f64,
    /// Layer thickness in micrometres. Positive on a loaded stackup.
    pub thickness_um: f64,
    /// Sheet resistance in ohms per square. Positive on a loaded stackup.
    pub sheet_resistance_ohm_per_sq: f64,
    /// Etch bias in micrometres: how far the etch moves each edge of a
    /// shape drawn on the layer, positive outwards. Kept exactly as
    /// written; [`pex::bias`](crate::bias) applies it.
    pub etch_bias_um: f64,
    /// Linear temperature coefficient of the sheet resistance, in per
    /// kelvin, as written: `None` when the layer writes no `tc1`. Applied
    /// by [`Stackup::at_temperature`].
    pub tc1_per_k: Option<f64>,
    /// Quadratic temperature coefficient of the sheet resistance, in per
    /// kelvin squared, as written: `None` when the layer writes no `tc2`.
    /// Applied by [`Stackup::at_temperature`].
    pub tc2_per_k2: Option<f64>,
}

/// A cut layer that connects two conductor layers.
#[derive(Debug, Clone, PartialEq)]
pub struct ViaLayer {
    /// Name of the conductor below the cuts.
    pub lower: String,
    /// Name of the conductor above the cuts.
    pub upper: String,
    /// Resistance of one cut in ohms. Positive on a loaded stackup.
    pub resistance_per_cut_ohm: f64,
    /// Width of one cut in micrometres. Positive on a loaded stackup.
    pub cut_width_um: f64,
    /// Linear temperature coefficient of the resistance per cut, in per
    /// kelvin, as written: `None` when the layer writes no `tc1`. Applied
    /// by [`Stackup::at_temperature`].
    pub tc1_per_k: Option<f64>,
    /// Quadratic temperature coefficient of the resistance per cut, in per
    /// kelvin squared, as written: `None` when the layer writes no `tc2`.
    /// Applied by [`Stackup::at_temperature`].
    pub tc2_per_k2: Option<f64>,
}

impl ViaLayer {
    /// The via layer as a message names it, `lower-upper`: a via has no
    /// name of its own.
    pub fn name(&self) -> String {
        format!("{}-{}", self.lower, self.upper)
    }
}

/// A planar process stackup, in document order.
///
/// The fields are public, so a value can also be built directly; only
/// [`Stackup::from_toml`], [`Stackup::from_json`] and
/// [`Stackup::from_structure_file`] check the rules.
#[derive(Debug, Clone, PartialEq)]
pub struct Stackup {
    /// Insulating slabs.
    pub dielectrics: Vec<DielectricLayer>,
    /// Drawn conductor layers.
    pub conductors: Vec<ConductorLayer>,
    /// Cut layers between conductor layers.
    pub vias: Vec<ViaLayer>,
    /// The temperature in degrees Celsius the resistances are quoted at
    /// and the temperature coefficients apply from: `None` when the
    /// document gives no `reference_temperature_c`.
    pub reference_temperature_c: Option<f64>,
}

impl Stackup {
    /// Loads a stackup from a TOML document.
    ///
    /// # Errors
    ///
    /// Returns a [`StackupError`] if the text is not a well-formed stackup in
    /// TOML, or if it breaks a validation rule.
    pub fn from_toml(text: &str) -> Result<Self, StackupError> {
        let Table(raw): Table<RawStackup> = toml::from_str(text)
            .map_err(|error| StackupError::parse(StackupFormat::Toml, &error))?;
        raw.validate()
    }

    /// Loads a stackup from a JSON document.
    ///
    /// # Errors
    ///
    /// Returns a [`StackupError`] if the text is not a well-formed stackup in
    /// JSON, or if it breaks a validation rule.
    pub fn from_json(text: &str) -> Result<Self, StackupError> {
        let Table(raw): Table<RawStackup> = serde_json::from_str(text)
            .map_err(|error| StackupError::parse(StackupFormat::Json, &error))?;
        raw.validate()
    }

    /// The stackup at `temperature_c` degrees Celsius: a copy whose sheet
    /// resistances and resistances per cut are those of [the temperature
    /// coefficients](#temperature) at `temperature_c`, scaled from
    /// [`reference_temperature_c`](Self::reference_temperature_c), and
    /// nothing else changed. A layer that carries no coefficient keeps its
    /// resistance; so does the whole stackup at its reference temperature.
    ///
    /// # Errors
    ///
    /// A [`TemperatureError`] when `temperature_c` is not finite, when a
    /// layer carries a coefficient and the stackup has no reference
    /// temperature, or when the factor of a layer is not finite and
    /// positive; the last two name the layer.
    pub fn at_temperature(&self, temperature_c: f64) -> Result<Self, TemperatureError> {
        if !temperature_c.is_finite() {
            return Err(TemperatureError::NonFinite(temperature_c));
        }
        let Some(reference_c) = self.reference_temperature_c else {
            // Nothing to apply a coefficient from: well, so long as no
            // layer carries one. No assumed value stands in.
            if let Some((kind, layer)) = self.temperature_layers(true).next() {
                return Err(TemperatureError::NoReferenceTemperature { kind, layer });
            }
            return Ok(self.clone());
        };
        let mut scaled = self.clone();
        let dt = temperature_c - reference_c;
        for layer in &mut scaled.conductors {
            layer.sheet_resistance_ohm_per_sq = scaled_resistance(
                layer.sheet_resistance_ohm_per_sq,
                layer.tc1_per_k,
                layer.tc2_per_k2,
                dt,
            )
            .map_err(|factor| TemperatureError::Factor {
                kind: LayerKind::Conductor,
                layer: layer.name.clone(),
                temperature_c,
                factor,
            })?;
        }
        for via in &mut scaled.vias {
            via.resistance_per_cut_ohm = scaled_resistance(
                via.resistance_per_cut_ohm,
                via.tc1_per_k,
                via.tc2_per_k2,
                dt,
            )
            .map_err(|factor| TemperatureError::Factor {
                kind: LayerKind::Via,
                layer: via.name(),
                temperature_c,
                factor,
            })?;
        }
        Ok(scaled)
    }

    /// The conductor and via layers that carry a temperature coefficient,
    /// or those that carry none, in stackup order, each with the name a
    /// message gives it: a conductor by its name, a via layer as
    /// [`ViaLayer::name`].
    fn temperature_layers(
        &self,
        with_coefficient: bool,
    ) -> impl Iterator<Item = (LayerKind, String)> + '_ {
        self.conductors
            .iter()
            .filter(move |layer| {
                has_coefficient(layer.tc1_per_k, layer.tc2_per_k2) == with_coefficient
            })
            .map(|layer| (LayerKind::Conductor, layer.name.clone()))
            .chain(
                self.vias
                    .iter()
                    .filter(move |via| {
                        has_coefficient(via.tc1_per_k, via.tc2_per_k2) == with_coefficient
                    })
                    .map(|via| (LayerKind::Via, via.name())),
            )
    }

    /// The conductor and via layers that carry no temperature coefficient,
    /// in stackup order, each with the name a message gives it: a
    /// conductor by its name, a via layer as [`ViaLayer::name`]. Their
    /// resistance is as written at every temperature.
    pub fn layers_without_coefficients(&self) -> impl Iterator<Item = (LayerKind, String)> + '_ {
        self.temperature_layers(false)
    }
}

/// Why a stackup cannot be brought to a temperature.
#[derive(Debug, Clone, PartialEq)]
pub enum TemperatureError {
    /// The temperature is NaN or infinite.
    NonFinite(f64),
    /// The layer carries a temperature coefficient and the stackup gives
    /// no reference temperature to apply it from.
    NoReferenceTemperature {
        /// The kind of the layer.
        kind: LayerKind,
        /// The layer's name.
        layer: String,
    },
    /// The factor of the resistance of the layer at `temperature_c` is
    /// `factor`, which is not finite and positive.
    Factor {
        /// The kind of the layer.
        kind: LayerKind,
        /// The layer's name.
        layer: String,
        /// The temperature asked for, in degrees Celsius.
        temperature_c: f64,
        /// The factor `1 + tc1 · (T − T_ref) + tc2 · (T − T_ref)²`.
        factor: f64,
    },
}

impl fmt::Display for TemperatureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            TemperatureError::NonFinite(value) => {
                write!(f, "the temperature must be finite, got {value}")
            }
            TemperatureError::NoReferenceTemperature { kind, layer } => write!(
                f,
                "{} `{layer}` carries a temperature coefficient and the stackup gives no \
                 `reference_temperature_c` to apply it from",
                kind.layer()
            ),
            TemperatureError::Factor {
                kind,
                layer,
                temperature_c,
                factor,
            } => write!(
                f,
                "{} `{layer}`: the factor of its resistance at {temperature_c} C is {factor}, \
                 which must be finite and > 0",
                kind.layer()
            ),
        }
    }
}

impl std::error::Error for TemperatureError {}

/// `r` at `dt` kelvin from its reference, by the coefficients `tc1` and
/// `tc2` of its layer; the error is the factor when it is not finite and
/// positive. A layer without a coefficient keeps `r`.
fn scaled_resistance(r: f64, tc1: Option<f64>, tc2: Option<f64>, dt: f64) -> Result<f64, f64> {
    if !has_coefficient(tc1, tc2) {
        return Ok(r);
    }
    let factor = 1.0 + tc1.unwrap_or(0.0) * dt + tc2.unwrap_or(0.0) * dt * dt;
    if factor.is_finite() && factor > 0.0 {
        Ok(r * factor)
    } else {
        Err(factor)
    }
}

/// Whether a layer that writes `tc1` and `tc2` carries a temperature
/// coefficient.
fn has_coefficient(tc1: Option<f64>, tc2: Option<f64>) -> bool {
    tc1.is_some() || tc2.is_some()
}

/// Why a stackup document was refused.
#[derive(Debug, Clone, PartialEq)]
pub enum StackupError {
    /// The text is not a well-formed stackup in the given serialization.
    Parse {
        /// The serialization that was being read.
        format: StackupFormat,
        /// The parser's own diagnosis, with its position in the text.
        message: String,
    },
    /// A number is NaN or infinite.
    NonFinite {
        /// Array the layer comes from.
        kind: LayerKind,
        /// Position of the layer in that array.
        index: usize,
        /// The offending field.
        field: &'static str,
        /// The offending value.
        value: f64,
    },
    /// `reference_temperature_c` is NaN or infinite.
    NonFiniteReferenceTemperature(f64),
    /// A number that must be positive is zero or negative.
    NonPositive {
        /// Array the layer comes from.
        kind: LayerKind,
        /// Position of the layer in that array.
        index: usize,
        /// The offending field.
        field: &'static str,
        /// The offending value.
        value: f64,
    },
    /// A number that may be zero but not negative is negative.
    Negative {
        /// Array the layer comes from.
        kind: LayerKind,
        /// Position of the layer in that array.
        index: usize,
        /// The offending field.
        field: &'static str,
        /// The offending value.
        value: f64,
    },
    /// A dielectric writes both `conductivity_s_per_m` and
    /// `resistivity_ohm_cm`.
    ConflictingConductivity {
        /// Position of the dielectric in `dielectrics`.
        index: usize,
        /// The `conductivity_s_per_m` as written.
        conductivity_s_per_m: f64,
        /// The `resistivity_ohm_cm` as written.
        resistivity_ohm_cm: f64,
    },
    /// A dielectric writes both `loss_tangent` and `epsilon_r_loss`.
    ConflictingDielectricLoss {
        /// Position of the dielectric in `dielectrics`.
        index: usize,
        /// The `loss_tangent` as written.
        loss_tangent: f64,
        /// The `epsilon_r_loss` as written.
        epsilon_r_loss: f64,
    },
    /// Two conductors have the same name.
    DuplicateConductorName {
        /// The repeated name.
        name: String,
        /// Position of the first conductor with that name.
        first: usize,
        /// Position of the second conductor with that name.
        second: usize,
    },
    /// Two conductors have the same GDS layer and datatype.
    DuplicateGdsLayer {
        /// The repeated GDS layer.
        gds_layer: u32,
        /// The repeated GDS datatype.
        gds_datatype: u32,
        /// Name of the first conductor with that pair.
        first: String,
        /// Name of the second conductor with that pair.
        second: String,
    },
    /// A via's `lower` or `upper` does not name a conductor.
    UnknownConductor {
        /// Position of the via in `vias`.
        index: usize,
        /// The offending field, `lower` or `upper`.
        field: &'static str,
        /// The name no conductor has.
        name: String,
    },
    /// A via's `lower` and `upper` name the same conductor.
    SelfConnectedVia {
        /// Position of the via in `vias`.
        index: usize,
        /// The conductor named twice.
        name: String,
    },
}

impl StackupError {
    fn parse(format: StackupFormat, error: &dyn fmt::Display) -> Self {
        StackupError::Parse {
            format,
            message: error.to_string(),
        }
    }
}

impl fmt::Display for StackupError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            StackupError::Parse { format, message } => {
                write!(f, "invalid {format} stackup: {message}")
            }
            StackupError::NonFinite {
                kind,
                index,
                field,
                value,
            } => write!(f, "{kind}[{index}]: `{field}` must be finite, got {value}"),
            StackupError::NonFiniteReferenceTemperature(value) => {
                write!(f, "`reference_temperature_c` must be finite, got {value}")
            }
            StackupError::NonPositive {
                kind,
                index,
                field,
                value,
            } => write!(f, "{kind}[{index}]: `{field}` must be > 0, got {value}"),
            StackupError::Negative {
                kind,
                index,
                field,
                value,
            } => write!(f, "{kind}[{index}]: `{field}` must be >= 0, got {value}"),
            StackupError::ConflictingConductivity {
                index,
                conductivity_s_per_m,
                resistivity_ohm_cm,
            } => write!(
                f,
                "dielectrics[{index}]: `conductivity_s_per_m` ({conductivity_s_per_m}) and \
                 `resistivity_ohm_cm` ({resistivity_ohm_cm}) are both given; write one"
            ),
            StackupError::ConflictingDielectricLoss {
                index,
                loss_tangent,
                epsilon_r_loss,
            } => write!(
                f,
                "dielectrics[{index}]: `loss_tangent` ({loss_tangent}) and `epsilon_r_loss` \
                 ({epsilon_r_loss}) are both given; write one"
            ),
            StackupError::DuplicateConductorName {
                name,
                first,
                second,
            } => write!(
                f,
                "conductors[{first}] and conductors[{second}] share the name `{name}`"
            ),
            StackupError::DuplicateGdsLayer {
                gds_layer,
                gds_datatype,
                first,
                second,
            } => write!(
                f,
                "conductors `{first}` and `{second}` share GDS layer/datatype \
                 {gds_layer}/{gds_datatype}"
            ),
            StackupError::UnknownConductor { index, field, name } => write!(
                f,
                "vias[{index}]: `{field}` names unknown conductor `{name}`"
            ),
            StackupError::SelfConnectedVia { index, name } => write!(
                f,
                "vias[{index}]: `lower` and `upper` both name conductor `{name}`"
            ),
        }
    }
}

impl std::error::Error for StackupError {}

/// The document shape before validation.
#[derive(Deserialize)]
struct RawStackup {
    dielectrics: Vec<Table<RawDielectric>>,
    conductors: Vec<Table<RawConductor>>,
    vias: Vec<Table<RawVia>>,
    #[serde(default)]
    reference_temperature_c: Option<f64>,
}

/// A value that must be written as an object or table, never as a sequence.
///
/// Derived struct deserializers also accept a sequence and fill the fields by
/// position, which would let `[0, 1, 4]` swap two physical quantities and
/// `[[], [], []]` skip every required key.
struct Table<T>(T);

impl<'de, T: Deserialize<'de>> Deserialize<'de> for Table<T> {
    fn deserialize<D: de::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct TableVisitor<T>(std::marker::PhantomData<T>);

        impl<'de, T: Deserialize<'de>> Visitor<'de> for TableVisitor<T> {
            type Value = Table<T>;

            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("an object or table with named keys")
            }

            fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Table<T>, A::Error> {
                T::deserialize(MapAccessDeserializer::new(map)).map(Table)
            }
        }

        deserializer.deserialize_map(TableVisitor(std::marker::PhantomData))
    }
}

#[derive(Deserialize)]
struct RawDielectric {
    z_bottom_um: f64,
    thickness_um: f64,
    epsilon_r: f64,
    #[serde(default)]
    conductivity_s_per_m: Option<f64>,
    #[serde(default)]
    resistivity_ohm_cm: Option<f64>,
    #[serde(default)]
    loss_tangent: Option<f64>,
    #[serde(default)]
    epsilon_r_loss: Option<f64>,
}

#[derive(Deserialize)]
struct RawConductor {
    name: String,
    gds_layer: u32,
    gds_datatype: u32,
    z_bottom_um: f64,
    thickness_um: f64,
    sheet_resistance_ohm_per_sq: f64,
    etch_bias_um: f64,
    #[serde(default)]
    tc1: Option<f64>,
    #[serde(default)]
    tc2: Option<f64>,
}

#[derive(Deserialize)]
struct RawVia {
    lower: String,
    upper: String,
    resistance_per_cut_ohm: f64,
    cut_width_um: f64,
    #[serde(default)]
    tc1: Option<f64>,
    #[serde(default)]
    tc2: Option<f64>,
}

impl RawStackup {
    /// Checks every rule and hands back the public form.
    fn validate(self) -> Result<Stackup, StackupError> {
        let RawStackup {
            dielectrics,
            conductors,
            vias,
            reference_temperature_c: raw,
        } = self;

        let dielectrics = check_all(dielectrics, |index, Table(raw)| {
            checked_dielectric(index, raw)
        })?;
        let conductors = check_all(conductors, |index, Table(raw)| {
            checked_conductor(index, raw)
        })?;
        let first_by_name = index_conductors(&conductors)?;
        let vias = check_all(vias, |index, Table(raw)| {
            checked_via(&first_by_name, index, raw)
        })?;
        let reference_temperature_c = match raw {
            None => None,
            Some(value) if value.is_finite() => Some(value),
            Some(value) => {
                return Err(StackupError::NonFiniteReferenceTemperature(value));
            }
        };

        Ok(Stackup {
            dielectrics,
            conductors,
            vias,
            reference_temperature_c,
        })
    }
}

/// Runs `check` on every entry, handing it the entry's position.
fn check_all<T, U>(
    entries: Vec<T>,
    check: impl Fn(usize, T) -> Result<U, StackupError>,
) -> Result<Vec<U>, StackupError> {
    entries
        .into_iter()
        .enumerate()
        .map(|(index, entry)| check(index, entry))
        .collect()
}

fn checked_dielectric(index: usize, raw: RawDielectric) -> Result<DielectricLayer, StackupError> {
    let kind = LayerKind::Dielectric;
    let z_bottom_um = finite(kind, index, "z_bottom_um", raw.z_bottom_um)?;
    let thickness_um = positive(kind, index, "thickness_um", raw.thickness_um)?;
    let epsilon_r = positive(kind, index, "epsilon_r", raw.epsilon_r)?;
    let conductivity_s_per_m = match (raw.conductivity_s_per_m, raw.resistivity_ohm_cm) {
        (None, None) => 0.0,
        (Some(conductivity), None) => {
            non_negative(kind, index, "conductivity_s_per_m", conductivity)?
        }
        (None, Some(resistivity)) => {
            let resistivity = positive(kind, index, "resistivity_ohm_cm", resistivity)?;
            finite(
                kind,
                index,
                "conductivity_s_per_m",
                OHM_CM_PER_OHM_M / resistivity,
            )?
        }
        (Some(conductivity_s_per_m), Some(resistivity_ohm_cm)) => {
            return Err(StackupError::ConflictingConductivity {
                index,
                conductivity_s_per_m,
                resistivity_ohm_cm,
            })
        }
    };
    let loss_tangent = match (raw.loss_tangent, raw.epsilon_r_loss) {
        (None, None) => 0.0,
        (Some(tangent), None) => non_negative(kind, index, "loss_tangent", tangent)?,
        (None, Some(loss)) => {
            let loss = non_negative(kind, index, "epsilon_r_loss", loss)?;
            finite(kind, index, "loss_tangent", loss / epsilon_r)?
        }
        (Some(loss_tangent), Some(epsilon_r_loss)) => {
            return Err(StackupError::ConflictingDielectricLoss {
                index,
                loss_tangent,
                epsilon_r_loss,
            })
        }
    };
    Ok(DielectricLayer {
        z_bottom_um,
        thickness_um,
        epsilon_r,
        conductivity_s_per_m,
        // A written `-0.0` loads as the zero of a slab without the key.
        loss_tangent: loss_tangent + 0.0,
    })
}

fn checked_conductor(index: usize, raw: RawConductor) -> Result<ConductorLayer, StackupError> {
    let kind = LayerKind::Conductor;
    Ok(ConductorLayer {
        z_bottom_um: finite(kind, index, "z_bottom_um", raw.z_bottom_um)?,
        thickness_um: positive(kind, index, "thickness_um", raw.thickness_um)?,
        sheet_resistance_ohm_per_sq: positive(
            kind,
            index,
            "sheet_resistance_ohm_per_sq",
            raw.sheet_resistance_ohm_per_sq,
        )?,
        etch_bias_um: finite(kind, index, "etch_bias_um", raw.etch_bias_um)?,
        tc1_per_k: optional_finite(kind, index, "tc1", raw.tc1)?,
        tc2_per_k2: optional_finite(kind, index, "tc2", raw.tc2)?,
        name: raw.name,
        gds_layer: raw.gds_layer,
        gds_datatype: raw.gds_datatype,
    })
}

fn checked_via(
    first_by_name: &HashMap<&str, usize>,
    index: usize,
    raw: RawVia,
) -> Result<ViaLayer, StackupError> {
    let kind = LayerKind::Via;
    let resistance_per_cut_ohm = positive(
        kind,
        index,
        "resistance_per_cut_ohm",
        raw.resistance_per_cut_ohm,
    )?;
    let cut_width_um = positive(kind, index, "cut_width_um", raw.cut_width_um)?;
    let lower = known_conductor(first_by_name, index, "lower", raw.lower)?;
    let upper = known_conductor(first_by_name, index, "upper", raw.upper)?;
    if lower == upper {
        return Err(StackupError::SelfConnectedVia { index, name: lower });
    }
    Ok(ViaLayer {
        tc1_per_k: optional_finite(kind, index, "tc1", raw.tc1)?,
        tc2_per_k2: optional_finite(kind, index, "tc2", raw.tc2)?,
        lower,
        upper,
        resistance_per_cut_ohm,
        cut_width_um,
    })
}

/// Checks that conductor names and GDS layer/datatype pairs are each unique,
/// and returns the position of the first conductor with each name.
fn index_conductors(conductors: &[ConductorLayer]) -> Result<HashMap<&str, usize>, StackupError> {
    let mut first_by_name = HashMap::with_capacity(conductors.len());
    let mut first_by_gds = HashMap::with_capacity(conductors.len());
    for (index, conductor) in conductors.iter().enumerate() {
        if let Some(first) = first_by_name.insert(conductor.name.as_str(), index) {
            return Err(StackupError::DuplicateConductorName {
                name: conductor.name.clone(),
                first,
                second: index,
            });
        }
        let gds = (conductor.gds_layer, conductor.gds_datatype);
        if let Some(first) = first_by_gds.insert(gds, index) {
            return Err(StackupError::DuplicateGdsLayer {
                gds_layer: conductor.gds_layer,
                gds_datatype: conductor.gds_datatype,
                first: conductors[first].name.clone(),
                second: conductor.name.clone(),
            });
        }
    }
    Ok(first_by_name)
}

/// Passes a via's conductor reference through, or names the conductor that
/// is missing.
fn known_conductor(
    first_by_name: &HashMap<&str, usize>,
    index: usize,
    field: &'static str,
    name: String,
) -> Result<String, StackupError> {
    if first_by_name.contains_key(name.as_str()) {
        Ok(name)
    } else {
        Err(StackupError::UnknownConductor { index, field, name })
    }
}

/// Passes a finite number through.
fn finite(
    kind: LayerKind,
    index: usize,
    field: &'static str,
    value: f64,
) -> Result<f64, StackupError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(StackupError::NonFinite {
            kind,
            index,
            field,
            value,
        })
    }
}

/// Passes an optional number through, which must be finite when written.
fn optional_finite(
    kind: LayerKind,
    index: usize,
    field: &'static str,
    value: Option<f64>,
) -> Result<Option<f64>, StackupError> {
    value
        .map(|value| finite(kind, index, field, value))
        .transpose()
}

/// Passes a finite number that is not negative through, a negative zero as
/// zero.
fn non_negative(
    kind: LayerKind,
    index: usize,
    field: &'static str,
    value: f64,
) -> Result<f64, StackupError> {
    let value = finite(kind, index, field, value)?;
    if value < 0.0 {
        return Err(StackupError::Negative {
            kind,
            index,
            field,
            value,
        });
    }
    Ok(value + 0.0)
}

/// Passes a finite, positive number through.
fn positive(
    kind: LayerKind,
    index: usize,
    field: &'static str,
    value: f64,
) -> Result<f64, StackupError> {
    match finite(kind, index, field, value) {
        Ok(value) if value > 0.0 => Ok(value),
        Ok(value) => Err(StackupError::NonPositive {
            kind,
            index,
            field,
            value,
        }),
        Err(error) => Err(error),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FORMATS: [StackupFormat; 2] = [StackupFormat::Toml, StackupFormat::Json];

    /// The module example's stackup. Where a field repeats, its values differ,
    /// so that `<field> = <value>` can pick out one entry.
    const TOML: &str = r#"
[[dielectrics]]
z_bottom_um = 0.0
thickness_um = 0.5
epsilon_r = 4.0

[[conductors]]
name = "M1"
gds_layer = 68
gds_datatype = 20
z_bottom_um = 0.5
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = -0.01

[[conductors]]
name = "M2"
gds_layer = 69
gds_datatype = 20
z_bottom_um = 1.1
thickness_um = 1
sheet_resistance_ohm_per_sq = 0.05
etch_bias_um = 0.0

[[vias]]
lower = "M1"
upper = "M2"
resistance_per_cut_ohm = 5.0
cut_width_um = 0.2
"#;

    const JSON: &str = r#"{
  "dielectrics": [
    { "z_bottom_um": 0.0, "thickness_um": 0.5, "epsilon_r": 4.0 }
  ],
  "conductors": [
    { "name": "M1", "gds_layer": 68, "gds_datatype": 20, "z_bottom_um": 0.5,
      "thickness_um": 0.3, "sheet_resistance_ohm_per_sq": 0.1,
      "etch_bias_um": -0.01 },
    { "name": "M2", "gds_layer": 69, "gds_datatype": 20, "z_bottom_um": 1.1,
      "thickness_um": 1, "sheet_resistance_ohm_per_sq": 0.05,
      "etch_bias_um": 0.0 }
  ],
  "vias": [
    { "lower": "M1", "upper": "M2", "resistance_per_cut_ohm": 5.0,
      "cut_width_um": 0.2 }
  ]
}"#;

    fn load(format: StackupFormat, text: &str) -> Result<Stackup, StackupError> {
        match format {
            StackupFormat::Toml => Stackup::from_toml(text),
            StackupFormat::Json => Stackup::from_json(text),
        }
    }

    fn base(format: StackupFormat) -> &'static str {
        match format {
            StackupFormat::Toml => TOML,
            StackupFormat::Json => JSON,
        }
    }

    /// `text` with `old` replaced by `new`; `old` must be there.
    fn edited(text: &str, old: &str, new: &str) -> String {
        assert!(text.contains(old), "{old:?} is not in the document");
        text.replace(old, new)
    }

    /// `text` with the number `old` of `field` changed to `new`, written the
    /// way `format` writes it.
    fn renumbered(text: &str, format: StackupFormat, field: &str, old: &str, new: &str) -> String {
        let (old, new) = match format {
            StackupFormat::Toml => (format!("{field} = {old}"), format!("{field} = {new}")),
            StackupFormat::Json => (format!("\"{field}\": {old}"), format!("\"{field}\": {new}")),
        };
        edited(text, &old, &new)
    }

    /// The base document of `format` with one number changed. `old` picks the
    /// entry where a field repeats.
    fn base_renumbered(format: StackupFormat, field: &str, old: &str, new: &str) -> String {
        renumbered(base(format), format, field, old, new)
    }

    fn ok(format: StackupFormat, text: &str) -> Stackup {
        load(format, text).unwrap_or_else(|error| panic!("expected a valid stackup, got {error}"))
    }

    fn refused(format: StackupFormat, text: &str) -> StackupError {
        load(format, text).expect_err("expected the stackup to be refused")
    }

    #[test]
    fn long_decimals_load_to_the_same_bits_in_both_formats() {
        let literal = "0.012345678901234567";
        let toml = base_renumbered(StackupFormat::Toml, "thickness_um", "0.5", literal);
        let json = base_renumbered(StackupFormat::Json, "thickness_um", "0.5", literal);
        let from_toml = ok(StackupFormat::Toml, &toml);
        let from_json = ok(StackupFormat::Json, &json);
        assert_eq!(
            from_toml.dielectrics[0].thickness_um.to_bits(),
            from_json.dielectrics[0].thickness_um.to_bits()
        );
        assert_eq!(from_toml, from_json);
    }

    #[test]
    fn positional_inputs_are_refused() {
        let json_documents = [
            "[[],[],[]]",
            "[]",
            r#"{"dielectrics":[[0,1,4]],"conductors":[],"vias":[]}"#,
            r#"{"dielectrics":[],"conductors":[["M1",68,20,0.5,0.3,0.1,0.0]],"vias":[]}"#,
            r#"{"dielectrics":[],"conductors":[],"vias":[["M1","M2",5.0,0.2]]}"#,
        ];
        for document in json_documents {
            let error = refused(StackupFormat::Json, document);
            assert!(
                matches!(
                    &error,
                    StackupError::Parse {
                        format: StackupFormat::Json,
                        ..
                    }
                ),
                "expected a parse error for {document:?}, got {error}"
            );
        }
        let toml_documents = [
            "dielectrics = [[0, 1, 4]]\nconductors = []\nvias = []\n",
            "dielectrics = []\nconductors = [[\"M1\", 68, 20, 0.5, 0.3, 0.1, 0.0]]\nvias = []\n",
            "dielectrics = []\nconductors = []\nvias = [[\"M1\", \"M2\", 5.0, 0.2]]\n",
        ];
        for document in toml_documents {
            let error = refused(StackupFormat::Toml, document);
            assert!(
                matches!(
                    &error,
                    StackupError::Parse {
                        format: StackupFormat::Toml,
                        ..
                    }
                ),
                "expected a parse error for {document:?}, got {error}"
            );
        }
    }

    #[test]
    fn toml_and_json_load_the_same_stackup() {
        let stackup = ok(StackupFormat::Toml, TOML);
        assert_eq!(stackup, ok(StackupFormat::Json, JSON));

        assert_eq!(
            stackup.dielectrics,
            [DielectricLayer {
                z_bottom_um: 0.0,
                thickness_um: 0.5,
                epsilon_r: 4.0,
                conductivity_s_per_m: 0.0,
                loss_tangent: 0.0,
            }]
        );
        assert_eq!(
            stackup.conductors,
            [
                ConductorLayer {
                    name: "M1".to_owned(),
                    gds_layer: 68,
                    gds_datatype: 20,
                    z_bottom_um: 0.5,
                    thickness_um: 0.3,
                    sheet_resistance_ohm_per_sq: 0.1,
                    etch_bias_um: -0.01,
                    tc1_per_k: None,
                    tc2_per_k2: None,
                },
                ConductorLayer {
                    name: "M2".to_owned(),
                    gds_layer: 69,
                    gds_datatype: 20,
                    z_bottom_um: 1.1,
                    thickness_um: 1.0,
                    sheet_resistance_ohm_per_sq: 0.05,
                    etch_bias_um: 0.0,
                    tc1_per_k: None,
                    tc2_per_k2: None,
                },
            ]
        );
        assert_eq!(
            stackup.vias,
            [ViaLayer {
                lower: "M1".to_owned(),
                upper: "M2".to_owned(),
                resistance_per_cut_ohm: 5.0,
                cut_width_um: 0.2,
                tc1_per_k: None,
                tc2_per_k2: None,
            }]
        );
    }

    /// The base document of `format` with `keys` added to its one dielectric,
    /// each a key and the number to write for it.
    fn with_dielectric_keys(format: StackupFormat, keys: &[(&str, &str)]) -> String {
        match format {
            StackupFormat::Toml => {
                let added: String = keys
                    .iter()
                    .map(|(key, value)| format!("{key} = {value}\n"))
                    .collect();
                edited(
                    TOML,
                    "epsilon_r = 4.0\n",
                    &format!("epsilon_r = 4.0\n{added}"),
                )
            }
            StackupFormat::Json => {
                let added: String = keys
                    .iter()
                    .map(|(key, value)| format!(", \"{key}\": {value}"))
                    .collect();
                edited(
                    JSON,
                    "\"epsilon_r\": 4.0 }",
                    &format!("\"epsilon_r\": 4.0{added} }}"),
                )
            }
        }
    }

    #[test]
    fn a_dielectric_without_a_conductivity_is_lossless() {
        for format in FORMATS {
            let implicit = ok(format, base(format));
            assert_eq!(implicit.dielectrics[0].conductivity_s_per_m.to_bits(), 0);
            for zero in ["0", "0.0", "-0.0"] {
                let text = with_dielectric_keys(format, &[("conductivity_s_per_m", zero)]);
                let explicit = ok(format, &text);
                assert_eq!(explicit, implicit, "{format}: {zero}");
                assert_eq!(explicit.dielectrics[0].conductivity_s_per_m.to_bits(), 0);
            }
        }
    }

    #[test]
    fn a_dielectric_loss_loads_as_its_loss_tangent() {
        for format in [StackupFormat::Toml, StackupFormat::Json] {
            for (field, text, tangent) in [
                ("loss_tangent", "0.02", 0.02),
                ("epsilon_r_loss", "0.5", 0.125),
                ("loss_tangent", "0.0", 0.0),
                ("loss_tangent", "-0.0", 0.0),
                ("epsilon_r_loss", "0.0", 0.0),
            ] {
                let document = with_dielectric_keys(format, &[(field, text)]);
                let layer = &load(format, &document).unwrap().dielectrics[0];
                assert_eq!(layer.loss_tangent.to_bits(), f64::to_bits(tangent));
                assert_eq!(layer.conductivity_s_per_m, 0.0);
            }
        }
    }

    #[test]
    fn a_negative_dielectric_loss_is_refused() {
        for format in [StackupFormat::Toml, StackupFormat::Json] {
            for field in ["loss_tangent", "epsilon_r_loss"] {
                let document = with_dielectric_keys(format, &[(field, "-0.01")]);
                assert_eq!(
                    load(format, &document),
                    Err(StackupError::Negative {
                        kind: LayerKind::Dielectric,
                        index: 0,
                        field,
                        value: -0.01,
                    })
                );
            }
        }
    }

    #[test]
    fn a_non_finite_dielectric_loss_is_refused() {
        for field in ["loss_tangent", "epsilon_r_loss"] {
            for text in ["inf", "-inf", "nan"] {
                let document = with_dielectric_keys(StackupFormat::Toml, &[(field, text)]);
                assert!(matches!(
                    load(StackupFormat::Toml, &document),
                    Err(StackupError::NonFinite { field: found, .. }) if found == field
                ));
            }
        }
    }

    #[test]
    fn a_dielectric_with_both_loss_keys_is_refused() {
        for format in [StackupFormat::Toml, StackupFormat::Json] {
            let document = with_dielectric_keys(
                format,
                &[("loss_tangent", "0.25"), ("epsilon_r_loss", "1.0")],
            );
            let error = load(format, &document).unwrap_err();
            assert_eq!(
                error,
                StackupError::ConflictingDielectricLoss {
                    index: 0,
                    loss_tangent: 0.25,
                    epsilon_r_loss: 1.0,
                }
            );
            assert_eq!(
                error.to_string(),
                "dielectrics[0]: `loss_tangent` (0.25) and `epsilon_r_loss` (1) are both given; \
                 write one"
            );
        }
    }

    #[test]
    fn conductivity_and_resistivity_load_to_siemens_per_metre() {
        for format in FORMATS {
            for (key, text, expected) in [
                ("conductivity_s_per_m", "10.0", 10.0),
                ("conductivity_s_per_m", "0.0125", 0.0125),
                ("resistivity_ohm_cm", "10.0", 10.0),
                ("resistivity_ohm_cm", "0.01", 100.0 / 0.01),
                ("resistivity_ohm_cm", "2000", 0.05),
            ] {
                let stackup = ok(format, &with_dielectric_keys(format, &[(key, text)]));
                let layer = &stackup.dielectrics[0];
                assert_eq!(
                    layer.conductivity_s_per_m.to_bits(),
                    f64::to_bits(expected),
                    "{format}: {key} = {text}"
                );
                assert_eq!(
                    (layer.z_bottom_um, layer.thickness_um, layer.epsilon_r),
                    (0.0, 0.5, 4.0)
                );
            }
        }
        // 10 Ω·cm is 0.1 Ω·m, so 10 S/m; 0.01 Ω·cm is 10⁴ S/m.
        assert_eq!(100.0 / 10.0, 10.0);
        assert!((100.0_f64 / 0.01 - 1e4).abs() <= 1e4 * f64::EPSILON);
    }

    #[test]
    fn out_of_range_conductivities_and_resistivities_are_refused() {
        let kind = LayerKind::Dielectric;
        for format in FORMATS {
            let refuse = |key: &str, text: &str| {
                refused(format, &with_dielectric_keys(format, &[(key, text)]))
            };
            for (text, value) in [("-1", -1.0), ("-1e-300", -1e-300)] {
                assert_eq!(
                    refuse("conductivity_s_per_m", text),
                    StackupError::Negative {
                        kind,
                        index: 0,
                        field: "conductivity_s_per_m",
                        value,
                    },
                    "{format}: {text}"
                );
            }
            for (text, value) in [("0", 0.0), ("-0.0", 0.0), ("-10", -10.0)] {
                assert_eq!(
                    refuse("resistivity_ohm_cm", text),
                    StackupError::NonPositive {
                        kind,
                        index: 0,
                        field: "resistivity_ohm_cm",
                        value,
                    },
                    "{format}: {text}"
                );
            }
            // 100 / ρ overflows: the conductivity is not finite.
            assert!(matches!(
                refuse("resistivity_ohm_cm", "1e-320"),
                StackupError::NonFinite {
                    kind: LayerKind::Dielectric,
                    index: 0,
                    field: "conductivity_s_per_m",
                    value,
                } if value == f64::INFINITY
            ));
            assert!(matches!(
                refuse("conductivity_s_per_m", "1e999"),
                StackupError::Parse { .. }
            ));
            assert!(matches!(
                refuse("conductivity_s_per_m", "\"high\""),
                StackupError::Parse { .. }
            ));
        }
        for field in ["conductivity_s_per_m", "resistivity_ohm_cm"] {
            for (text, value) in [
                ("nan", f64::NAN),
                ("inf", f64::INFINITY),
                ("-inf", f64::NEG_INFINITY),
            ] {
                let document = with_dielectric_keys(StackupFormat::Toml, &[(field, text)]);
                let StackupError::NonFinite {
                    kind: got_kind,
                    index: 0,
                    field: got_field,
                    value: got_value,
                } = refused(StackupFormat::Toml, &document)
                else {
                    panic!("{field} = {text}: expected NonFinite")
                };
                assert_eq!(
                    (got_kind, got_field, got_value.to_bits()),
                    (kind, field, value.to_bits()),
                    "{field} = {text}"
                );
            }
        }
    }

    #[test]
    fn a_dielectric_with_both_conductivity_and_resistivity_is_refused() {
        for format in FORMATS {
            // Consistent or not, one slab has one source for its conductivity.
            for (conductivity, resistivity) in [(10.0, 10.0), (10.0, 5.0), (0.0, 10.0)] {
                let document = with_dielectric_keys(
                    format,
                    &[
                        ("conductivity_s_per_m", &format!("{conductivity:?}")),
                        ("resistivity_ohm_cm", &format!("{resistivity:?}")),
                    ],
                );
                let error = refused(format, &document);
                assert_eq!(
                    error,
                    StackupError::ConflictingConductivity {
                        index: 0,
                        conductivity_s_per_m: conductivity,
                        resistivity_ohm_cm: resistivity,
                    },
                    "{format}"
                );
            }
        }
        let error = refused(
            StackupFormat::Toml,
            &with_dielectric_keys(
                StackupFormat::Toml,
                &[
                    ("conductivity_s_per_m", "10.0"),
                    ("resistivity_ohm_cm", "5.0"),
                ],
            ),
        );
        assert_eq!(
            error.to_string(),
            "dielectrics[0]: `conductivity_s_per_m` (10) and `resistivity_ohm_cm` (5) are both \
             given; write one"
        );
        let error = refused(
            StackupFormat::Json,
            &with_dielectric_keys(StackupFormat::Json, &[("conductivity_s_per_m", "-2.5")]),
        );
        assert_eq!(
            error.to_string(),
            "dielectrics[0]: `conductivity_s_per_m` must be >= 0, got -2.5"
        );
    }

    #[test]
    fn signed_quantities_are_kept() {
        for format in FORMATS {
            let text = base_renumbered(format, "z_bottom_um", "1.1", "-0.725");
            let text = renumbered(&text, format, "etch_bias_um", "0.0", "0.02");
            let stackup = ok(format, &text);

            assert_eq!(stackup.conductors[0].etch_bias_um, -0.01);
            assert_eq!(stackup.conductors[1].etch_bias_um, 0.02);
            assert_eq!(stackup.conductors[1].z_bottom_um, -0.725);
        }
    }

    #[test]
    fn empty_arrays_load_an_empty_stackup() {
        for format in FORMATS {
            let text = match format {
                StackupFormat::Toml => "dielectrics = []\nconductors = []\nvias = []\n",
                StackupFormat::Json => r#"{"dielectrics": [], "conductors": [], "vias": []}"#,
            };
            let stackup = ok(format, text);
            assert_eq!(
                stackup,
                Stackup {
                    dielectrics: vec![],
                    conductors: vec![],
                    vias: vec![],
                    reference_temperature_c: None,
                }
            );
        }
    }

    #[test]
    fn unknown_keys_are_ignored() {
        let (toml, json) = (
            format!("_comment = \"generated\"\n{TOML}"),
            edited(JSON, "{\n", "{\n  \"_comment\": \"generated\",\n"),
        );
        for (format, text) in [(StackupFormat::Toml, toml), (StackupFormat::Json, json)] {
            assert_eq!(ok(format, &text), ok(format, base(format)));
        }
    }

    #[test]
    fn non_finite_numbers_are_refused() {
        let cases = [
            ("z_bottom_um", "0.0", LayerKind::Dielectric, 0),
            ("thickness_um", "0.5", LayerKind::Dielectric, 0),
            ("epsilon_r", "4.0", LayerKind::Dielectric, 0),
            ("z_bottom_um", "1.1", LayerKind::Conductor, 1),
            ("thickness_um", "0.3", LayerKind::Conductor, 0),
            (
                "sheet_resistance_ohm_per_sq",
                "0.1",
                LayerKind::Conductor,
                0,
            ),
            ("etch_bias_um", "-0.01", LayerKind::Conductor, 0),
            ("resistance_per_cut_ohm", "5.0", LayerKind::Via, 0),
            ("cut_width_um", "0.2", LayerKind::Via, 0),
        ];
        for (field, old, kind, index) in cases {
            for (text, value) in [
                ("nan", f64::NAN),
                ("inf", f64::INFINITY),
                ("-inf", f64::NEG_INFINITY),
            ] {
                let text = base_renumbered(StackupFormat::Toml, field, old, text);
                let StackupError::NonFinite {
                    kind: got_kind,
                    index: got_index,
                    field: got_field,
                    value: got_value,
                } = refused(StackupFormat::Toml, &text)
                else {
                    panic!("{field} = {text}: expected NonFinite, got a different error")
                };
                assert_eq!(
                    (got_kind, got_index, got_field, got_value.to_bits()),
                    (kind, index, field, value.to_bits()),
                    "{field} = {text}"
                );
            }
        }
    }

    #[test]
    fn numbers_beyond_f64_are_refused() {
        for format in FORMATS {
            for (field, old, text) in [
                ("thickness_um", "0.5", "1e999"),
                ("etch_bias_um", "-0.01", "-1e999"),
                ("cut_width_um", "0.2", "1e999"),
            ] {
                let document = base_renumbered(format, field, old, text);
                let error = refused(format, &document);
                assert!(
                    matches!(&error, StackupError::Parse { format: got, .. } if *got == format),
                    "{format}, {field} = {text}: expected a parse error, got {error}"
                );
            }
        }
    }

    #[test]
    fn non_positive_numbers_are_refused() {
        let cases = [
            ("thickness_um", "0.5", LayerKind::Dielectric, 0),
            ("epsilon_r", "4.0", LayerKind::Dielectric, 0),
            ("thickness_um", "0.3", LayerKind::Conductor, 0),
            (
                "sheet_resistance_ohm_per_sq",
                "0.1",
                LayerKind::Conductor,
                0,
            ),
            ("resistance_per_cut_ohm", "5.0", LayerKind::Via, 0),
            ("cut_width_um", "0.2", LayerKind::Via, 0),
        ];
        for format in FORMATS {
            for (field, old, kind, index) in cases {
                for (text, value) in [("0", 0.0), ("-1", -1.0)] {
                    let document = base_renumbered(format, field, old, text);
                    assert_eq!(
                        refused(format, &document),
                        StackupError::NonPositive {
                            kind,
                            index,
                            field,
                            value,
                        },
                        "{format}: {field} = {text}"
                    );
                }
            }
        }
    }

    #[test]
    fn negative_zero_is_refused_where_positive_is_required() {
        for format in FORMATS {
            let document = base_renumbered(format, "thickness_um", "0.5", "-0.0");
            let error = refused(format, &document);
            assert!(matches!(error, StackupError::NonPositive { value, .. } if value == 0.0));
        }
    }

    #[test]
    fn duplicate_conductor_names_are_refused() {
        for format in FORMATS {
            let document = match format {
                StackupFormat::Toml => edited(base(format), "name = \"M2\"", "name = \"M1\""),
                StackupFormat::Json => edited(base(format), "\"name\": \"M2\"", "\"name\": \"M1\""),
            };
            assert_eq!(
                refused(format, &document),
                StackupError::DuplicateConductorName {
                    name: "M1".to_owned(),
                    first: 0,
                    second: 1,
                }
            );
        }
    }

    #[test]
    fn duplicate_gds_pairs_are_refused() {
        for format in FORMATS {
            let document = base_renumbered(format, "gds_layer", "69", "68");
            assert_eq!(
                refused(format, &document),
                StackupError::DuplicateGdsLayer {
                    gds_layer: 68,
                    gds_datatype: 20,
                    first: "M1".to_owned(),
                    second: "M2".to_owned(),
                }
            );
        }
    }

    #[test]
    fn same_gds_layer_with_a_different_datatype_loads() {
        for format in FORMATS {
            let (layer, datatype) = match format {
                StackupFormat::Toml => (
                    "gds_layer = 69\ngds_datatype = 20",
                    "gds_layer = 68\ngds_datatype = 44",
                ),
                StackupFormat::Json => (
                    "\"gds_layer\": 69, \"gds_datatype\": 20",
                    "\"gds_layer\": 68, \"gds_datatype\": 44",
                ),
            };
            let stackup = ok(format, &edited(base(format), layer, datatype));
            assert_eq!(
                (
                    (
                        stackup.conductors[0].gds_layer,
                        stackup.conductors[0].gds_datatype
                    ),
                    (
                        stackup.conductors[1].gds_layer,
                        stackup.conductors[1].gds_datatype
                    ),
                ),
                ((68, 20), (68, 44))
            );
        }
    }

    #[test]
    fn vias_naming_an_unknown_conductor_are_refused() {
        for format in FORMATS {
            for (field, old) in [("lower", "M1"), ("upper", "M2")] {
                let document = match format {
                    StackupFormat::Toml => edited(
                        base(format),
                        &format!("{field} = \"{old}\""),
                        &format!("{field} = \"M9\""),
                    ),
                    StackupFormat::Json => edited(
                        base(format),
                        &format!("\"{field}\": \"{old}\""),
                        &format!("\"{field}\": \"M9\""),
                    ),
                };
                assert_eq!(
                    refused(format, &document),
                    StackupError::UnknownConductor {
                        index: 0,
                        field,
                        name: "M9".to_owned(),
                    },
                    "{format}: {field}"
                );
            }
        }
    }

    #[test]
    fn vias_connecting_a_conductor_to_itself_are_refused() {
        for format in FORMATS {
            let document = match format {
                StackupFormat::Toml => edited(base(format), "upper = \"M2\"", "upper = \"M1\""),
                StackupFormat::Json => {
                    edited(base(format), "\"upper\": \"M2\"", "\"upper\": \"M1\"")
                }
            };
            assert_eq!(
                refused(format, &document),
                StackupError::SelfConnectedVia {
                    index: 0,
                    name: "M1".to_owned(),
                }
            );
        }
    }

    #[test]
    fn via_errors_report_the_position_in_vias() {
        let document = edited(
            TOML,
            "cut_width_um = 0.2\n",
            "cut_width_um = 0.2\n\n[[vias]]\nlower = \"M9\"\nupper = \"M2\"\n\
             resistance_per_cut_ohm = 5.0\ncut_width_um = 0.2\n",
        );
        assert_eq!(
            refused(StackupFormat::Toml, &document),
            StackupError::UnknownConductor {
                index: 1,
                field: "lower",
                name: "M9".to_owned(),
            }
        );
    }

    #[test]
    fn malformed_documents_are_refused() {
        let toml = refused(StackupFormat::Toml, "dielectrics = ");
        let json = refused(StackupFormat::Json, "{");
        assert!(matches!(
            &toml,
            StackupError::Parse {
                format: StackupFormat::Toml,
                ..
            }
        ));
        assert!(matches!(
            &json,
            StackupError::Parse {
                format: StackupFormat::Json,
                ..
            }
        ));
        assert!(
            toml.to_string().starts_with("invalid TOML stackup: "),
            "{toml}"
        );
        assert!(
            json.to_string().starts_with("invalid JSON stackup: "),
            "{json}"
        );
    }

    #[test]
    fn documents_that_do_not_match_the_shape_are_refused() {
        let missing_field = [
            edited(TOML, "etch_bias_um = -0.01\n", ""),
            edited(JSON, "\"etch_bias_um\": -0.01", "\"etch_bias\": -0.01"),
        ];
        let missing_array = [
            edited(
                TOML,
                "\n[[vias]]\nlower = \"M1\"\nupper = \"M2\"\nresistance_per_cut_ohm = 5.0\n\
                 cut_width_um = 0.2\n",
                "\n",
            ),
            edited(
                JSON,
                ",\n  \"vias\": [\n    { \"lower\": \"M1\", \"upper\": \"M2\", \
                 \"resistance_per_cut_ohm\": 5.0,\n      \"cut_width_um\": 0.2 }\n  ]",
                "",
            ),
        ];
        let wrong_type = [
            base_renumbered(StackupFormat::Toml, "thickness_um", "0.5", "\"thick\""),
            base_renumbered(StackupFormat::Json, "thickness_um", "0.5", "\"thick\""),
        ];
        let fractional_gds_layer = [
            base_renumbered(StackupFormat::Toml, "gds_layer", "68", "68.5"),
            base_renumbered(StackupFormat::Json, "gds_layer", "68", "68.5"),
        ];
        let negative_gds_layer = [
            base_renumbered(StackupFormat::Toml, "gds_layer", "68", "-1"),
            base_renumbered(StackupFormat::Json, "gds_layer", "68", "-1"),
        ];
        let not_a_number = [
            base_renumbered(StackupFormat::Toml, "epsilon_r", "4.0", "true"),
            base_renumbered(StackupFormat::Json, "epsilon_r", "4.0", "NaN"),
        ];
        for format in FORMATS {
            let documents: [&str; 6] = match format {
                StackupFormat::Toml => [
                    &missing_field[0],
                    &missing_array[0],
                    &wrong_type[0],
                    &fractional_gds_layer[0],
                    &negative_gds_layer[0],
                    &not_a_number[0],
                ],
                StackupFormat::Json => [
                    &missing_field[1],
                    &missing_array[1],
                    &wrong_type[1],
                    &fractional_gds_layer[1],
                    &negative_gds_layer[1],
                    &not_a_number[1],
                ],
            };
            for document in documents {
                let error = refused(format, document);
                assert!(
                    matches!(&error, StackupError::Parse { format: got, .. } if *got == format),
                    "{format}: expected a parse error for {document:?}, got {error}"
                );
            }
        }
    }

    #[test]
    fn validation_errors_name_the_entry_and_the_field() {
        let error = refused(
            StackupFormat::Json,
            &base_renumbered(StackupFormat::Json, "cut_width_um", "0.2", "0"),
        );
        assert_eq!(
            error.to_string(),
            "vias[0]: `cut_width_um` must be > 0, got 0"
        );

        let error = StackupError::DuplicateGdsLayer {
            gds_layer: 68,
            gds_datatype: 20,
            first: "M1".to_owned(),
            second: "M2".to_owned(),
        };
        assert_eq!(
            error.to_string(),
            "conductors `M1` and `M2` share GDS layer/datatype 68/20"
        );
    }

    /// The last field of a layer of the base document, in each format:
    /// `tc1` and `tc2` are written after it.
    const M1_END: (&str, &str) = ("etch_bias_um = -0.01\n", "\"etch_bias_um\": -0.01");
    const M2_END: (&str, &str) = ("etch_bias_um = 0.0\n", "\"etch_bias_um\": 0.0");
    const VIA_END: (&str, &str) = ("cut_width_um = 0.2\n", "\"cut_width_um\": 0.2");

    /// `text` with `keys` written after the last field `end` of a layer,
    /// each a key and the number to write for it.
    fn with_keys(
        text: &str,
        format: StackupFormat,
        end: (&str, &str),
        keys: &[(&str, &str)],
    ) -> String {
        let end = match format {
            StackupFormat::Toml => end.0,
            StackupFormat::Json => end.1,
        };
        let added: String = match format {
            StackupFormat::Toml => keys
                .iter()
                .map(|(key, value)| format!("{key} = {value}\n"))
                .collect(),
            StackupFormat::Json => keys
                .iter()
                .map(|(key, value)| format!(", \"{key}\": {value}"))
                .collect(),
        };
        edited(text, end, &format!("{end}{added}"))
    }

    /// The base document of `format` with `value` as its reference
    /// temperature.
    fn with_reference(format: StackupFormat, value: &str) -> String {
        match format {
            // The keys of the root table come before any `[[table]]` of it.
            StackupFormat::Toml => {
                format!("reference_temperature_c = {value}\n{}", base(format))
            }
            StackupFormat::Json => edited(
                base(format),
                "{\n",
                &format!("{{\n  \"reference_temperature_c\": {value},\n"),
            ),
        }
    }

    /// The base stackup with a reference temperature of 25 °C, `tc1` and
    /// `tc2` on M1, `tc2` alone on M2 and `tc1` alone on the via.
    fn coefficient_stackup() -> Stackup {
        let text = with_reference(StackupFormat::Toml, "25.0");
        let text = with_keys(
            &text,
            StackupFormat::Toml,
            M1_END,
            &[("tc1", "0.0033"), ("tc2", "0.000001")],
        );
        let text = with_keys(&text, StackupFormat::Toml, M2_END, &[("tc2", "-0.000002")]);
        let text = with_keys(&text, StackupFormat::Toml, VIA_END, &[("tc1", "0.0005")]);
        ok(StackupFormat::Toml, &text)
    }

    #[test]
    fn temperature_coefficients_and_the_reference_load_in_both_formats() {
        let mut loaded = Vec::new();
        for format in FORMATS {
            let implicit = ok(format, base(format));
            assert_eq!(implicit.reference_temperature_c, None);
            for layer in &implicit.conductors {
                assert_eq!((layer.tc1_per_k, layer.tc2_per_k2), (None, None));
            }
            assert_eq!(
                (implicit.vias[0].tc1_per_k, implicit.vias[0].tc2_per_k2),
                (None, None)
            );

            let text = with_reference(format, "25.0");
            let text = with_keys(&text, format, M1_END, &[("tc1", "0.0033"), ("tc2", "1e-6")]);
            let text = with_keys(&text, format, VIA_END, &[("tc1", "0.0005")]);
            // A coefficient of zero is written, and is a coefficient.
            let text = with_keys(&text, format, M2_END, &[("tc2", "-2e-6"), ("tc1", "0")]);
            let stackup = ok(format, &text);
            assert_eq!(stackup.reference_temperature_c, Some(25.0));
            let (m1, m2) = (&stackup.conductors[0], &stackup.conductors[1]);
            assert_eq!((m1.tc1_per_k, m1.tc2_per_k2), (Some(0.0033), Some(1e-6)));
            assert_eq!((m2.tc1_per_k, m2.tc2_per_k2), (Some(0.0), Some(-2e-6)));
            assert_eq!(
                (stackup.vias[0].tc1_per_k, stackup.vias[0].tc2_per_k2),
                (Some(0.0005), None)
            );
            // Nothing else of the stackup moved.
            let mut expected = implicit.clone();
            expected.reference_temperature_c = Some(25.0);
            expected.conductors[0].tc1_per_k = Some(0.0033);
            expected.conductors[0].tc2_per_k2 = Some(1e-6);
            expected.conductors[1].tc1_per_k = Some(0.0);
            expected.conductors[1].tc2_per_k2 = Some(-2e-6);
            expected.vias[0].tc1_per_k = Some(0.0005);
            assert_eq!(stackup, expected, "{format}");
            loaded.push(stackup);
        }
        assert_eq!(loaded[0], loaded[1]);
    }

    #[test]
    fn non_finite_temperature_values_are_refused() {
        let cases = [
            (M1_END, LayerKind::Conductor, 0, "tc1"),
            (M2_END, LayerKind::Conductor, 1, "tc2"),
            (VIA_END, LayerKind::Via, 0, "tc1"),
            (VIA_END, LayerKind::Via, 0, "tc2"),
        ];
        for (end, kind, index, field) in cases {
            for (text, value) in [
                ("nan", f64::NAN),
                ("inf", f64::INFINITY),
                ("-inf", f64::NEG_INFINITY),
            ] {
                let document = with_keys(TOML, StackupFormat::Toml, end, &[(field, text)]);
                let StackupError::NonFinite {
                    kind: got_kind,
                    index: got_index,
                    field: got_field,
                    value: got_value,
                } = refused(StackupFormat::Toml, &document)
                else {
                    panic!("{field} = {text}: expected NonFinite")
                };
                assert_eq!(
                    (got_kind, got_index, got_field, got_value.to_bits()),
                    (kind, index, field, value.to_bits()),
                    "{field} = {text}"
                );
            }
        }
        assert!(matches!(
            refused(
                StackupFormat::Toml,
                &with_reference(StackupFormat::Toml, "nan")
            ),
            StackupError::NonFiniteReferenceTemperature(value) if value.is_nan()
        ));
        for (text, value) in [("inf", f64::INFINITY), ("-inf", f64::NEG_INFINITY)] {
            assert_eq!(
                refused(
                    StackupFormat::Toml,
                    &with_reference(StackupFormat::Toml, text)
                ),
                StackupError::NonFiniteReferenceTemperature(value),
                "{text}"
            );
        }
        // JSON writes none of them: a bare `NaN` is not a number to it,
        // and a number beyond f64 is a parse error in either format.
        assert!(matches!(
            refused(
                StackupFormat::Json,
                &with_reference(StackupFormat::Json, "NaN")
            ),
            StackupError::Parse { .. }
        ));
        for format in FORMATS {
            for document in [
                with_reference(format, "1e999"),
                with_keys(base(format), format, VIA_END, &[("tc2", "-1e999")]),
            ] {
                assert!(
                    matches!(&refused(format, &document), StackupError::Parse { format: got, .. } if *got == format),
                    "{format}: expected a parse error for {document:?}"
                );
            }
        }
        assert_eq!(
            StackupError::NonFiniteReferenceTemperature(f64::NAN).to_string(),
            "`reference_temperature_c` must be finite, got NaN"
        );
    }

    #[test]
    fn at_temperature_scales_every_resistance_of_a_layer_with_a_coefficient() {
        let stackup = coefficient_stackup();
        let factor = |tc1: f64, tc2: f64, dt: f64| 1.0 + tc1 * dt + tc2 * dt * dt;
        for temperature_c in [125.0, -40.0, 25.0, 0.0, 26.85] {
            let dt = temperature_c - 25.0;
            let mut expected = stackup.clone();
            expected.conductors[0].sheet_resistance_ohm_per_sq *= factor(0.0033, 1e-6, dt);
            expected.conductors[1].sheet_resistance_ohm_per_sq *= factor(0.0, -2e-6, dt);
            expected.vias[0].resistance_per_cut_ohm *= factor(0.0005, 0.0, dt);
            assert_eq!(
                stackup.at_temperature(temperature_c).unwrap(),
                expected,
                "{temperature_c} C"
            );
        }
        // Hand values at 125 °C, 100 K from the reference: M1 by 1.34, M2
        // by 0.98 and the via by 1.05.
        let hot = stackup.at_temperature(125.0).unwrap();
        assert!((hot.conductors[0].sheet_resistance_ohm_per_sq - 0.134).abs() < 1e-15);
        assert!((hot.conductors[1].sheet_resistance_ohm_per_sq - 0.049).abs() < 1e-15);
        assert_eq!(hot.vias[0].resistance_per_cut_ohm, 5.25);
        assert_eq!(
            (hot.conductors[0].tc1_per_k, hot.vias[0].tc1_per_k),
            (Some(0.0033), Some(0.0005)),
            "the coefficients are kept"
        );
        // At the reference, the same stackup to the bit; the one given is
        // not touched.
        assert_eq!(stackup.at_temperature(25.0).unwrap(), stackup);
        assert_eq!(stackup.conductors[0].sheet_resistance_ohm_per_sq, 0.1);
        assert_eq!(stackup.vias[0].resistance_per_cut_ohm, 5.0);
    }

    #[test]
    fn a_temperature_refuses_what_cannot_be_scaled() {
        // A coefficient with no reference temperature to apply it from is
        // refused, the first such layer named: a conductor first, a via
        // when only a via carries one.
        let m1_only = with_keys(TOML, StackupFormat::Toml, M1_END, &[("tc2", "1e-6")]);
        assert_eq!(
            ok(StackupFormat::Toml, &m1_only).at_temperature(125.0),
            Err(TemperatureError::NoReferenceTemperature {
                kind: LayerKind::Conductor,
                layer: "M1".to_owned(),
            })
        );
        let via_only = with_keys(TOML, StackupFormat::Toml, VIA_END, &[("tc1", "0.0005")]);
        assert_eq!(
            ok(StackupFormat::Toml, &via_only).at_temperature(125.0),
            Err(TemperatureError::NoReferenceTemperature {
                kind: LayerKind::Via,
                layer: "M1-M2".to_owned(),
            })
        );
        // With no coefficient, no reference is needed: the same stackup.
        let plain = ok(StackupFormat::Toml, TOML);
        assert_eq!(plain.at_temperature(125.0).unwrap(), plain);

        // A factor that is zero, negative or not finite names the layer:
        // at 153 °C the M2 coefficient of -1/128, -2/128 and f64::MAX per
        // kelvin gives 0, -1 and infinity.
        let mut stackup = coefficient_stackup();
        for (tc1, factor) in [
            (-0.0078125, 0.0),
            (-0.015625, -1.0),
            (f64::MAX, f64::INFINITY),
        ] {
            stackup.conductors[1].tc1_per_k = Some(tc1);
            stackup.conductors[1].tc2_per_k2 = None;
            assert_eq!(
                stackup.at_temperature(153.0),
                Err(TemperatureError::Factor {
                    kind: LayerKind::Conductor,
                    layer: "M2".to_owned(),
                    temperature_c: 153.0,
                    factor,
                }),
                "tc1 = {tc1}"
            );
        }
        // The quadratic term alone, and a via layer.
        stackup.conductors[1].tc1_per_k = None;
        stackup.conductors[1].tc2_per_k2 = Some(-1.0 / (128.0 * 128.0));
        assert_eq!(
            stackup.at_temperature(153.0),
            Err(TemperatureError::Factor {
                kind: LayerKind::Conductor,
                layer: "M2".to_owned(),
                temperature_c: 153.0,
                factor: 0.0,
            })
        );
        stackup.conductors[1].tc2_per_k2 = None;
        stackup.vias[0].tc1_per_k = Some(-0.015625);
        assert_eq!(
            stackup.at_temperature(153.0),
            Err(TemperatureError::Factor {
                kind: LayerKind::Via,
                layer: "M1-M2".to_owned(),
                temperature_c: 153.0,
                factor: -1.0,
            })
        );
        // A temperature that is not finite.
        assert!(matches!(
            plain.at_temperature(f64::NAN),
            Err(TemperatureError::NonFinite(value)) if value.is_nan()
        ));
        for temperature_c in [f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                plain.at_temperature(temperature_c),
                Err(TemperatureError::NonFinite(temperature_c))
            );
        }
        assert_eq!(
            TemperatureError::NoReferenceTemperature {
                kind: LayerKind::Conductor,
                layer: "M1".to_owned(),
            }
            .to_string(),
            "conductor layer `M1` carries a temperature coefficient and the stackup gives no \
             `reference_temperature_c` to apply it from"
        );
        assert_eq!(
            TemperatureError::Factor {
                kind: LayerKind::Via,
                layer: "M1-M2".to_owned(),
                temperature_c: 153.0,
                factor: 0.0,
            }
            .to_string(),
            "via layer `M1-M2`: the factor of its resistance at 153 C is 0, which must be \
             finite and > 0"
        );
        assert_eq!(
            TemperatureError::NonFinite(f64::NAN).to_string(),
            "the temperature must be finite, got NaN"
        );
    }

    #[test]
    fn the_layers_without_a_coefficient_are_named() {
        assert_eq!(
            coefficient_stackup()
                .layers_without_coefficients()
                .collect::<Vec<_>>(),
            Vec::<(LayerKind, String)>::new()
        );
        let plain = ok(StackupFormat::Toml, TOML);
        assert_eq!(
            plain.layers_without_coefficients().collect::<Vec<_>>(),
            [
                (LayerKind::Conductor, "M1".to_owned()),
                (LayerKind::Conductor, "M2".to_owned()),
                (LayerKind::Via, "M1-M2".to_owned()),
            ]
        );
        // Only the layers without one, each once, whatever the others.
        let m2_only = with_keys(TOML, StackupFormat::Toml, M2_END, &[("tc1", "0.002")]);
        assert_eq!(
            ok(StackupFormat::Toml, &m2_only)
                .layers_without_coefficients()
                .collect::<Vec<_>>(),
            [
                (LayerKind::Conductor, "M1".to_owned()),
                (LayerKind::Via, "M1-M2".to_owned()),
            ]
        );
    }
}
