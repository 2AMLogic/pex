//! Reader of the shared dielectric structure file, format version 1.
//!
//! Several tools describe a dielectric layer stack in one JSON structure
//! file, written once and owned by none of them.
//! [`Stackup::from_structure_file`] takes the dielectrics of a stack from
//! that file and its `conductors` and `vias` from a `pex` process table, and
//! fills the public fields of a [`Stackup`] with both. It is a third way to
//! build one, beside [`Stackup::from_toml`] and [`Stackup::from_json`],
//! which it leaves as they are: a stack with no shared file still needs
//! them, and they are laxer than this reader on purpose.
//!
//! The process table is a stackup document whose `dielectrics` is empty,
//! loaded by either loader. The reader checks its conductors and vias by the
//! loaders' own rules all the same, since a [`Stackup`] can also be built
//! directly, and refuses a table that writes dielectrics: the stack is
//! described in one place. The temperature coefficients of its layers and
//! its reference temperature, if any, are kept as written, for
//! [`Stackup::at_temperature`](crate::stackup::Stackup::at_temperature) to
//! apply as from any stackup. What is over the stack and what is under it are
//! read from nowhere: the permittivity over the stack and the backside stay
//! arguments of
//! [`StratifiedMedium::new`](crate::capacitance::stratified::StratifiedMedium::new).
//!
//! # What the reader does with the file
//!
//! The rules are stated with their reasons in
//! `docs/design/structure-file-reader-rules.md` and are numbered as there.
//!
//! * **R1, heights.** `z = 0` is the bottom of the stack, or the top face
//!   of an open bottom layer. Every other face is the running sum of the
//!   thicknesses below it, so the top of one layer and the bottom of the
//!   next are one and the same `f64`. The process table writes its
//!   conductor heights in this frame, in micrometres.
//! * **R2, the open bottom layer.** The first layer may leave `thickness`
//!   out. It becomes the lowest slab, from `-d` to `0`, where `d` is the
//!   cut-off depth the caller gives in micrometres. There is no default for
//!   `d`, and no layer is cut when none is open.
//! * **R4, conductivity.** `conductivity_s_m` is kept as written, in S/m,
//!   and a layer that leaves it out does not conduct. It reaches
//!   [`solve_admittance`](crate::capacitance::solve_admittance) at a
//!   positive frequency and nothing else, exactly as from a `pex` document.
//! * **R5, permittivity.** `eps_r` is `[re, im]`. `re` must be positive and
//!   `im` zero or negative: a negative `im` is the dielectric loss
//!   `ε'' = −im`, kept as the
//!   [`loss_tangent`](DielectricLayer::loss_tangent) `−im / re`; a positive
//!   one is gain, which no passive slab has.
//! * **R6, material.** `pex` resolves no material library. A layer with a
//!   `material` and no `eps_r` is refused; one with a `material` and no
//!   `conductivity_s_m` is an insulator in `pex`, and is named in
//!   [`StructureStackup::non_conducting_material_layers`].
//! * **R7, units.** Each length is multiplied by `length_unit_m / 1e-6`
//!   before the heights are added up. A converted length that is not
//!   finite is refused.
//! * **R8, refusals.** Everything the file says a reader refuses is a
//!   variant of [`StructureError`]: a version other than the integer `1`, a
//!   key never seen at the top level, on a layer or inside `material`, a
//!   missing or alien `entry_face`, anything but JSON, an empty `layers`,
//!   a `thickness` missing on any layer but the first, a `thickness` or a
//!   `conductivity_s_m` that is not positive, a name that repeats or leaves
//!   `[A-Za-z0-9_.-]`, and a layer with neither `material` nor `eps_r`. The
//!   three metadata keys `lateral_extent`, `lattice_constant` and `doping`
//!   are known by name and not opened. A refusal about one layer names it.
//!
//! # Example
//!
//! ```
//! use pex::stackup::Stackup;
//!
//! let process_table = Stackup::from_toml(r#"
//! dielectrics = []
//! vias = []
//!
//! [[conductors]]
//! name = "M1"
//! gds_layer = 68
//! gds_datatype = 20
//! z_bottom_um = 1.0
//! thickness_um = 0.3
//! sheet_resistance_ohm_per_sq = 0.1
//! etch_bias_um = 0.0
//! "#).unwrap();
//! let file = r#"{
//!   "format_version": 1,
//!   "length_unit_m": 1e-6,
//!   "entry_face": "top",
//!   "layers": [
//!     { "name": "silicon", "eps_r": [11.9, 0.0], "conductivity_s_m": 10.0 },
//!     { "name": "oxide", "eps_r": [3.9, 0.0], "thickness": 1.0 }
//!   ]
//! }"#;
//! let read = Stackup::from_structure_file(file, &process_table, Some(4.0)).unwrap();
//! let silicon = &read.stackup.dielectrics[0];
//! assert_eq!((silicon.z_bottom_um, silicon.thickness_um), (-4.0, 4.0));
//! assert_eq!(silicon.conductivity_s_per_m, 10.0);
//! assert_eq!(read.stackup.dielectrics[1].z_bottom_um, 0.0);
//! assert_eq!(read.stackup.conductors[0].name, "M1");
//! assert_eq!(read.layer_names, ["silicon", "oxide"]);
//! assert!(read.non_conducting_material_layers.is_empty());
//! ```

use std::collections::HashMap;
use std::fmt;

use serde_json::{Map, Value};

use super::{DielectricLayer, RawConductor, RawStackup, RawVia, Stackup, StackupError, Table};

/// Metres per micrometre: the unit of every length in a [`Stackup`].
const MICROMETRE: f64 = 1e-6;

/// The keys of the document the reader has seen. The last three carry
/// metadata that it knows by name and does not open.
const DOCUMENT_KEYS: [&str; 7] = [
    "format_version",
    "length_unit_m",
    "entry_face",
    "layers",
    "lateral_extent",
    "lattice_constant",
    "doping",
];

/// The keys a layer may write.
const LAYER_KEYS: [&str; 5] = ["name", "material", "thickness", "eps_r", "conductivity_s_m"];

/// The keys `material` may write. The reader takes no number from either.
const MATERIAL_KEYS: [&str; 2] = ["key", "phase"];

/// What [`Stackup::from_structure_file`] hands back.
#[derive(Debug, Clone, PartialEq)]
pub struct StructureStackup {
    /// The stackup: its dielectrics from the structure file, bottom to
    /// top, and its conductors and vias from the process table.
    pub stackup: Stackup,
    /// The name of each slab of `stackup.dielectrics`, in its order.
    pub layer_names: Vec<String>,
    /// The names, bottom to top, of the layers that have a `material` and
    /// no `conductivity_s_m`. Each does not conduct in `pex`, whatever its
    /// library record says.
    pub non_conducting_material_layers: Vec<String>,
}

/// The `format_version` of a file that is not the integer `1`.
#[derive(Debug, Clone, PartialEq)]
pub enum FormatVersion {
    /// The key is absent.
    Missing,
    /// An integer other than `1`, such as `2` or `0`.
    Integer(i64),
    /// A number that is not an integer, such as `1.0`.
    Fractional(f64),
    /// Anything but a number, such as `"1"` or `null`.
    NotANumber,
}

/// What is wrong with one layer of a structure file.
#[derive(Debug, Clone, PartialEq)]
pub enum LayerError {
    /// A key the reader has never seen.
    UnknownKey(String),
    /// A key the reader has never seen inside `material`.
    UnknownMaterialKey(String),
    /// `thickness` is left out on a layer but the first.
    MissingThickness,
    /// `thickness` is not positive, as written.
    ThicknessNotPositive(f64),
    /// `thickness` is not finite and positive once converted to
    /// micrometres: as written, and as converted.
    ThicknessConverted {
        /// The thickness as written.
        written: f64,
        /// The thickness in micrometres.
        micrometres: f64,
    },
    /// The top face of the layer is not finite once the thicknesses below
    /// it are added up.
    HeightNotFinite,
    /// `conductivity_s_m` is not positive, as written.
    ConductivityNotPositive(f64),
    /// The real part of `eps_r` is not positive.
    RealPermittivityNotPositive(f64),
    /// The imaginary part of `eps_r` is positive, or is not finite, or its
    /// loss tangent `-im / re` is not.
    ImaginaryPermittivityNotPassive(f64),
    /// The layer has neither `material` nor `eps_r`.
    NeitherMaterialNorPermittivity,
    /// The layer has a `material` and no `eps_r`, and `pex` resolves no
    /// material.
    MaterialWithoutPermittivity,
}

/// Why a structure file, or the process table read with it, was refused.
#[derive(Debug, Clone, PartialEq)]
pub enum StructureError {
    /// The text is not JSON, its top level is not an object, or a value is
    /// not of the type its key takes.
    Parse {
        /// What is wrong, and where in the text when the parser says.
        message: String,
    },
    /// `format_version` is missing or is not the integer `1`.
    Version(FormatVersion),
    /// A key the reader has never seen at the top level.
    UnknownKey(String),
    /// `length_unit_m` is missing, or is not finite and positive.
    LengthUnit(Option<f64>),
    /// `entry_face` is missing, or is a string other than `top` or `bottom`.
    EntryFace(Option<String>),
    /// `layers` is missing or empty.
    NoLayers,
    /// The layer at `index` has no `name`, or one that is empty or has a
    /// character outside `[A-Za-z0-9_.-]`.
    LayerName {
        /// Position of the layer in `layers`.
        index: usize,
        /// The offending name, `None` when there is none.
        name: Option<String>,
    },
    /// Two layers have the same `name`.
    DuplicateLayerName {
        /// The repeated name.
        name: String,
        /// Position of the first layer with that name.
        first: usize,
        /// Position of the second layer with that name.
        second: usize,
    },
    /// A refusal about one layer, which names it.
    Layer {
        /// The layer's `name`.
        name: String,
        /// What is wrong with it.
        error: LayerError,
    },
    /// The file has an open bottom layer and no cut-off depth was given,
    /// or the one given is not finite and positive: in micrometres.
    CutOffDepth(Option<f64>),
    /// The process table writes dielectrics.
    ProcessTableHasDielectrics,
    /// A conductor or a via of the process table breaks a rule of the
    /// loaders.
    ProcessTable(StackupError),
}

impl Stackup {
    /// Reads a structure file of format version 1 together with a process
    /// table.
    ///
    /// `process_table` is a stackup document whose `dielectrics` is empty,
    /// loaded by [`Stackup::from_toml`] or [`Stackup::from_json`]; its
    /// `conductors` and `vias` are kept as they are, temperature
    /// coefficients included, checked again by the loaders' rules, and so
    /// is its `reference_temperature_c`. `cut_off_depth_um` is the depth `d` of R2 in
    /// micrometres, which the file's open bottom layer, if any, is cut off
    /// at: that layer becomes the lowest slab, from `-d` to `0`. It is
    /// required when the first layer leaves `thickness` out, and ignored
    /// otherwise.
    ///
    /// The module documentation states the rules. The permittivity over the
    /// stack and the backside are not read: they are given to the solve.
    ///
    /// # Errors
    ///
    /// Returns a [`StructureError`] for every document the file says a
    /// reader refuses, for the refusals of `pex`'s own, R5 and R6, and for
    /// a process table that writes dielectrics or breaks a rule of the
    /// loaders.
    pub fn from_structure_file(
        text: &str,
        process_table: &Stackup,
        cut_off_depth_um: Option<f64>,
    ) -> Result<StructureStackup, StructureError> {
        let document: Map<String, Value> =
            serde_json::from_str(text).map_err(|error| StructureError::Parse {
                message: error.to_string(),
            })?;
        check_version(&document)?;
        if let Some(key) = unknown_key(&document, &DOCUMENT_KEYS) {
            return Err(StructureError::UnknownKey(key.to_owned()));
        }
        let length_unit_m = typed(&document, "", "length_unit_m", Value::as_f64, "a number")?
            .ok_or(StructureError::LengthUnit(None))?;
        if !(length_unit_m.is_finite() && length_unit_m > 0.0) {
            return Err(StructureError::LengthUnit(Some(length_unit_m)));
        }
        let entry_face = typed(&document, "", "entry_face", Value::as_str, "a string")?
            .ok_or(StructureError::EntryFace(None))?;
        if entry_face != "top" && entry_face != "bottom" {
            return Err(StructureError::EntryFace(Some(entry_face.to_owned())));
        }
        let layers = typed(&document, "", "layers", Value::as_array, "an array")?
            .filter(|layers| !layers.is_empty())
            .ok_or(StructureError::NoLayers)?;
        let slabs = slabs(layers, length_unit_m, cut_off_depth_um)?;
        let process = checked_process_table(process_table)?;
        Ok(StructureStackup {
            stackup: Stackup {
                dielectrics: slabs.dielectrics,
                ..process
            },
            layer_names: slabs.names,
            non_conducting_material_layers: slabs.non_conducting_material,
        })
    }
}

/// Checks that `format_version` is the integer `1`, and names what else it
/// may be.
fn check_version(document: &Map<String, Value>) -> Result<(), StructureError> {
    let written = match document.get("format_version") {
        None => FormatVersion::Missing,
        Some(Value::Number(number)) => match number.as_i64() {
            Some(1) => return Ok(()),
            Some(integer) => FormatVersion::Integer(integer),
            None => FormatVersion::Fractional(number.as_f64().unwrap_or(f64::NAN)),
        },
        Some(_) => FormatVersion::NotANumber,
    };
    Err(StructureError::Version(written))
}

/// The slabs of the layers, bottom to top, their names, and those of R6.
struct Slabs {
    dielectrics: Vec<DielectricLayer>,
    names: Vec<String>,
    non_conducting_material: Vec<String>,
}

fn slabs(
    layers: &[Value],
    length_unit_m: f64,
    cut_off_depth_um: Option<f64>,
) -> Result<Slabs, StructureError> {
    let to_micrometres = length_unit_m / MICROMETRE;
    let mut slabs = Slabs {
        dielectrics: Vec::with_capacity(layers.len()),
        names: Vec::with_capacity(layers.len()),
        non_conducting_material: Vec::new(),
    };
    let mut first_by_name: HashMap<String, usize> = HashMap::new();
    let mut height = 0.0_f64;
    for (index, value) in layers.iter().enumerate() {
        let layer = value.as_object().ok_or_else(|| StructureError::Parse {
            message: format!("layers[{index}] must be an object, got {value}"),
        })?;
        let name = layer_name(layer, index, &mut first_by_name)?;
        let at = format!("layer `{name}`: ");
        if let Some(key) = unknown_key(layer, &LAYER_KEYS) {
            return Err(layer_error(&name, LayerError::UnknownKey(key.to_owned())));
        }
        let material = material(layer, &at, &name)?;
        let thickness = typed(layer, &at, "thickness", Value::as_f64, "a number")?;
        let eps_r = typed(layer, &at, "eps_r", permittivity, "two numbers, `[re, im]`")?;
        let conductivity_s_m = typed(layer, &at, "conductivity_s_m", Value::as_f64, "a number")?;
        let (re, im) = match (material, eps_r) {
            (_, Some(eps_r)) => eps_r,
            (None, None) => {
                return Err(layer_error(
                    &name,
                    LayerError::NeitherMaterialNorPermittivity,
                ));
            }
            (Some(_), None) => {
                return Err(layer_error(&name, LayerError::MaterialWithoutPermittivity));
            }
        };
        if !(re.is_finite() && re > 0.0) {
            return Err(layer_error(
                &name,
                LayerError::RealPermittivityNotPositive(re),
            ));
        }
        // `0.0 - im` rather than `-im`: either zero gives `+0.0`.
        let loss_tangent = (0.0 - im) / re;
        if !(im <= 0.0 && loss_tangent.is_finite()) {
            return Err(layer_error(
                &name,
                LayerError::ImaginaryPermittivityNotPassive(im),
            ));
        }
        let conductivity_s_per_m = match conductivity_s_m {
            Some(sigma) if sigma.is_finite() && sigma > 0.0 => sigma,
            Some(sigma) => {
                return Err(layer_error(
                    &name,
                    LayerError::ConductivityNotPositive(sigma),
                ));
            }
            None => 0.0,
        };
        let (z_bottom_um, thickness_um) = match thickness {
            None if index == 0 => {
                let depth = cut_off_depth_um
                    .filter(|depth| depth.is_finite() && *depth > 0.0)
                    .ok_or(StructureError::CutOffDepth(cut_off_depth_um))?;
                (-depth, depth)
            }
            None => return Err(layer_error(&name, LayerError::MissingThickness)),
            Some(written) => {
                if !(written.is_finite() && written > 0.0) {
                    return Err(layer_error(
                        &name,
                        LayerError::ThicknessNotPositive(written),
                    ));
                }
                let micrometres = written * to_micrometres;
                if !(micrometres.is_finite() && micrometres > 0.0) {
                    return Err(layer_error(
                        &name,
                        LayerError::ThicknessConverted {
                            written,
                            micrometres,
                        },
                    ));
                }
                (height, micrometres)
            }
        };
        height = z_bottom_um + thickness_um;
        if !height.is_finite() {
            return Err(layer_error(&name, LayerError::HeightNotFinite));
        }
        if material.is_some() && conductivity_s_m.is_none() {
            slabs.non_conducting_material.push(name.clone());
        }
        slabs.dielectrics.push(DielectricLayer {
            z_bottom_um,
            thickness_um,
            epsilon_r: re,
            conductivity_s_per_m,
            loss_tangent,
        });
        slabs.names.push(name);
    }
    Ok(slabs)
}

/// The `name` of the layer at `index`: a non-empty string of
/// `[A-Za-z0-9_.-]` that no layer before it has.
fn layer_name(
    layer: &Map<String, Value>,
    index: usize,
    first_by_name: &mut HashMap<String, usize>,
) -> Result<String, StructureError> {
    let at = format!("layers[{index}]: ");
    let name = typed(layer, &at, "name", Value::as_str, "a string")?
        .ok_or(StructureError::LayerName { index, name: None })?
        .to_owned();
    if name.is_empty()
        || !name
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || b"_.-".contains(&byte))
    {
        return Err(StructureError::LayerName {
            index,
            name: Some(name),
        });
    }
    if let Some(first) = first_by_name.insert(name.clone(), index) {
        return Err(StructureError::DuplicateLayerName {
            name,
            first,
            second: index,
        });
    }
    Ok(name)
}

/// The `material` of a layer, `None` when it has none: an object whose
/// keys are all known, from which no number is taken.
fn material<'a>(
    layer: &'a Map<String, Value>,
    at: &str,
    name: &str,
) -> Result<Option<&'a Map<String, Value>>, StructureError> {
    let material = typed(layer, at, "material", Value::as_object, "an object")?;
    match material.and_then(|material| unknown_key(material, &MATERIAL_KEYS)) {
        Some(key) => Err(layer_error(
            name,
            LayerError::UnknownMaterialKey(key.to_owned()),
        )),
        None => Ok(material),
    }
}

/// The process table without its dielectrics, checked by the loaders'
/// rules as though it had just been read: its conductors, its vias and
/// its reference temperature.
fn checked_process_table(table: &Stackup) -> Result<Stackup, StructureError> {
    if !table.dielectrics.is_empty() {
        return Err(StructureError::ProcessTableHasDielectrics);
    }
    let raw = RawStackup {
        dielectrics: Vec::new(),
        conductors: table
            .conductors
            .iter()
            .map(|conductor| {
                Table(RawConductor {
                    name: conductor.name.clone(),
                    gds_layer: conductor.gds_layer,
                    gds_datatype: conductor.gds_datatype,
                    z_bottom_um: conductor.z_bottom_um,
                    thickness_um: conductor.thickness_um,
                    sheet_resistance_ohm_per_sq: conductor.sheet_resistance_ohm_per_sq,
                    etch_bias_um: conductor.etch_bias_um,
                    tc1: conductor.tc1_per_k,
                    tc2: conductor.tc2_per_k2,
                })
            })
            .collect(),
        vias: table
            .vias
            .iter()
            .map(|via| {
                Table(RawVia {
                    lower: via.lower.clone(),
                    upper: via.upper.clone(),
                    resistance_per_cut_ohm: via.resistance_per_cut_ohm,
                    cut_width_um: via.cut_width_um,
                    tc1: via.tc1_per_k,
                    tc2: via.tc2_per_k2,
                })
            })
            .collect(),
        reference_temperature_c: table.reference_temperature_c,
    };
    raw.validate().map_err(StructureError::ProcessTable)
}

/// The refusal about the layer of `name`.
fn layer_error(name: &str, error: LayerError) -> StructureError {
    StructureError::Layer {
        name: name.to_owned(),
        error,
    }
}

/// The value of `key` as `get` takes it, `None` when the key is absent. A
/// value `get` does not take is a refusal that says it must be `expected`,
/// after `at`.
fn typed<'a, T>(
    object: &'a Map<String, Value>,
    at: &str,
    key: &str,
    get: fn(&'a Value) -> Option<T>,
    expected: &str,
) -> Result<Option<T>, StructureError> {
    match object.get(key) {
        None => Ok(None),
        Some(value) => get(value).map(Some).ok_or_else(|| StructureError::Parse {
            message: format!("{at}`{key}` must be {expected}, got {value}"),
        }),
    }
}

/// `eps_r` as `[re, im]`.
fn permittivity(value: &Value) -> Option<(f64, f64)> {
    let parts = value.as_array()?;
    if parts.len() != 2 {
        return None;
    }
    Some((parts[0].as_f64()?, parts[1].as_f64()?))
}

/// The first key of `object`, in its order, that is not among `known`.
fn unknown_key<'a>(object: &'a Map<String, Value>, known: &[&str]) -> Option<&'a str> {
    object
        .keys()
        .find(|key| !known.contains(&key.as_str()))
        .map(String::as_str)
}

impl fmt::Display for LayerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            LayerError::UnknownKey(key) => write!(f, "unknown key `{key}`"),
            LayerError::UnknownMaterialKey(key) => write!(f, "unknown key `{key}` in `material`"),
            LayerError::MissingThickness => {
                f.write_str("`thickness` is missing; only the first layer may leave it out")
            }
            LayerError::ThicknessNotPositive(value) => {
                write!(f, "`thickness` must be > 0, got {value}")
            }
            LayerError::ThicknessConverted {
                written,
                micrometres,
            } => write!(
                f,
                "`thickness` {written} is {micrometres} micrometres once converted by \
                 `length_unit_m`, and must be finite and > 0"
            ),
            LayerError::HeightNotFinite => {
                f.write_str("its top face is not finite once the thicknesses below it are added up")
            }
            LayerError::ConductivityNotPositive(value) => write!(
                f,
                "`conductivity_s_m` must be > 0, got {value}; leave it out where there is no \
                 conduction"
            ),
            LayerError::RealPermittivityNotPositive(value) => {
                write!(f, "`eps_r` must have a real part > 0, got {value}")
            }
            LayerError::ImaginaryPermittivityNotPassive(value) => write!(
                f,
                "`eps_r` must have a finite imaginary part <= 0 and a finite loss tangent, got \
                 {value}"
            ),
            LayerError::NeitherMaterialNorPermittivity => {
                f.write_str("has neither `material` nor `eps_r`")
            }
            LayerError::MaterialWithoutPermittivity => {
                f.write_str("has a `material` and no `eps_r`, and pex resolves no material")
            }
        }
    }
}

impl fmt::Display for StructureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            StructureError::Parse { message } => write!(f, "invalid structure file: {message}"),
            StructureError::Version(version) => {
                let written = match version {
                    FormatVersion::Missing => "is missing".to_owned(),
                    FormatVersion::Integer(integer) => format!("is {integer}"),
                    FormatVersion::Fractional(number) => format!("is {number}, not an integer"),
                    FormatVersion::NotANumber => "is not a number".to_owned(),
                };
                write!(
                    f,
                    "`format_version` {written}; this reader reads the integer 1"
                )
            }
            StructureError::UnknownKey(key) => {
                write!(f, "unknown key `{key}` at the top level")
            }
            StructureError::LengthUnit(None) => f.write_str("`length_unit_m` is missing"),
            StructureError::LengthUnit(Some(value)) => {
                write!(f, "`length_unit_m` must be finite and > 0, got {value}")
            }
            StructureError::EntryFace(None) => f.write_str("`entry_face` is missing"),
            StructureError::EntryFace(Some(face)) => {
                write!(f, "`entry_face` must be `top` or `bottom`, got `{face}`")
            }
            StructureError::NoLayers => f.write_str("`layers` is missing or empty"),
            StructureError::LayerName { index, name: None } => {
                write!(f, "layers[{index}]: `name` is missing")
            }
            StructureError::LayerName {
                index,
                name: Some(name),
            } => write!(
                f,
                "layers[{index}]: `name` must be a non-empty string of [A-Za-z0-9_.-], got \
                 `{name}`"
            ),
            StructureError::DuplicateLayerName {
                name,
                first,
                second,
            } => write!(
                f,
                "layers[{first}] and layers[{second}] share the name `{name}`"
            ),
            StructureError::Layer { name, error } => write!(f, "layer `{name}`: {error}"),
            StructureError::CutOffDepth(None) => f.write_str(
                "the first layer has no `thickness` and needs a cut-off depth in micrometres, \
                 which was not given",
            ),
            StructureError::CutOffDepth(Some(depth)) => {
                write!(f, "cut-off depth must be finite and > 0, got {depth}")
            }
            StructureError::ProcessTableHasDielectrics => f.write_str(
                "the process table must leave `dielectrics` empty: the stack is described by \
                 the structure file",
            ),
            StructureError::ProcessTable(error) => write!(f, "invalid process table: {error}"),
        }
    }
}

impl std::error::Error for StructureError {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::capacitance::stratified::{Backside, StratifiedMedium};
    use crate::stackup::{ConductorLayer, LayerKind, ViaLayer};
    use serde_json::json;

    /// The example of the design note: silicon of ε_r 11.9 conducting at
    /// 10 S/m, open below, under 1 µm of oxide of ε_r 3.9.
    const FILE: &str = r#"{
  "format_version": 1,
  "length_unit_m": 1e-6,
  "entry_face": "top",
  "layers": [
    { "name": "silicon", "eps_r": [11.9, 0.0], "conductivity_s_m": 10.0 },
    { "name": "oxide", "eps_r": [3.9, 0.0], "thickness": 1.0 }
  ]
}"#;

    /// A finite stack of three layers, 0.5, 0.25 and 1 µm thick: sums that
    /// are exact, so that the faces can be compared as bits.
    const FINITE: &str = r#"{
  "format_version": 1,
  "length_unit_m": 1e-6,
  "entry_face": "bottom",
  "layers": [
    { "name": "silicon", "eps_r": [11.9, 0.0], "thickness": 0.5 },
    { "name": "oxide", "eps_r": [3.9, 0.0], "thickness": 0.25 },
    { "name": "nitride", "eps_r": [7.0, 0.0], "thickness": 1.0 }
  ]
}"#;

    fn slab(
        z_bottom_um: f64,
        thickness_um: f64,
        epsilon_r: f64,
        conductivity_s_per_m: f64,
    ) -> DielectricLayer {
        DielectricLayer {
            z_bottom_um,
            thickness_um,
            epsilon_r,
            conductivity_s_per_m,
            loss_tangent: 0.0,
        }
    }

    fn empty_table() -> Stackup {
        Stackup {
            dielectrics: vec![],
            conductors: vec![],
            vias: vec![],
            reference_temperature_c: None,
        }
    }

    /// Reads `text` with an empty process table.
    fn read(text: &str, cut_off_depth_um: Option<f64>) -> Result<StructureStackup, StructureError> {
        Stackup::from_structure_file(text, &empty_table(), cut_off_depth_um)
    }

    /// Reads `text` with the cut-off depth of the example, 4 µm, which a
    /// file without an open layer ignores.
    fn ok(text: &str) -> StructureStackup {
        read(text, Some(4.0)).unwrap_or_else(|error| panic!("expected a stackup, got {error}"))
    }

    fn refused(text: &str) -> StructureError {
        read(text, Some(4.0)).expect_err("expected the file to be refused")
    }

    /// `text` with `edit` applied to its document.
    fn edited(text: &str, edit: impl FnOnce(&mut Value)) -> String {
        let mut document: Value = serde_json::from_str(text).unwrap();
        edit(&mut document);
        document.to_string()
    }

    fn layer_error(error: StructureError, name: &str, expected: LayerError) {
        assert_eq!(
            error,
            StructureError::Layer {
                name: name.to_owned(),
                error: expected
            }
        );
    }

    /// Checks that `StratifiedMedium::new` finds the faces of the slabs
    /// abutting, which it does to 16 epsilons.
    fn abutting(stackup: &Stackup) {
        StratifiedMedium::new(stackup, 1.0, Backside::Ground)
            .unwrap_or_else(|error| panic!("expected abutting slabs, got {error}"));
    }

    #[test]
    fn r1_a_finite_stack_starts_at_zero_and_each_face_is_the_sum_below_it() {
        let stackup = ok(FINITE).stackup;
        assert_eq!(
            stackup.dielectrics,
            [
                slab(0.0, 0.5, 11.9, 0.0),
                slab(0.5, 0.25, 3.9, 0.0),
                slab(0.75, 1.0, 7.0, 0.0),
            ]
        );
        for pair in stackup.dielectrics.windows(2) {
            assert_eq!(
                pair[0].z_bottom_um + pair[0].thickness_um,
                pair[1].z_bottom_um
            );
        }
        assert_eq!(
            stackup.dielectrics[2].z_bottom_um + stackup.dielectrics[2].thickness_um,
            1.75
        );
        abutting(&stackup);
        // No layer is open, so the depth is not looked at.
        assert_eq!(read(FINITE, None).unwrap().stackup, stackup);
        assert_eq!(read(FINITE, Some(f64::NAN)).unwrap().stackup, stackup);
    }

    #[test]
    fn r1_the_example_of_the_design_note_moves_down_by_the_cut_off() {
        let example = ok(FILE);
        assert_eq!(
            example.stackup,
            Stackup::from_json(
                r#"{ "dielectrics": [
                      { "z_bottom_um": -4.0, "thickness_um": 4.0, "epsilon_r": 11.9,
                        "conductivity_s_per_m": 10.0 },
                      { "z_bottom_um": 0.0, "thickness_um": 1.0, "epsilon_r": 3.9 }
                    ],
                    "conductors": [], "vias": [] }"#
            )
            .unwrap()
        );
        assert_eq!(example.non_conducting_material_layers, Vec::<String>::new());
        abutting(&example.stackup);
        // The top of the oxide stays at 1 µm whatever the cut-off.
        for depth in [1.0, 4.0, 100.0, 0.001] {
            let stackup = read(FILE, Some(depth)).unwrap().stackup;
            assert_eq!(stackup.dielectrics[0], slab(-depth, depth, 11.9, 10.0));
            assert_eq!(stackup.dielectrics[1], slab(0.0, 1.0, 3.9, 0.0));
            abutting(&stackup);
        }
    }

    #[test]
    fn r2_an_open_bottom_layer_alone_runs_from_minus_the_depth_to_zero() {
        let text = edited(FILE, |document| {
            document["layers"] = json!([
                { "name": "silicon", "eps_r": [11.9, 0.0], "conductivity_s_m": 10.0 }
            ]);
        });
        let stackup = ok(&text).stackup;
        assert_eq!(stackup.dielectrics, [slab(-4.0, 4.0, 11.9, 10.0)]);
        assert_eq!(
            stackup,
            Stackup::from_json(
                r#"{ "dielectrics": [
                      { "z_bottom_um": -4.0, "thickness_um": 4.0, "epsilon_r": 11.9,
                        "conductivity_s_per_m": 10.0 } ],
                    "conductors": [], "vias": [] }"#
            )
            .unwrap()
        );
        abutting(&stackup);
        assert_eq!(
            read(&text, Some(0.3)).unwrap().stackup.dielectrics[0].z_bottom_um,
            -0.3
        );
    }

    #[test]
    fn r2_an_open_bottom_layer_needs_a_finite_positive_cut_off_depth() {
        assert_eq!(
            read(FILE, None).unwrap_err(),
            StructureError::CutOffDepth(None)
        );
        for depth in [0.0, -0.0, -4.0, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                read(FILE, Some(depth)).unwrap_err(),
                StructureError::CutOffDepth(Some(depth)),
                "{depth}"
            );
        }
        assert!(matches!(
            read(FILE, Some(f64::NAN)).unwrap_err(),
            StructureError::CutOffDepth(Some(depth)) if depth.is_nan()
        ));
        assert_eq!(
            read(FILE, Some(-4.0)).unwrap_err().to_string(),
            "cut-off depth must be finite and > 0, got -4"
        );
        assert_eq!(
            read(FILE, None).unwrap_err().to_string(),
            "the first layer has no `thickness` and needs a cut-off depth in micrometres, \
             which was not given"
        );
    }

    /// A process table of two conductors and a via between them, loaded by
    /// the native loader: M1 on the oxide and M2 over it.
    fn process_table() -> Stackup {
        Stackup::from_toml(
            r#"
dielectrics = []

[[conductors]]
name = "M1"
gds_layer = 68
gds_datatype = 20
z_bottom_um = 1.0
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = -0.01

[[conductors]]
name = "M2"
gds_layer = 69
gds_datatype = 20
z_bottom_um = 2.0
thickness_um = 0.4
sheet_resistance_ohm_per_sq = 0.05
etch_bias_um = 0.0

[[vias]]
lower = "M1"
upper = "M2"
resistance_per_cut_ohm = 5.0
cut_width_um = 0.2
"#,
        )
        .unwrap()
    }

    /// The stack of the example of the design note as a `pex` document,
    /// with the conductors and via of [`process_table`].
    const NATIVE: &str = r#"{ "dielectrics": [
        { "z_bottom_um": -4.0, "thickness_um": 4.0, "epsilon_r": 11.9,
          "conductivity_s_per_m": 10.0 },
        { "z_bottom_um": 0.0, "thickness_um": 1.0, "epsilon_r": 3.9 } ],
      "conductors": [
        { "name": "M1", "gds_layer": 68, "gds_datatype": 20, "z_bottom_um": 1.0,
          "thickness_um": 0.3, "sheet_resistance_ohm_per_sq": 0.1,
          "etch_bias_um": -0.01 },
        { "name": "M2", "gds_layer": 69, "gds_datatype": 20, "z_bottom_um": 2.0,
          "thickness_um": 0.4, "sheet_resistance_ohm_per_sq": 0.05,
          "etch_bias_um": 0.0 } ],
      "vias": [
        { "lower": "M1", "upper": "M2", "resistance_per_cut_ohm": 5.0,
          "cut_width_um": 0.2 } ] }"#;

    #[test]
    fn r3_conductors_and_vias_are_the_process_table_s_unchanged() {
        let table = process_table();
        assert!(table.dielectrics.is_empty());
        for depth in [2.0, 4.0, 10.0] {
            let read = Stackup::from_structure_file(FILE, &table, Some(depth)).unwrap();
            assert_eq!(read.stackup.conductors, table.conductors, "{depth}");
            assert_eq!(read.stackup.vias, table.vias, "{depth}");
            assert_eq!(read.stackup.dielectrics.len(), 2);
            // M1 lies on the oxide, whose top is at 1 µm whatever the depth.
            assert_eq!(read.stackup.conductors[0].z_bottom_um, 1.0);
            assert_eq!(
                read.stackup.dielectrics[1].z_bottom_um + read.stackup.dielectrics[1].thickness_um,
                1.0
            );
            // What is outside the stack is the caller's, not the file's.
            for backside in [Backside::Ground, Backside::Open { epsilon_r: 1.0 }] {
                StratifiedMedium::new(&read.stackup, 2.5, backside).unwrap();
            }
        }
        let native = Stackup::from_json(NATIVE).unwrap();
        assert_eq!(
            Stackup::from_structure_file(FILE, &table, Some(4.0))
                .unwrap()
                .stackup,
            native
        );
    }

    #[test]
    fn r3_a_process_table_with_dielectrics_is_refused() {
        let table = Stackup::from_json(
            r#"{ "dielectrics": [
                  { "z_bottom_um": 0.0, "thickness_um": 1.0, "epsilon_r": 4.0 } ],
                "conductors": [], "vias": [] }"#,
        )
        .unwrap();
        assert_eq!(
            Stackup::from_structure_file(FILE, &table, Some(4.0)),
            Err(StructureError::ProcessTableHasDielectrics)
        );
        assert_eq!(
            StructureError::ProcessTableHasDielectrics.to_string(),
            "the process table must leave `dielectrics` empty: the stack is described by the \
             structure file"
        );
    }

    #[test]
    fn r3_invalid_process_data_is_refused_by_the_loaders_rules() {
        let conductor = |thickness_um: f64| ConductorLayer {
            name: "M1".to_owned(),
            gds_layer: 68,
            gds_datatype: 20,
            z_bottom_um: 1.0,
            thickness_um,
            sheet_resistance_ohm_per_sq: 0.1,
            etch_bias_um: 0.0,
            tc1_per_k: None,
            tc2_per_k2: None,
        };
        let via = |lower: &str, upper: &str, cut_width_um: f64| ViaLayer {
            lower: lower.to_owned(),
            upper: upper.to_owned(),
            resistance_per_cut_ohm: 5.0,
            cut_width_um,
            tc1_per_k: None,
            tc2_per_k2: None,
        };
        let table = |conductors: Vec<ConductorLayer>, vias: Vec<ViaLayer>| Stackup {
            dielectrics: vec![],
            conductors,
            vias,
            reference_temperature_c: None,
        };
        let cases: [(Stackup, StackupError); 5] = [
            (
                table(vec![conductor(0.0)], vec![]),
                StackupError::NonPositive {
                    kind: LayerKind::Conductor,
                    index: 0,
                    field: "thickness_um",
                    value: 0.0,
                },
            ),
            (
                table(vec![conductor(0.3), conductor(0.3)], vec![]),
                StackupError::DuplicateConductorName {
                    name: "M1".to_owned(),
                    first: 0,
                    second: 1,
                },
            ),
            (
                table(vec![conductor(0.3)], vec![via("M1", "M9", 0.2)]),
                StackupError::UnknownConductor {
                    index: 0,
                    field: "upper",
                    name: "M9".to_owned(),
                },
            ),
            (
                table(vec![conductor(0.3)], vec![via("M1", "M1", 0.2)]),
                StackupError::SelfConnectedVia {
                    index: 0,
                    name: "M1".to_owned(),
                },
            ),
            (
                table(vec![conductor(0.3)], vec![via("M1", "M1", -0.2)]),
                StackupError::NonPositive {
                    kind: LayerKind::Via,
                    index: 0,
                    field: "cut_width_um",
                    value: -0.2,
                },
            ),
        ];
        for (table, expected) in cases {
            assert_eq!(
                Stackup::from_structure_file(FILE, &table, Some(4.0)),
                Err(StructureError::ProcessTable(expected)),
                "{table:?}"
            );
        }
        let infinite = table(vec![conductor(f64::INFINITY)], vec![]);
        assert!(matches!(
            Stackup::from_structure_file(FILE, &infinite, Some(4.0)),
            Err(StructureError::ProcessTable(StackupError::NonFinite {
                kind: LayerKind::Conductor,
                index: 0,
                field: "thickness_um",
                value
            })) if value == f64::INFINITY
        ));
        let error =
            Stackup::from_structure_file(FILE, &table(vec![conductor(0.0)], vec![]), Some(4.0))
                .unwrap_err();
        assert_eq!(
            error.to_string(),
            "invalid process table: conductors[0]: `thickness_um` must be > 0, got 0"
        );
        // The file is read before the table is checked.
        assert!(matches!(
            Stackup::from_structure_file("{", &table(vec![conductor(0.0)], vec![]), None),
            Err(StructureError::Parse { .. })
        ));
        assert!(Stackup::from_structure_file(FILE, &empty_table(), Some(4.0)).is_ok());
    }

    #[test]
    fn r3_the_temperature_coefficients_of_the_process_table_are_kept() {
        // A table with a reference temperature and a coefficient on every
        // layer, in TOML: kept as written, and scaled from the stackup
        // read as from the table itself.
        let table = Stackup::from_toml(
            r#"
dielectrics = []
reference_temperature_c = 25.0

[[conductors]]
name = "M1"
gds_layer = 68
gds_datatype = 20
z_bottom_um = 1.0
thickness_um = 0.3
sheet_resistance_ohm_per_sq = 0.1
etch_bias_um = -0.01
tc1 = 0.0033
tc2 = 0.000001

[[conductors]]
name = "M2"
gds_layer = 69
gds_datatype = 20
z_bottom_um = 2.0
thickness_um = 0.4
sheet_resistance_ohm_per_sq = 0.05
etch_bias_um = 0.0
tc2 = -0.000002

[[vias]]
lower = "M1"
upper = "M2"
resistance_per_cut_ohm = 5.0
cut_width_um = 0.2
tc1 = 0.0005
"#,
        )
        .unwrap();
        let read = Stackup::from_structure_file(FILE, &table, Some(4.0))
            .unwrap()
            .stackup;
        assert_eq!(read.conductors, table.conductors);
        assert_eq!(read.vias, table.vias);
        assert_eq!(read.reference_temperature_c, Some(25.0));
        assert_eq!(read.conductors[0].tc1_per_k, Some(0.0033));
        assert_eq!(read.vias[0].tc1_per_k, Some(0.0005));
        let (hot, from_table) = (
            read.at_temperature(125.0).unwrap(),
            table.at_temperature(125.0).unwrap(),
        );
        assert_eq!(hot.conductors, from_table.conductors);
        assert_eq!(hot.vias, from_table.vias);
        assert_eq!(hot.conductors[0].sheet_resistance_ohm_per_sq, 0.1 * 1.34);
        assert_eq!(hot.vias[0].resistance_per_cut_ohm, 5.25);
        // A table without them reads without them.
        assert_eq!(
            Stackup::from_structure_file(FILE, &process_table(), Some(4.0))
                .unwrap()
                .stackup
                .reference_temperature_c,
            None
        );
        // One built directly is held to the loaders' rules for them too.
        let nan_reference = Stackup {
            reference_temperature_c: Some(f64::NAN),
            ..process_table()
        };
        assert!(matches!(
            Stackup::from_structure_file(FILE, &nan_reference, Some(4.0)),
            Err(StructureError::ProcessTable(
                StackupError::NonFiniteReferenceTemperature(value)
            )) if value.is_nan()
        ));
        let mut infinite = process_table();
        infinite.conductors[0].tc1_per_k = Some(f64::INFINITY);
        infinite.vias[0].tc2_per_k2 = Some(f64::NEG_INFINITY);
        assert_eq!(
            Stackup::from_structure_file(FILE, &infinite, Some(4.0)),
            Err(StructureError::ProcessTable(StackupError::NonFinite {
                kind: LayerKind::Conductor,
                index: 0,
                field: "tc1",
                value: f64::INFINITY,
            }))
        );
        let error = Stackup::from_structure_file(FILE, &nan_reference, Some(4.0)).unwrap_err();
        assert_eq!(
            error.to_string(),
            "invalid process table: `reference_temperature_c` must be finite, got NaN"
        );
    }

    #[test]
    fn r3_a_table_that_breaks_several_rules_reports_them_in_the_loaders_order() {
        let mut table = process_table();
        table.conductors[1].gds_layer = table.conductors[0].gds_layer;
        table.vias[0].upper = "M9".to_owned();
        table.reference_temperature_c = Some(f64::INFINITY);
        let refusal =
            |table: &Stackup| Stackup::from_structure_file(FILE, table, Some(4.0)).unwrap_err();
        assert!(matches!(
            refusal(&table),
            StructureError::ProcessTable(StackupError::DuplicateGdsLayer { .. })
        ));
        table.conductors[1].gds_layer += 1;
        assert!(matches!(
            refusal(&table),
            StructureError::ProcessTable(StackupError::UnknownConductor { .. })
        ));
        table.vias[0].upper = "M2".to_owned();
        assert_eq!(
            refusal(&table),
            StructureError::ProcessTable(StackupError::NonFiniteReferenceTemperature(
                f64::INFINITY
            ))
        );
    }

    #[test]
    fn r4_conductivity_is_kept_as_written_in_siemens_per_metre() {
        let stackup = ok(FILE).stackup;
        assert_eq!(
            stackup.dielectrics[0].conductivity_s_per_m.to_bits(),
            10.0_f64.to_bits()
        );
        for sigma in [0.0125_f64, 1e-9, 1e4, 1.5e-320] {
            let text = edited(FILE, |document| {
                document["layers"][0]["conductivity_s_m"] = json!(sigma)
            });
            let layer = &ok(&text).stackup.dielectrics[0];
            assert_eq!(
                layer.conductivity_s_per_m.to_bits(),
                sigma.to_bits(),
                "{sigma}"
            );
            assert_eq!(
                (layer.z_bottom_um, layer.thickness_um, layer.epsilon_r),
                (-4.0, 4.0, 11.9)
            );
        }
    }

    #[test]
    fn r4_an_omitted_conductivity_is_zero() {
        let stackup = ok(FILE).stackup;
        assert_eq!(stackup.dielectrics[1].conductivity_s_per_m.to_bits(), 0);
        let without = edited(FILE, |document| {
            document["layers"][0]
                .as_object_mut()
                .unwrap()
                .remove("conductivity_s_m");
        });
        assert_eq!(
            ok(&without).stackup.dielectrics[0],
            slab(-4.0, 4.0, 11.9, 0.0)
        );
        assert!(ok(&without)
            .stackup
            .dielectrics
            .iter()
            .all(|layer| layer.conductivity_s_per_m == 0.0));
        let native = Stackup::from_json(
            r#"{ "dielectrics": [
                  { "z_bottom_um": -4.0, "thickness_um": 4.0, "epsilon_r": 11.9 },
                  { "z_bottom_um": 0.0, "thickness_um": 1.0, "epsilon_r": 3.9 } ],
                "conductors": [], "vias": [] }"#,
        )
        .unwrap();
        assert_eq!(ok(&without).stackup, native);
    }

    #[test]
    fn r5_either_sign_of_an_imaginary_zero_is_a_real_permittivity() {
        let reference = ok(FILE).stackup;
        for im in [0.0, -0.0] {
            let text = edited(FILE, |document| {
                document["layers"][1]["eps_r"] = json!([3.9, im])
            });
            assert_eq!(ok(&text).stackup, reference, "{im}");
        }
        assert_eq!(
            reference.dielectrics[1].epsilon_r.to_bits(),
            3.9_f64.to_bits()
        );
    }

    #[test]
    fn r5_a_non_positive_real_permittivity_is_refused() {
        for re in [0.0, -0.0, -1.0, -3.9] {
            let text = edited(FILE, |document| {
                document["layers"][1]["eps_r"] = json!([re, 0.0])
            });
            layer_error(
                refused(&text),
                "oxide",
                LayerError::RealPermittivityNotPositive(re),
            );
        }
        // With a conductivity beside it, the layer is refused all the same.
        let text = edited(FILE, |document| {
            document["layers"][0]["eps_r"] = json!([0.0, 0.0])
        });
        layer_error(
            refused(&text),
            "silicon",
            LayerError::RealPermittivityNotPositive(0.0),
        );
        assert_eq!(
            refused(&text).to_string(),
            "layer `silicon`: `eps_r` must have a real part > 0, got 0"
        );
    }

    #[test]
    fn r5_a_positive_imaginary_part_is_refused_with_or_without_a_conductivity() {
        // Silicon writes a conductivity and oxide does not.
        for (index, name) in [(0, "silicon"), (1, "oxide")] {
            for im in [f64::MIN_POSITIVE, 1e-9, 0.1, 5.0] {
                let text = edited(FILE, |document| {
                    document["layers"][index]["eps_r"] = json!([3.9, im])
                });
                layer_error(
                    refused(&text),
                    name,
                    LayerError::ImaginaryPermittivityNotPassive(im),
                );
            }
        }
    }

    #[test]
    fn r5_a_negative_imaginary_part_is_a_loss_with_or_without_a_conductivity() {
        let reference = ok(FILE).stackup;
        for index in [0, 1] {
            let re = reference.dielectrics[index].epsilon_r;
            let text = edited(FILE, |document| {
                document["layers"][index]["eps_r"] = json!([re, -0.25 * re])
            });
            let mut expected = reference.clone();
            expected.dielectrics[index].loss_tangent = 0.25;
            assert_eq!(ok(&text).stackup, expected);
        }
        // The real part is checked first.
        layer_error(
            refused(&edited(FILE, |document| {
                document["layers"][1]["eps_r"] = json!([-3.9, -0.1])
            })),
            "oxide",
            LayerError::RealPermittivityNotPositive(-3.9),
        );
    }

    #[test]
    fn r5_a_loss_tangent_that_overflows_is_refused() {
        let text = edited(FILE, |document| {
            document["layers"][1]["eps_r"] = json!([1e-300, -1e300])
        });
        layer_error(
            refused(&text),
            "oxide",
            LayerError::ImaginaryPermittivityNotPassive(-1e300),
        );
    }

    #[test]
    fn r6_material_without_eps_r_is_refused() {
        let text = edited(FILE, |document| {
            let oxide = &mut document["layers"][1];
            oxide["material"] = json!({ "key": "sio2", "phase": "solid" });
            oxide.as_object_mut().unwrap().remove("eps_r");
        });
        layer_error(
            refused(&text),
            "oxide",
            LayerError::MaterialWithoutPermittivity,
        );
        assert_eq!(
            refused(&text).to_string(),
            "layer `oxide`: has a `material` and no `eps_r`, and pex resolves no material"
        );
        // Neither a material nor an eps_r is the file's own refusal.
        let bare = edited(FILE, |document| {
            document["layers"][1]
                .as_object_mut()
                .unwrap()
                .remove("eps_r");
        });
        layer_error(
            refused(&bare),
            "oxide",
            LayerError::NeitherMaterialNorPermittivity,
        );
        assert_eq!(
            refused(&bare).to_string(),
            "layer `oxide`: has neither `material` nor `eps_r`"
        );
    }

    #[test]
    fn r6_material_with_eps_r_and_no_conductivity_is_an_insulator_and_is_named() {
        let material = json!({ "key": "sio2", "phase": "solid" });
        // The silicon writes its conductivity and is not named; the oxide,
        // with a material and no `conductivity_s_m`, is.
        let text = edited(FILE, |document| {
            document["layers"][0]["material"] = material.clone();
            document["layers"][1]["material"] = material.clone();
        });
        let read = ok(&text);
        assert_eq!(read.non_conducting_material_layers, ["oxide"]);
        assert_eq!(
            read.stackup.dielectrics,
            [slab(-4.0, 4.0, 11.9, 10.0), slab(0.0, 1.0, 3.9, 0.0)]
        );
        // Every layer with a material writes its conductivity: none is named.
        let text = edited(FILE, |document| {
            document["layers"][0]["material"] = material.clone();
            document["layers"][1]["material"] = material.clone();
            document["layers"][1]["conductivity_s_m"] = json!(1e-12);
        });
        assert_eq!(
            ok(&text).non_conducting_material_layers,
            Vec::<String>::new()
        );
        // Bottom to top, and only the layers with a material: the nitride
        // conducts and is left out.
        let text = edited(FINITE, |document| {
            document["layers"][0]["material"] = material.clone();
            document["layers"][1]["material"] = material.clone();
            document["layers"][2]["material"] = material.clone();
            document["layers"][2]["conductivity_s_m"] = json!(1.0);
        });
        assert_eq!(
            ok(&text).non_conducting_material_layers,
            ["silicon", "oxide"]
        );
        assert_eq!(
            ok(FINITE).non_conducting_material_layers,
            Vec::<String>::new()
        );
        // A material is read for its keys alone, never for its numbers.
        let text = edited(FILE, |document| {
            document["layers"][1]["material"] = json!({ "key": ["sio2", 3.9], "phase": null });
        });
        let read = ok(&text);
        assert_eq!(read.stackup.dielectrics[1], slab(0.0, 1.0, 3.9, 0.0));
        assert_eq!(read.non_conducting_material_layers, ["oxide"]);
        let text = edited(FILE, |document| {
            document["layers"][1]["material"] = json!({})
        });
        assert_eq!(ok(&text).non_conducting_material_layers, ["oxide"]);
    }

    #[test]
    fn r7_lengths_are_converted_to_micrometres_before_the_heights_are_added_up() {
        // In units of 0.1 µm, 50, 20 and 10 units are 5, 2 and 1 µm.
        let text = r#"{ "format_version": 1, "length_unit_m": 1e-7, "entry_face": "top",
          "layers": [
            { "name": "silicon", "eps_r": [11.9, 0.0], "thickness": 50 },
            { "name": "oxide", "eps_r": [3.9, 0.0], "thickness": 20 },
            { "name": "nitride", "eps_r": [7.0, 0.0], "thickness": 10 }
          ] }"#;
        let stackup = ok(text).stackup;
        for (layer, &(z_bottom_um, thickness_um)) in
            stackup
                .dielectrics
                .iter()
                .zip(&[(0.0, 5.0), (5.0, 2.0), (7.0, 1.0)])
        {
            assert!(
                (layer.z_bottom_um - z_bottom_um).abs() <= 1e-15 * z_bottom_um.max(1.0),
                "{layer:?}"
            );
            assert!(
                (layer.thickness_um - thickness_um).abs() <= 1e-15 * thickness_um,
                "{layer:?}"
            );
        }
        for pair in stackup.dielectrics.windows(2) {
            assert_eq!(
                pair[0].z_bottom_um + pair[0].thickness_um,
                pair[1].z_bottom_um
            );
        }
        abutting(&stackup);
        // The cut-off is the caller's, in micrometres, and is not converted.
        let text = edited(text, |document| {
            document["layers"].as_array_mut().unwrap().remove(0);
            document["layers"][0]
                .as_object_mut()
                .unwrap()
                .remove("thickness");
        });
        let stackup = read(&text, Some(2.5)).unwrap().stackup;
        assert_eq!(stackup.dielectrics[0], slab(-2.5, 2.5, 3.9, 0.0));
        let nitride = &stackup.dielectrics[1];
        assert!(
            (nitride.z_bottom_um - 0.0).abs() <= 1e-15
                && (nitride.thickness_um - 1.0).abs() <= 1e-15,
            "{nitride:?}"
        );
        abutting(&stackup);
    }

    #[test]
    fn r7_a_converted_length_that_is_not_finite_is_refused() {
        // 1e300 units of 1e30 m, on the third layer of `FINITE`.
        let text = edited(FINITE, |document| {
            document["length_unit_m"] = json!(1e30);
            document["layers"][2]["thickness"] = json!(1e300);
        });
        layer_error(
            refused(&text),
            "nitride",
            LayerError::ThicknessConverted {
                written: 1e300,
                micrometres: f64::INFINITY,
            },
        );
        assert_eq!(
            refused(&text).to_string(),
            format!(
                "layer `nitride`: `thickness` {} is inf micrometres once converted by \
                 `length_unit_m`, and must be finite and > 0",
                1e300_f64
            )
        );
        // Thicknesses that are each finite, whose sum is not.
        let text = r#"{ "format_version": 1, "length_unit_m": 1e-6, "entry_face": "top",
          "layers": [
            { "name": "silicon", "eps_r": [11.9, 0.0], "thickness": 1e308 },
            { "name": "oxide", "eps_r": [3.9, 0.0], "thickness": 1e308 }
          ] }"#;
        layer_error(refused(text), "oxide", LayerError::HeightNotFinite);
        assert_eq!(
            refused(text).to_string(),
            "layer `oxide`: its top face is not finite once the thicknesses below it are added up"
        );
        // A thickness that underflows to no micrometres at all: 1e-30 units
        // of 1e-300 m.
        let text = edited(FINITE, |document| {
            document["length_unit_m"] = json!(1e-300);
            document["layers"][2]["thickness"] = json!(1e-30);
        });
        layer_error(
            refused(&text),
            "nitride",
            LayerError::ThicknessConverted {
                written: 1e-30,
                micrometres: 0.0,
            },
        );
    }

    #[test]
    fn r8_anything_but_json_is_refused() {
        for text in [
            "",
            "{",
            "format_version = 1\n",
            "structure file",
            "1",
            "null",
            r#"["layers"]"#,
        ] {
            let error = refused(text);
            assert!(
                matches!(&error, StructureError::Parse { .. }),
                "{text:?}: {error}"
            );
            assert!(
                error.to_string().starts_with("invalid structure file: "),
                "{text:?}: {error}"
            );
        }
    }

    #[test]
    fn r8_versions_other_than_the_integer_1_are_refused() {
        let missing = edited(FILE, |document| {
            document.as_object_mut().unwrap().remove("format_version");
        });
        assert_eq!(
            refused(&missing),
            StructureError::Version(FormatVersion::Missing)
        );
        for (written, expected) in [
            (json!(2), FormatVersion::Integer(2)),
            (json!(0), FormatVersion::Integer(0)),
            (json!(-1), FormatVersion::Integer(-1)),
            (json!(1.0), FormatVersion::Fractional(1.0)),
            (json!(1e0), FormatVersion::Fractional(1.0)),
            (json!(1.5), FormatVersion::Fractional(1.5)),
            (json!("1"), FormatVersion::NotANumber),
            (json!(null), FormatVersion::NotANumber),
            (json!(true), FormatVersion::NotANumber),
            (json!([1]), FormatVersion::NotANumber),
        ] {
            let text = edited(FILE, |document| {
                document["format_version"] = written.clone()
            });
            assert_eq!(
                refused(&text),
                StructureError::Version(expected),
                "{written}"
            );
        }
        assert_eq!(
            refused(&edited(FILE, |document| document["format_version"] = json!(2))).to_string(),
            "`format_version` is 2; this reader reads the integer 1"
        );
        assert_eq!(
            refused(&missing).to_string(),
            "`format_version` is missing; this reader reads the integer 1"
        );
        // Before anything else in the document.
        let text = edited(FILE, |document| {
            document["format_version"] = json!(2);
            document["conductors"] = json!([]);
        });
        assert_eq!(
            refused(&text),
            StructureError::Version(FormatVersion::Integer(2))
        );
    }

    #[test]
    fn r8_unknown_keys_are_refused_at_every_level_and_name_the_layer() {
        let top = edited(FILE, |document| document["comment"] = json!("generated"));
        assert_eq!(
            refused(&top),
            StructureError::UnknownKey("comment".to_owned())
        );
        assert_eq!(
            refused(&top).to_string(),
            "unknown key `comment` at the top level"
        );
        let layer = edited(FILE, |document| {
            document["layers"][1]["refractive_index"] = json!(1.45)
        });
        layer_error(
            refused(&layer),
            "oxide",
            LayerError::UnknownKey("refractive_index".to_owned()),
        );
        assert_eq!(
            refused(&layer).to_string(),
            "layer `oxide`: unknown key `refractive_index`"
        );
        let inside = edited(FILE, |document| {
            document["layers"][0]["material"] =
                json!({ "key": "si", "phase": "solid", "band_gap": 1.12 });
        });
        layer_error(
            refused(&inside),
            "silicon",
            LayerError::UnknownMaterialKey("band_gap".to_owned()),
        );
        assert_eq!(
            refused(&inside).to_string(),
            "layer `silicon`: unknown key `band_gap` in `material`"
        );
        // A key of one level is unknown at another.
        layer_error(
            refused(&edited(FILE, |document| {
                document["layers"][1]["format_version"] = json!(1)
            })),
            "oxide",
            LayerError::UnknownKey("format_version".to_owned()),
        );
        layer_error(
            refused(&edited(FILE, |document| {
                document["layers"][1]["material"] = json!({ "thickness": 1.0 })
            })),
            "oxide",
            LayerError::UnknownMaterialKey("thickness".to_owned()),
        );
    }

    #[test]
    fn r8_the_metadata_keys_are_accepted_and_not_read() {
        let text = edited(FILE, |document| {
            document["lateral_extent"] = json!([-1.5, 1.5, "anything"]);
            document["lattice_constant"] = json!(null);
            document["doping"] = json!([{ "region": [0, 0, 1, 1], "dose": "heavy", "?": 1 }]);
        });
        assert_eq!(ok(&text), ok(FILE));
        let only_version_and_layers = r#"{ "format_version": 1, "length_unit_m": 1e-6,
          "entry_face": "top", "doping": {} , "layers": [
            { "name": "oxide", "eps_r": [3.9, 0.0], "thickness": 1.0 } ] }"#;
        assert_eq!(ok(only_version_and_layers).stackup.dielectrics.len(), 1);
    }

    #[test]
    fn r8_the_entry_face_is_required_and_top_or_bottom() {
        let missing = edited(FILE, |document| {
            document.as_object_mut().unwrap().remove("entry_face");
        });
        assert_eq!(refused(&missing), StructureError::EntryFace(None));
        assert_eq!(refused(&missing).to_string(), "`entry_face` is missing");
        for face in ["side", "Top", "", "top "] {
            let text = edited(FILE, |document| document["entry_face"] = json!(face));
            assert_eq!(
                refused(&text),
                StructureError::EntryFace(Some(face.to_owned())),
                "{face:?}"
            );
        }
        assert_eq!(
            refused(&edited(FILE, |document| document["entry_face"] = json!("side"))).to_string(),
            "`entry_face` must be `top` or `bottom`, got `side`"
        );
        // pex has no entry surface: `bottom` with an open layer is read.
        for face in ["top", "bottom"] {
            let text = edited(FILE, |document| document["entry_face"] = json!(face));
            assert_eq!(ok(&text).stackup, ok(FILE).stackup);
        }
        assert!(matches!(
            refused(&edited(FILE, |document| document["entry_face"] = json!(0))),
            StructureError::Parse { .. }
        ));
    }

    #[test]
    fn r8_the_length_unit_is_required_finite_and_positive() {
        let missing = edited(FILE, |document| {
            document.as_object_mut().unwrap().remove("length_unit_m");
        });
        assert_eq!(refused(&missing), StructureError::LengthUnit(None));
        for unit in [0.0, -0.0, -1e-6] {
            let text = edited(FILE, |document| document["length_unit_m"] = json!(unit));
            assert_eq!(
                refused(&text),
                StructureError::LengthUnit(Some(unit)),
                "{unit}"
            );
        }
        assert_eq!(
            refused(&edited(FILE, |document| document["length_unit_m"] = json!(0.0))).to_string(),
            "`length_unit_m` must be finite and > 0, got 0"
        );
        assert!(matches!(
            refused(&edited(FILE, |document| document["length_unit_m"] = json!("um"))),
            StructureError::Parse { .. }
        ));
        assert_eq!(
            refused(&edited(FILE, |document| document["length_unit_m"] = json!("um"))).to_string(),
            r#"invalid structure file: `length_unit_m` must be a number, got "um""#
        );
    }

    #[test]
    fn r8_layers_are_required_not_empty_and_objects() {
        let missing = edited(FILE, |document| {
            document.as_object_mut().unwrap().remove("layers");
        });
        assert_eq!(refused(&missing), StructureError::NoLayers);
        assert_eq!(
            refused(&missing).to_string(),
            "`layers` is missing or empty"
        );
        for text in [
            edited(FILE, |document| document["layers"] = json!({})),
            edited(FILE, |document| document["layers"] = json!("silicon")),
            edited(FILE, |document| document["layers"] = json!([1])),
            edited(FILE, |document| document["layers"] = json!(["silicon"])),
            edited(FILE, |document| document["layers"] = json!([null])),
        ] {
            let error = refused(&text);
            assert!(
                matches!(&error, StructureError::Parse { .. }),
                "{text}: {error}"
            );
        }
        assert_eq!(
            refused(&edited(FILE, |document| document["layers"] = json!([]))),
            StructureError::NoLayers
        );
        assert_eq!(
            refused(&edited(FILE, |document| document["layers"] =
                json!([1, { "name": "oxide" }])))
            .to_string(),
            "invalid structure file: layers[0] must be an object, got 1"
        );
    }

    #[test]
    fn r8_thickness_is_required_on_every_layer_but_the_first() {
        let text = edited(FILE, |document| {
            document["layers"][1]
                .as_object_mut()
                .unwrap()
                .remove("thickness");
        });
        layer_error(refused(&text), "oxide", LayerError::MissingThickness);
        assert_eq!(
            refused(&text).to_string(),
            "layer `oxide`: `thickness` is missing; only the first layer may leave it out"
        );
        let text = edited(FINITE, |document| {
            document["layers"][2]
                .as_object_mut()
                .unwrap()
                .remove("thickness");
        });
        layer_error(refused(&text), "nitride", LayerError::MissingThickness);
        // The first may leave it out: the open bottom layer of R2.
        assert_eq!(ok(FILE).stackup.dielectrics[0].thickness_um, 4.0);
        // A null is not a number.
        assert!(matches!(
            refused(&edited(FILE, |document| document["layers"][1]
                ["thickness"] = json!(null))),
            StructureError::Parse { .. }
        ));
    }

    #[test]
    fn r8_thickness_and_conductivity_must_be_positive() {
        for written in [0.0, -0.0, -1.0, -1e-300] {
            let text = edited(FILE, |document| {
                document["layers"][1]["thickness"] = json!(written)
            });
            layer_error(
                refused(&text),
                "oxide",
                LayerError::ThicknessNotPositive(written),
            );
        }
        assert_eq!(
            refused(&edited(FILE, |document| document["layers"][1]
                ["thickness"] = json!(0.0)))
            .to_string(),
            "layer `oxide`: `thickness` must be > 0, got 0"
        );
        for written in [0.0, -0.0, -1e-300, -10.0] {
            let text = edited(FILE, |document| {
                document["layers"][0]["conductivity_s_m"] = json!(written)
            });
            layer_error(
                refused(&text),
                "silicon",
                LayerError::ConductivityNotPositive(written),
            );
        }
        assert_eq!(
            refused(&edited(FILE, |document| document["layers"][0]
                ["conductivity_s_m"] =
                json!(0.0)))
            .to_string(),
            "layer `silicon`: `conductivity_s_m` must be > 0, got 0; leave it out where there is \
             no conduction"
        );
        for (key, expected) in [("thickness", "a number"), ("conductivity_s_m", "a number")] {
            let text = edited(FILE, |document| document["layers"][1][key] = json!("1"));
            assert_eq!(
                refused(&text).to_string(),
                format!(
                    "invalid structure file: layer `oxide`: `{key}` must be {expected}, got \"1\""
                )
            );
        }
    }

    #[test]
    fn r8_names_are_required_well_formed_and_distinct() {
        let missing = edited(FILE, |document| {
            document["layers"][1]
                .as_object_mut()
                .unwrap()
                .remove("name");
        });
        assert_eq!(
            refused(&missing),
            StructureError::LayerName {
                index: 1,
                name: None
            }
        );
        assert_eq!(
            refused(&missing).to_string(),
            "layers[1]: `name` is missing"
        );
        for name in ["", "sil icon", "Si/O", "é", "oxide\n", "a:b"] {
            let text = edited(FILE, |document| document["layers"][1]["name"] = json!(name));
            assert_eq!(
                refused(&text),
                StructureError::LayerName {
                    index: 1,
                    name: Some(name.to_owned())
                },
                "{name:?}"
            );
            assert_eq!(
                refused(&text).to_string(),
                format!(
                    "layers[1]: `name` must be a non-empty string of [A-Za-z0-9_.-], got `{name}`"
                ),
                "{name:?}"
            );
        }
        let twice = edited(FILE, |document| {
            document["layers"][1]["name"] = json!("silicon")
        });
        assert_eq!(
            refused(&twice),
            StructureError::DuplicateLayerName {
                name: "silicon".to_owned(),
                first: 0,
                second: 1
            }
        );
        assert_eq!(
            refused(&twice).to_string(),
            "layers[0] and layers[1] share the name `silicon`"
        );
        assert!(matches!(
            refused(&edited(FILE, |document| document["layers"][1]["name"] = json!(2))),
            StructureError::Parse { .. }
        ));
        let text = edited(FINITE, |document| {
            document["layers"][0]["name"] = json!("Si_1.2-a");
            document["layers"][1]["name"] = json!("0");
            document["layers"][2]["name"] = json!("...");
        });
        assert_eq!(
            ok(&text).non_conducting_material_layers,
            Vec::<String>::new()
        );
        assert_eq!(ok(&text).stackup.dielectrics.len(), 3);
    }

    #[test]
    fn r8_eps_r_must_be_two_numbers() {
        for written in [
            json!([3.9]),
            json!([3.9, 0.0, 0.0]),
            json!(3.9),
            json!("3.9"),
            json!([3.9, "0"]),
            json!([null, 0.0]),
            json!({ "re": 3.9, "im": 0.0 }),
            json!(null),
        ] {
            let text = edited(FILE, |document| {
                document["layers"][1]["eps_r"] = written.clone()
            });
            let error = refused(&text);
            assert!(
                matches!(&error, StructureError::Parse { .. }),
                "{written}: {error}"
            );
        }
        assert_eq!(
            refused(&edited(FILE, |document| document["layers"][1]["eps_r"] = json!([3.9]))).to_string(),
            "invalid structure file: layer `oxide`: `eps_r` must be two numbers, `[re, im]`, got [3.9]"
        );
        // Integers are numbers.
        let text = edited(FILE, |document| {
            document["layers"][1]["eps_r"] = json!([4, -0])
        });
        assert_eq!(ok(&text).stackup.dielectrics[1].epsilon_r, 4.0);
    }

    #[test]
    fn r8_material_must_be_an_object() {
        for written in [json!("sio2"), json!(null), json!(["sio2"]), json!(3.9)] {
            let text = edited(FILE, |document| {
                document["layers"][1]["material"] = written.clone()
            });
            let error = refused(&text);
            assert!(
                matches!(&error, StructureError::Parse { .. }),
                "{written}: {error}"
            );
        }
        assert_eq!(
            refused(&edited(FILE, |document| document["layers"][1]
                ["material"] = json!("sio2")))
            .to_string(),
            r#"invalid structure file: layer `oxide`: `material` must be an object, got "sio2""#
        );
    }
}
