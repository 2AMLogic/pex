//! Process corners: one stackup, and a file of its own that names the
//! corners and says what each changes.
//!
//! A corner file is TOML or JSON. It holds an array `corners`; each corner
//! has a `name` and up to three arrays, `conductors`, `vias` and
//! `dielectrics`, of the layers it changes. A layer it does not name is as
//! the stackup writes it, and a corner that names none is the nominal one.
//!
//! | array | refers to a layer by | quantity: replace, or adjust |
//! |---|---|---|
//! | `conductors` | `layer`, the conductor's name | `thickness_um`, `thickness_scale` |
//! | | | `sheet_resistance_ohm_per_sq`, `sheet_resistance_scale` |
//! | | | `etch_bias_um`, `etch_bias_delta_um` |
//! | `vias` | `lower` and `upper`, as the stackup writes them | `resistance_per_cut_ohm`, `resistance_per_cut_scale` |
//! | | | `cut_width_um`, `cut_width_scale` |
//! | `dielectrics` | `index`, its position in the stackup's `dielectrics`, from 0 | `thickness_um`, `thickness_scale` |
//! | | | `epsilon_r`, `epsilon_r_scale` |
//! | | | `conductivity_s_per_m`, `conductivity_scale` |
//! | | | `loss_tangent`, `loss_tangent_scale` |
//!
//! A dielectric has no name, so it is referred to by its position in the
//! document, the `dielectrics[i]` of a [`StackupError`](super::StackupError);
//! the positions of a stack read from a
//! [structure file](crate::stackup::structure) are bottom to top. A via has
//! no name either; when two entries of `vias` join the same pair, a corner
//! cannot tell them apart and is refused.
//!
//! Each quantity is replaced or adjusted, never both. A `_scale` multiplies
//! the stackup's value; `etch_bias_delta_um` is added to it, as a bias may be
//! zero or of either sign. Every number a corner writes, and every value it
//! gives a layer, must be finite, and:
//!
//! * an etch bias may have either sign or be zero, and its delta either sign
//!   but not zero;
//! * a conductivity and a loss tangent must be `>= 0`;
//! * every other quantity, and every scale, must be `> 0`.
//!
//! A scale of 1 is valid, and a conductivity or a loss tangent of zero stays
//! zero under any scale: only a replacement makes a lossless slab lossy.
//!
//! A name is one or more of `A-Z a-z 0-9 _ . -`, and no two corners share
//! one. A key the file does not list, an entry that writes no quantity and a
//! layer written twice in one corner are refused: nothing in a corner file
//! is silently ignored.
//!
//! ```
//! use pex::stackup::corner::Corners;
//! use pex::stackup::Stackup;
//!
//! let stackup = Stackup::from_toml(r#"
//! vias = []
//!
//! [[dielectrics]]
//! z_bottom_um = 0.0
//! thickness_um = 0.5
//! epsilon_r = 4.0
//!
//! [[dielectrics]]
//! z_bottom_um = 0.5
//! thickness_um = 1.0
//! epsilon_r = 3.0
//!
//! [[conductors]]
//! name = "M1"
//! gds_layer = 68
//! gds_datatype = 20
//! z_bottom_um = 0.5
//! thickness_um = 0.3
//! sheet_resistance_ohm_per_sq = 0.1
//! etch_bias_um = 0.0
//! "#).unwrap();
//! let corners = Corners::from_toml(r#"
//! [[corners]]
//! name = "cworst"
//!
//! [[corners.dielectrics]]
//! index = 0
//! thickness_um = 0.4
//! epsilon_r_scale = 1.05
//!
//! [[corners.conductors]]
//! layer = "M1"
//! thickness_scale = 1.1
//! sheet_resistance_scale = 0.9
//! "#).unwrap();
//! let worst = corners.get("cworst").unwrap().apply(&stackup).unwrap();
//! // The first slab is 0.1 µm thinner, so what is above it moves down.
//! assert_eq!(worst.dielectrics[1].z_bottom_um, 0.4);
//! assert_eq!(worst.conductors[0].z_bottom_um, 0.4);
//! assert!((worst.conductors[0].thickness_um - 0.33).abs() < 1e-15);
//! assert!((worst.dielectrics[0].epsilon_r - 4.2).abs() < 1e-15);
//! ```
//!
//! # The movement rule
//!
//! Every height of a stackup is absolute, so a changed thickness has to say
//! what moves.
//!
//! **A dielectric's thickness moves the height axis.** A slab of bottom `b`
//! and thickness `t` that a corner makes `t'` thick takes every height `z`
//! to
//!
//! ```text
//! z' = z + (t' − t) · clamp((z − b) / t, 0, 1)
//! ```
//!
//! and the changes of several slabs add. So a height at or below the slab's
//! bottom face stays, one inside the slab keeps its fraction of the slab,
//! and one at or above its top face moves by `t' − t`. This moves the bottom
//! of every slab and of every conductor; a contiguous stack stays
//! contiguous, and a gap between slabs keeps its height. Faces that meet
//! within rounding precision share one height as they move. A slab takes the
//! thickness the corner gives it. A conductor keeps its own thickness, even
//! one inside a slab that is stretched: it changes only when the corner
//! names the conductor. Slabs that overlap have no such rule, and a corner
//! that changes a dielectric thickness over them is refused.
//!
//! **A conductor's thickness moves nothing.** A conductor keeps its bottom
//! face and grows or shrinks upward, into the dielectric over it, whose
//! heights are those of the dielectric stack: a planarised stack, where a
//! thicker wire leaves less dielectric to the layer above. Where a slab is
//! as thick as a conductor and is to stay so, the corner changes both. As the
//! loaders, this keeps no rule between conductors and slabs: a conductor
//! made thick enough to reach the one above is not refused.
//!
//! # Lateral dimensions
//!
//! **An etch bias moves edges, not heights.** The corner's bias is that of
//! [`ConductorLayer::etch_bias_um`](super::ConductorLayer::etch_bias_um),
//! and as there it must be a whole number of the layout's database units,
//! which the extraction checks and the corner, which knows no layout, does
//! not. A sheet resistance is not changed with it.
//!
//! **A cut width is the footprint alone.** It does not change the resistance
//! per cut: a corner that varies both writes both. The corner is applied
//! before a GDSII or OASIS stream is read, and the reader takes a cut only
//! when it is drawn at the cut width of the stackup, so a stream is to draw
//! its cuts at the width of the corner.
//!
//! # Loss
//!
//! A slab's loss is its `loss_tangent`, `tan δ`, also where the stack
//! document wrote `epsilon_r_loss`. The loss part of the permittivity is
//! `ε'' = epsilon_r · tan δ` with both factors at the corner: one that
//! changes `epsilon_r` alone keeps `tan δ` and scales `ε''` with it.
//!
//! # Temperature
//!
//! The corner comes first. A sheet resistance or a resistance per cut that a
//! corner replaces or scales is a value at the stackup's
//! `reference_temperature_c`, and
//! [`Stackup::at_temperature`](crate::stackup::Stackup::at_temperature)
//! scales the corner's value by the coefficients of its layer, which a
//! corner does not change.
//!
//! # What a corner does not reach
//!
//! A corner changes the stackup alone. A dielectric given to a solve from
//! elsewhere, a homogeneous permittivity, the permittivity of the half
//! space over a stratified stack or of an open backside, is not changed. The
//! `pex` command therefore refuses, under `--epsilon-r`, a corner with a
//! `dielectrics` entry: the run reads no slab, so its permittivity would be
//! ignored, and its thickness would move conductors against a ground plane
//! placed on the command line.

use std::collections::HashSet;
use std::fmt;

use serde::Deserialize;

use super::{Stackup, StackupFormat, Table};

/// The corners of a corner file, in document order.
#[derive(Debug, Clone, PartialEq)]
pub struct Corners {
    corners: Vec<Corner>,
}

/// One corner: what it changes of a stackup.
#[derive(Debug, Clone, PartialEq)]
pub struct Corner {
    name: String,
    conductors: Vec<ConductorChange>,
    vias: Vec<ViaChange>,
    dielectrics: Vec<DielectricChange>,
}

/// A new value of one quantity.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Change {
    Replace(f64),
    Scale(f64),
    Add(f64),
}

impl Change {
    fn of(self, value: f64) -> f64 {
        match self {
            Change::Replace(new) => new,
            Change::Scale(factor) => value * factor,
            Change::Add(delta) => value + delta,
        }
    }
}

/// The finite numbers a key or a quantity may take.
#[derive(Clone, Copy)]
enum Range {
    Any,
    NonZero,
    NonNegative,
    Positive,
}

impl Range {
    fn holds(self, value: f64) -> bool {
        value.is_finite()
            && match self {
                Range::Any => true,
                Range::NonZero => value != 0.0,
                Range::NonNegative => value >= 0.0,
                Range::Positive => value > 0.0,
            }
    }

    fn rule(self) -> &'static str {
        match self {
            Range::Any => "finite",
            Range::NonZero => "finite and not zero",
            Range::NonNegative => "finite and >= 0",
            Range::Positive => "finite and > 0",
        }
    }
}

/// A quantity of a layer and the two keys that change it.
struct Quantity {
    /// The key that replaces it, which is also its name in the stackup.
    replace: &'static str,
    /// What the quantity may be.
    range: Range,
    /// The key that adjusts it.
    adjust: &'static str,
    /// What the adjustment may be.
    adjust_range: Range,
    /// The change an adjustment makes.
    adjusted: fn(f64) -> Change,
}

impl Quantity {
    const fn scaled(replace: &'static str, range: Range, adjust: &'static str) -> Self {
        Self {
            replace,
            range,
            adjust,
            adjust_range: Range::Positive,
            adjusted: Change::Scale,
        }
    }
}

const THICKNESS: Quantity = Quantity::scaled("thickness_um", Range::Positive, "thickness_scale");
const SHEET_RESISTANCE: Quantity = Quantity::scaled(
    "sheet_resistance_ohm_per_sq",
    Range::Positive,
    "sheet_resistance_scale",
);
const ETCH_BIAS: Quantity = Quantity {
    replace: "etch_bias_um",
    range: Range::Any,
    adjust: "etch_bias_delta_um",
    adjust_range: Range::NonZero,
    adjusted: Change::Add,
};
const CUT_RESISTANCE: Quantity = Quantity::scaled(
    "resistance_per_cut_ohm",
    Range::Positive,
    "resistance_per_cut_scale",
);
const CUT_WIDTH: Quantity = Quantity::scaled("cut_width_um", Range::Positive, "cut_width_scale");
const EPSILON_R: Quantity = Quantity::scaled("epsilon_r", Range::Positive, "epsilon_r_scale");
const CONDUCTIVITY: Quantity = Quantity::scaled(
    "conductivity_s_per_m",
    Range::NonNegative,
    "conductivity_scale",
);
const LOSS_TANGENT: Quantity =
    Quantity::scaled("loss_tangent", Range::NonNegative, "loss_tangent_scale");

#[derive(Debug, Clone, PartialEq)]
struct ConductorChange {
    layer: String,
    thickness: Option<Change>,
    sheet_resistance: Option<Change>,
    etch_bias: Option<Change>,
}

#[derive(Debug, Clone, PartialEq)]
struct ViaChange {
    lower: String,
    upper: String,
    resistance: Option<Change>,
    cut_width: Option<Change>,
}

#[derive(Debug, Clone, PartialEq)]
struct DielectricChange {
    index: usize,
    thickness: Option<Change>,
    epsilon_r: Option<Change>,
    conductivity: Option<Change>,
    loss_tangent: Option<Change>,
}

/// A slab's faces in the nominal and corner stackups, in micrometres.
struct SlabMove {
    index: usize,
    bottom: f64,
    top: f64,
    thickness: f64,
    moved_bottom: f64,
    moved_top: f64,
    moved_thickness: f64,
    shift_above: f64,
}

fn translate(z: f64, shift: f64) -> f64 {
    if shift == 0.0 {
        z
    } else {
        z + shift
    }
}

impl SlabMove {
    /// Maps a height at or above this slab's bottom.
    fn height(&self, z: f64) -> f64 {
        if z == self.bottom {
            return self.moved_bottom;
        }
        if z == self.top {
            return self.moved_top;
        }
        if z > self.top {
            return translate(z, self.shift_above);
        }
        let depth = z - self.bottom;
        if self.thickness == self.moved_thickness {
            if self.bottom == self.moved_bottom {
                return z;
            }
            self.moved_bottom + depth
        } else {
            self.moved_bottom + (depth / self.thickness).clamp(0.0, 1.0) * self.moved_thickness
        }
    }
}

/// Why a corner file, or a corner applied to a stackup, was refused. A
/// `layer` is written as `conductor layer `M1``, `via layer `M1-M2`` or
/// `dielectrics[0]`.
#[derive(Debug, Clone, PartialEq)]
pub enum CornerError {
    /// The text is not a well-formed corner file.
    Parse {
        /// The serialization that was being read.
        format: StackupFormat,
        /// The parser's own diagnosis.
        message: String,
    },
    /// A corner's name is empty or leaves `A-Z a-z 0-9 _ . -`.
    InvalidName(String),
    /// Two corners share a name.
    DuplicateCorner(String),
    /// No corner has the name asked for.
    UnknownCorner {
        /// The name asked for.
        name: String,
        /// The names of the file, in document order.
        known: Vec<String>,
    },
    /// An override is present but its value is not a number.
    NonNumeric {
        /// The corner.
        corner: String,
        /// The layer.
        layer: String,
        /// The key written.
        field: &'static str,
    },
    /// A written number, or the value a corner gives a layer, is not finite
    /// or is outside the range of its key.
    Value {
        /// The corner.
        corner: String,
        /// The layer.
        layer: String,
        /// The key written, or the quantity of the stackup.
        field: &'static str,
        /// The offending value.
        value: f64,
        /// What the value must be, as in `finite and > 0`.
        rule: &'static str,
    },
    /// An entry both replaces and adjusts one quantity.
    ReplaceAndScale {
        /// The corner.
        corner: String,
        /// The layer.
        layer: String,
        /// The key that replaces.
        replace: &'static str,
        /// The key that scales, or `etch_bias_delta_um`.
        scale: &'static str,
    },
    /// An entry changes nothing.
    NoChange {
        /// The corner.
        corner: String,
        /// The layer.
        layer: String,
    },
    /// A corner writes one layer twice.
    DuplicateLayer {
        /// The corner.
        corner: String,
        /// The layer.
        layer: String,
    },
    /// The stackup has no such layer.
    UnknownLayer {
        /// The corner.
        corner: String,
        /// The layer.
        layer: String,
    },
    /// The stackup has more than one via layer between the pair.
    AmbiguousVia {
        /// The corner.
        corner: String,
        /// The layer.
        layer: String,
    },
    /// The corner changes a dielectric thickness and two slabs overlap.
    OverlappingSlabs {
        /// The corner.
        corner: String,
        /// The slab below, by position in `dielectrics`.
        lower: usize,
        /// The slab above.
        upper: usize,
    },
    /// The corner moves a layer to a height that is not finite.
    Height {
        /// The corner.
        corner: String,
        /// The layer.
        layer: String,
    },
}

impl fmt::Display for CornerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Parse { format, message } => write!(f, "invalid {format} corner file: {message}"),
            Self::InvalidName(name) => write!(
                f,
                "a corner name is one or more of `A-Z a-z 0-9 _ . -`, got {name:?}"
            ),
            Self::DuplicateCorner(name) => write!(f, "two corners are named `{name}`"),
            Self::UnknownCorner { name, known } => write!(
                f,
                "no corner is named {name:?}; the file has: {}",
                known.join(", ")
            ),
            Self::NonNumeric {
                corner,
                layer,
                field,
            } => write!(f, "corner `{corner}`, {layer}: `{field}` must be a number"),
            Self::Value {
                corner,
                layer,
                field,
                value,
                rule,
            } => write!(
                f,
                "corner `{corner}`, {layer}: `{field}` must be {rule}, got {value}"
            ),
            Self::ReplaceAndScale {
                corner,
                layer,
                replace,
                scale,
            } => write!(
                f,
                "corner `{corner}`, {layer}: `{replace}` and `{scale}` are both given; write one"
            ),
            Self::NoChange { corner, layer } => {
                write!(f, "corner `{corner}`, {layer}: the entry changes nothing")
            }
            Self::DuplicateLayer { corner, layer } => {
                write!(f, "corner `{corner}` writes {layer} twice")
            }
            Self::UnknownLayer { corner, layer } => {
                write!(f, "corner `{corner}`: the stackup has no {layer}")
            }
            Self::AmbiguousVia { corner, layer } => write!(
                f,
                "corner `{corner}`: the stackup has more than one {layer}, which a corner \
                 cannot tell apart"
            ),
            Self::OverlappingSlabs {
                corner,
                lower,
                upper,
            } => write!(
                f,
                "corner `{corner}` changes a dielectric thickness and dielectrics[{lower}] and \
                 dielectrics[{upper}] overlap"
            ),
            Self::Height { corner, layer } => write!(
                f,
                "corner `{corner}`, {layer}: its height would not be finite"
            ),
        }
    }
}

impl std::error::Error for CornerError {}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawCorners {
    corners: Vec<Table<RawCorner>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawCorner {
    name: String,
    #[serde(default)]
    conductors: Vec<Table<RawConductorChange>>,
    #[serde(default)]
    vias: Vec<Table<RawViaChange>>,
    #[serde(default)]
    dielectrics: Vec<Table<RawDielectricChange>>,
}

/// Keeps a present nonnumeric value until the corner and layer are known.
#[derive(Default, Deserialize)]
#[serde(untagged)]
enum RawNumber {
    #[default]
    #[serde(skip_deserializing)]
    Missing,
    Number(f64),
    Invalid(serde::de::IgnoredAny),
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawConductorChange {
    layer: String,
    #[serde(default)]
    thickness_um: RawNumber,
    #[serde(default)]
    thickness_scale: RawNumber,
    #[serde(default)]
    sheet_resistance_ohm_per_sq: RawNumber,
    #[serde(default)]
    sheet_resistance_scale: RawNumber,
    #[serde(default)]
    etch_bias_um: RawNumber,
    #[serde(default)]
    etch_bias_delta_um: RawNumber,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawViaChange {
    lower: String,
    upper: String,
    #[serde(default)]
    resistance_per_cut_ohm: RawNumber,
    #[serde(default)]
    resistance_per_cut_scale: RawNumber,
    #[serde(default)]
    cut_width_um: RawNumber,
    #[serde(default)]
    cut_width_scale: RawNumber,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawDielectricChange {
    index: usize,
    #[serde(default)]
    thickness_um: RawNumber,
    #[serde(default)]
    thickness_scale: RawNumber,
    #[serde(default)]
    epsilon_r: RawNumber,
    #[serde(default)]
    epsilon_r_scale: RawNumber,
    #[serde(default)]
    conductivity_s_per_m: RawNumber,
    #[serde(default)]
    conductivity_scale: RawNumber,
    #[serde(default)]
    loss_tangent: RawNumber,
    #[serde(default)]
    loss_tangent_scale: RawNumber,
}

impl Corners {
    /// Loads a corner file from TOML.
    ///
    /// # Errors
    ///
    /// A [`CornerError`] for a malformed document or a broken rule.
    pub fn from_toml(text: &str) -> Result<Self, CornerError> {
        let Table(raw): Table<RawCorners> =
            toml::from_str(text).map_err(|error| CornerError::Parse {
                format: StackupFormat::Toml,
                message: error.to_string(),
            })?;
        Self::checked(raw)
    }

    /// Loads a corner file from JSON.
    ///
    /// # Errors
    ///
    /// A [`CornerError`] for a malformed document or a broken rule.
    pub fn from_json(text: &str) -> Result<Self, CornerError> {
        let Table(raw): Table<RawCorners> =
            serde_json::from_str(text).map_err(|error| CornerError::Parse {
                format: StackupFormat::Json,
                message: error.to_string(),
            })?;
        Self::checked(raw)
    }

    /// The corner called `name`.
    ///
    /// # Errors
    ///
    /// [`CornerError::UnknownCorner`], listing the names there are.
    pub fn get(&self, name: &str) -> Result<&Corner, CornerError> {
        self.corners
            .iter()
            .find(|corner| corner.name == name)
            .ok_or_else(|| CornerError::UnknownCorner {
                name: name.to_owned(),
                known: self.corners.iter().map(|c| c.name.clone()).collect(),
            })
    }

    fn checked(raw: RawCorners) -> Result<Self, CornerError> {
        let mut names = HashSet::new();
        let corners = raw
            .corners
            .into_iter()
            .map(|Table(raw)| {
                let corner = Corner::checked(raw)?;
                if !names.insert(corner.name.clone()) {
                    return Err(CornerError::DuplicateCorner(corner.name));
                }
                Ok(corner)
            })
            .collect::<Result<_, _>>()?;
        Ok(Self { corners })
    }
}

/// The entry of one layer being checked: what names it in a message.
struct Entry<'a> {
    corner: &'a str,
    layer: String,
}

impl Entry<'_> {
    /// The change of `quantity`, written as `new` or as `adjustment`.
    fn change(
        &self,
        quantity: &Quantity,
        new: RawNumber,
        adjustment: RawNumber,
    ) -> Result<Option<Change>, CornerError> {
        let number = |field, raw| match raw {
            RawNumber::Missing => Ok(None),
            RawNumber::Number(value) => Ok(Some(value)),
            RawNumber::Invalid(_) => Err(CornerError::NonNumeric {
                corner: self.corner.to_owned(),
                layer: self.layer.clone(),
                field,
            }),
        };
        let &Quantity {
            replace, adjust, ..
        } = quantity;
        match (number(replace, new)?, number(adjust, adjustment)?) {
            (None, None) => Ok(None),
            (Some(new), None) => self
                .checked(replace, quantity.range, new)
                // A written `-0.0` is plain zero.
                .map(|new| Some(Change::Replace(new + 0.0))),
            (None, Some(by)) => self
                .checked(adjust, quantity.adjust_range, by)
                .map(|by| Some((quantity.adjusted)(by))),
            (Some(_), Some(_)) => Err(CornerError::ReplaceAndScale {
                corner: self.corner.to_owned(),
                layer: self.layer.clone(),
                replace,
                scale: adjust,
            }),
        }
    }

    /// Makes `change` to `value`, the `quantity` of the layer, which must
    /// stay in its range. Without one the value is not touched.
    fn apply(
        &self,
        quantity: &Quantity,
        change: Option<Change>,
        value: &mut f64,
    ) -> Result<(), CornerError> {
        if let Some(change) = change {
            *value = self.checked(quantity.replace, quantity.range, change.of(*value))?;
        }
        Ok(())
    }

    fn checked(&self, field: &'static str, range: Range, value: f64) -> Result<f64, CornerError> {
        if range.holds(value) {
            Ok(value)
        } else {
            Err(CornerError::Value {
                corner: self.corner.to_owned(),
                layer: self.layer.clone(),
                field,
                value,
                rule: range.rule(),
            })
        }
    }

    /// Refuses an entry that changes nothing and a layer met before.
    fn accept(&self, changes: bool, seen: &mut HashSet<String>) -> Result<(), CornerError> {
        let (corner, layer) = (self.corner.to_owned(), self.layer.clone());
        if !changes {
            return Err(CornerError::NoChange { corner, layer });
        }
        if !seen.insert(layer.clone()) {
            return Err(CornerError::DuplicateLayer { corner, layer });
        }
        Ok(())
    }
}

fn conductor_name(layer: &str) -> String {
    format!("conductor layer `{layer}`")
}

fn via_name(lower: &str, upper: &str) -> String {
    format!("via layer `{lower}-{upper}`")
}

fn dielectric_name(index: usize) -> String {
    format!("dielectrics[{index}]")
}

impl Corner {
    /// The name the file gives the corner.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Whether the corner has a `dielectrics` entry, which only a solve that
    /// reads the slabs of the stackup can honour: see [What a corner does
    /// not reach](self#what-a-corner-does-not-reach).
    pub fn changes_dielectrics(&self) -> bool {
        !self.dielectrics.is_empty()
    }

    fn checked(raw: RawCorner) -> Result<Self, CornerError> {
        let name = raw.name;
        let allowed = |c: char| c.is_ascii_alphanumeric() || "_.-".contains(c);
        if name.is_empty() || !name.chars().all(allowed) {
            return Err(CornerError::InvalidName(name));
        }
        let mut seen = HashSet::new();
        let mut conductors = Vec::with_capacity(raw.conductors.len());
        for Table(raw) in raw.conductors {
            let entry = Entry {
                corner: &name,
                layer: conductor_name(&raw.layer),
            };
            let thickness = entry.change(&THICKNESS, raw.thickness_um, raw.thickness_scale)?;
            let sheet_resistance = entry.change(
                &SHEET_RESISTANCE,
                raw.sheet_resistance_ohm_per_sq,
                raw.sheet_resistance_scale,
            )?;
            let etch_bias = entry.change(&ETCH_BIAS, raw.etch_bias_um, raw.etch_bias_delta_um)?;
            let changes = [thickness, sheet_resistance, etch_bias];
            entry.accept(changes.iter().any(Option::is_some), &mut seen)?;
            conductors.push(ConductorChange {
                layer: raw.layer,
                thickness,
                sheet_resistance,
                etch_bias,
            });
        }
        let mut vias = Vec::with_capacity(raw.vias.len());
        for Table(raw) in raw.vias {
            let entry = Entry {
                corner: &name,
                layer: via_name(&raw.lower, &raw.upper),
            };
            let resistance = entry.change(
                &CUT_RESISTANCE,
                raw.resistance_per_cut_ohm,
                raw.resistance_per_cut_scale,
            )?;
            let cut_width = entry.change(&CUT_WIDTH, raw.cut_width_um, raw.cut_width_scale)?;
            // Two pairs of names can print alike, so tell them apart by pair.
            entry.accept(
                resistance.is_some() || cut_width.is_some(),
                &mut HashSet::new(),
            )?;
            if vias
                .iter()
                .any(|v: &ViaChange| v.lower == raw.lower && v.upper == raw.upper)
            {
                return Err(CornerError::DuplicateLayer {
                    corner: name.clone(),
                    layer: entry.layer,
                });
            }
            vias.push(ViaChange {
                lower: raw.lower,
                upper: raw.upper,
                resistance,
                cut_width,
            });
        }
        let mut dielectrics = Vec::with_capacity(raw.dielectrics.len());
        for Table(raw) in raw.dielectrics {
            let entry = Entry {
                corner: &name,
                layer: dielectric_name(raw.index),
            };
            let thickness = entry.change(&THICKNESS, raw.thickness_um, raw.thickness_scale)?;
            let epsilon_r = entry.change(&EPSILON_R, raw.epsilon_r, raw.epsilon_r_scale)?;
            let conductivity = entry.change(
                &CONDUCTIVITY,
                raw.conductivity_s_per_m,
                raw.conductivity_scale,
            )?;
            let loss_tangent =
                entry.change(&LOSS_TANGENT, raw.loss_tangent, raw.loss_tangent_scale)?;
            let changes = [thickness, epsilon_r, conductivity, loss_tangent];
            entry.accept(changes.iter().any(Option::is_some), &mut seen)?;
            dielectrics.push(DielectricChange {
                index: raw.index,
                thickness,
                epsilon_r,
                conductivity,
                loss_tangent,
            });
        }
        Ok(Self {
            name,
            conductors,
            vias,
            dielectrics,
        })
    }

    /// The stackup at the corner: a copy with the corner's values, and the
    /// heights moved by [the movement rule](self#the-movement-rule). A
    /// quantity the corner does not write, and a height it does not move, is
    /// bit for bit that of `stackup`.
    ///
    /// # Errors
    ///
    /// A [`CornerError`] naming the corner and the layer: one the stackup
    /// does not have, a value the corner takes out of its range, or a height
    /// that cannot be moved.
    pub fn apply(&self, stackup: &Stackup) -> Result<Stackup, CornerError> {
        let mut at = stackup.clone();
        let corner = || self.name.clone();
        let entry = |layer: String| Entry {
            corner: &self.name,
            layer,
        };
        let unknown = |layer: String| CornerError::UnknownLayer {
            corner: corner(),
            layer,
        };

        for change in &self.conductors {
            let name = conductor_name(&change.layer);
            let layer = at
                .conductors
                .iter_mut()
                .find(|layer| layer.name == change.layer)
                .ok_or_else(|| unknown(name.clone()))?;
            let entry = entry(name);
            entry.apply(&THICKNESS, change.thickness, &mut layer.thickness_um)?;
            entry.apply(
                &SHEET_RESISTANCE,
                change.sheet_resistance,
                &mut layer.sheet_resistance_ohm_per_sq,
            )?;
            entry.apply(&ETCH_BIAS, change.etch_bias, &mut layer.etch_bias_um)?;
        }

        for change in &self.vias {
            let name = via_name(&change.lower, &change.upper);
            let mut found = at
                .vias
                .iter_mut()
                .filter(|via| via.lower == change.lower && via.upper == change.upper);
            let via = found.next().ok_or_else(|| unknown(name.clone()))?;
            if found.next().is_some() {
                return Err(CornerError::AmbiguousVia {
                    corner: corner(),
                    layer: name,
                });
            }
            let entry = entry(name);
            entry.apply(
                &CUT_RESISTANCE,
                change.resistance,
                &mut via.resistance_per_cut_ohm,
            )?;
            entry.apply(&CUT_WIDTH, change.cut_width, &mut via.cut_width_um)?;
        }

        let mut thickness_changed = false;
        for change in &self.dielectrics {
            let name = dielectric_name(change.index);
            let slab = at
                .dielectrics
                .get_mut(change.index)
                .ok_or_else(|| unknown(name.clone()))?;
            let entry = entry(name);
            entry.apply(&EPSILON_R, change.epsilon_r, &mut slab.epsilon_r)?;
            entry.apply(
                &CONDUCTIVITY,
                change.conductivity,
                &mut slab.conductivity_s_per_m,
            )?;
            entry.apply(&LOSS_TANGENT, change.loss_tangent, &mut slab.loss_tangent)?;
            let old = slab.thickness_um;
            entry.apply(&THICKNESS, change.thickness, &mut slab.thickness_um)?;
            thickness_changed |= slab.thickness_um != old;
        }
        if thickness_changed {
            self.move_heights(stackup, &mut at)?;
        }
        Ok(at)
    }

    fn move_heights(&self, stackup: &Stackup, at: &mut Stackup) -> Result<(), CornerError> {
        const MICROMETRE: f64 = 1e-6;
        let bad_height = |layer| CornerError::Height {
            corner: self.name.clone(),
            layer,
        };
        let mut slabs: Vec<_> = stackup.dielectrics.iter().enumerate().collect();
        slabs.sort_by(|a, b| a.1.z_bottom_um.total_cmp(&b.1.z_bottom_um));
        let mut moves: Vec<SlabMove> = Vec::with_capacity(slabs.len());
        let mut shift = 0.0;
        for (index, nominal) in slabs {
            let bottom = nominal.z_bottom_um;
            let top = bottom + nominal.thickness_um;
            let mut moved_bottom = translate(bottom, shift);
            if let Some(below) = moves.last() {
                // Compare in metres with the stratified solver's tolerance.
                let bottom_m = bottom * MICROMETRE;
                let below_top_m = below.top * MICROMETRE;
                let gap = bottom_m - below_top_m;
                let rounding =
                    16.0 * f64::EPSILON * bottom_m.abs().max(below_top_m.abs()).max(MICROMETRE);
                if gap < -rounding {
                    return Err(CornerError::OverlappingSlabs {
                        corner: self.name.clone(),
                        lower: below.index,
                        upper: index,
                    });
                }
                if gap.abs() <= rounding && (shift != 0.0 || below.moved_top != below.top) {
                    // Build a contiguous stack from local thicknesses so an origin
                    // shift cannot turn roundoff at a shared face into a gap.
                    moved_bottom = below.moved_top;
                }
            }
            let slab = &mut at.dielectrics[index];
            let moved_top = moved_bottom + slab.thickness_um;
            if !moved_top.is_finite() {
                return Err(bad_height(dielectric_name(index)));
            }
            slab.z_bottom_um = moved_bottom;
            shift += slab.thickness_um - nominal.thickness_um;
            moves.push(SlabMove {
                index,
                bottom,
                top,
                thickness: nominal.thickness_um,
                moved_bottom,
                moved_top,
                moved_thickness: slab.thickness_um,
                shift_above: shift,
            });
        }

        for layer in &mut at.conductors {
            let z = layer.z_bottom_um;
            let end = moves.partition_point(|slab| slab.bottom <= z);
            let Some((slab, lower)) = moves[..end].split_last() else {
                continue;
            };
            // A conductor may use the lower slab's rounded top to name the
            // same face even when it lies just above the upper slab's bottom.
            let height = match lower.last() {
                Some(below) if z > slab.bottom && z < slab.top && z == below.top => below.moved_top,
                _ => slab.height(z),
            };
            if !height.is_finite() {
                return Err(bad_height(conductor_name(&layer.name)));
            }
            layer.z_bottom_um = height;
        }
        Ok(())
    }
}
