//! The [layer map](super::LayerMap) of a GDSII stream, read from a JSON
//! or a TOML document. Private to [`pex::gds`](super).

use serde::Deserialize;

use super::LayerMap;
use crate::layout::json::{self, RawDirection, RawPin};
use crate::spef::Direction;

impl LayerMap {
    /// Loads a layer map from a JSON document.
    ///
    /// # Errors
    ///
    /// [`serde_json::Error`] for text that is not the JSON form of a
    /// layer map.
    pub fn from_json(text: &str) -> Result<Self, serde_json::Error> {
        Ok(RawMap::parse(serde_json::from_str(text)?))
    }

    /// Loads a layer map from a TOML document.
    ///
    /// # Errors
    ///
    /// [`toml::de::Error`] for text that is not the TOML form of a
    /// layer map.
    pub fn from_toml(text: &str) -> Result<Self, toml::de::Error> {
        Ok(RawMap::parse(toml::from_str(text)?))
    }
}

#[derive(Deserialize, Default)]
#[serde(default)]
struct RawMap {
    cell: Option<String>,
    window_um: Option<[f64; 4]>,
    pin_patch_um: Option<f64>,
    expansion_limit: Option<usize>,
    vias: Vec<ViaMap>,
    labels: Vec<RawLabel>,
    fill: Vec<FillMap>,
    pins: Vec<RawPin>,
}

impl RawMap {
    fn parse(self) -> LayerMap {
        LayerMap {
            cell: self.cell,
            window_um: self.window_um,
            pin_patch_um: self.pin_patch_um,
            expansion_limit: self.expansion_limit,
            vias: self.vias,
            labels: self.labels.into_iter().map(LabelMap::from).collect(),
            fill: self.fill,
            pins: self.pins.into_iter().map(json::pin).collect(),
        }
    }
}

#[derive(Deserialize)]
struct RawLabel {
    gds_layer: u32,
    gds_datatype: u32,
    #[serde(default)]
    direction: RawDirection,
}

impl From<RawLabel> for LabelMap {
    fn from(label: RawLabel) -> Self {
        Self {
            gds_layer: label.gds_layer,
            gds_datatype: label.gds_datatype,
            direction: label.direction.into(),
        }
    }
}

/// A via layer of the stackup drawn on a GDS layer and datatype.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
pub struct ViaMap {
    /// The via layer, its index in [`Stackup::vias`](crate::stackup::Stackup::vias).
    pub via: usize,
    /// The GDS layer of the cut squares.
    pub gds_layer: u32,
    /// The GDS datatype of the cut squares.
    pub gds_datatype: u32,
}

/// A fill layer: the polygons on the pair are floating shapes on the
/// conductor layer `layer`, as [`LayerMap::fill`](super::LayerMap::fill)
/// says.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
pub struct FillMap {
    /// The conductor layer of the stackup the fill lies on, which gives
    /// its height and thickness.
    pub layer: String,
    /// The GDS layer of the fill polygons.
    pub gds_layer: u32,
    /// The GDS datatype of the fill polygons.
    pub gds_datatype: u32,
}

/// A layer of TEXT labels: every text drawn on the pair names the net
/// under it and binds a port.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LabelMap {
    /// The GDS layer the texts are drawn on.
    pub gds_layer: u32,
    /// The texttype of the texts.
    pub gds_datatype: u32,
    /// The direction of every port they bind.
    pub direction: Direction,
}
