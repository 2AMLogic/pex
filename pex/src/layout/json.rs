//! The [JSON form](super#json-form) of a [`Layout`], read by
//! [`Layout::from_json`]. Each entry of the document is a private struct
//! that deserializes into the model's type, so the form can differ from the
//! model: a coordinate is a pair or an object, and the kind and the
//! direction of a pin are written in words.

use serde::Deserialize;

use super::{Cut, Direction, Layout, Pin, PinKind, Shape};
use crate::resistance::Point;

#[derive(Deserialize)]
struct RawLayout {
    dbu_um: f64,
    #[serde(default)]
    shapes: Vec<RawShape>,
    #[serde(default)]
    cuts: Vec<RawCut>,
    #[serde(default)]
    pins: Vec<RawPin>,
}

#[derive(Deserialize)]
struct RawShape {
    layer: String,
    #[serde(default)]
    net: Option<String>,
    #[serde(default)]
    floating: bool,
    outline: Vec<Coord>,
    #[serde(default)]
    holes: Vec<Vec<Coord>>,
}

#[derive(Deserialize)]
struct RawCut {
    via: usize,
    centre: Coord,
}

#[derive(Deserialize)]
pub(crate) struct RawPin {
    name: String,
    #[serde(flatten)]
    kind: RawPinKind,
    direction: RawDirection,
    layer: String,
    min: Coord,
    max: Coord,
}

#[derive(Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub(crate) enum RawPinKind {
    Port,
    Instance { path: Vec<String> },
}

#[derive(Default, Deserialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum RawDirection {
    Input,
    Output,
    #[default]
    #[serde(rename = "inout")]
    InOut,
}

impl From<RawDirection> for Direction {
    fn from(direction: RawDirection) -> Self {
        match direction {
            RawDirection::Input => Self::Input,
            RawDirection::Output => Self::Output,
            RawDirection::InOut => Self::InOut,
        }
    }
}

impl From<RawPinKind> for PinKind {
    fn from(kind: RawPinKind) -> Self {
        match kind {
            RawPinKind::Port => Self::Port,
            RawPinKind::Instance { path } => Self::Instance { path },
        }
    }
}

/// A coordinate as a pair `[x, y]` or as an object `{ "x": …, "y": … }`.
#[derive(Deserialize)]
#[serde(untagged)]
pub(crate) enum Coord {
    Pair(i64, i64),
    Map { x: i64, y: i64 },
}

impl From<Coord> for Point {
    fn from(coord: Coord) -> Self {
        match coord {
            Coord::Pair(x, y) | Coord::Map { x, y } => Self::new(x, y),
        }
    }
}

pub(super) fn read(text: &str) -> Result<Layout, serde_json::Error> {
    let raw: RawLayout = serde_json::from_str(text)?;
    Ok(Layout {
        dbu_um: raw.dbu_um,
        shapes: raw
            .shapes
            .into_iter()
            .map(|shape| Shape {
                layer: shape.layer,
                net: shape.net,
                floating: shape.floating,
                outline: shape.outline.into_iter().map(Point::from).collect(),
                holes: shape
                    .holes
                    .into_iter()
                    .map(|hole| hole.into_iter().map(Point::from).collect())
                    .collect(),
            })
            .collect(),
        cuts: raw
            .cuts
            .into_iter()
            .map(|cut| Cut {
                via: cut.via,
                centre: cut.centre.into(),
            })
            .collect(),
        pins: raw.pins.into_iter().map(pin).collect(),
    })
}

/// One pin of the raw form as the model holds it.
pub(crate) fn pin(pin: RawPin) -> Pin {
    Pin {
        name: pin.name,
        kind: pin.kind.into(),
        direction: pin.direction.into(),
        layer: pin.layer,
        min: pin.min.into(),
        max: pin.max.into(),
    }
}
